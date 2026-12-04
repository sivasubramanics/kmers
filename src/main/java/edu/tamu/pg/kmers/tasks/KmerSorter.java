package edu.tamu.pg.kmers.tasks;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.concurrent.*;

import static java.nio.file.StandardOpenOption.*;

public final class KmerSorter implements AutoCloseable {

    private static final int IO_SIZE = 1 << 20;

    private final int k, words, stride, binBits, topByte, threads;
    private final long memory;
    private final Path dir;
    private final Path[] files;
    private final FileChannel[] channels;
    private final ByteBuffer[] buffers;
    private Table combiner;

    public KmerSorter(int k, Path tmpParent, long memory, int bins, int threads) throws IOException {
        if (k < 1 || threads < 1) throw new IllegalArgumentException("k and threads must be positive");
        if (bins < 2 || bins > 4096 || Integer.bitCount(bins) != 1) {
            throw new IllegalArgumentException("bins must be a power of two from 2 to 4096");
        }
        if (memory < 64L << 20 || memory > Runtime.getRuntime().maxMemory()) {
            throw new IllegalArgumentException("memory must be at least 64 MB and no more than -Xmx");
        }
        this.k = k;
        this.words = (k - 1) / 32 + 1;
        this.stride = words + 1;
        this.memory = memory;
        this.threads = threads;
        this.binBits = (int) Math.min(Integer.numberOfTrailingZeros(bins), 2L * k);
        this.topByte = (2 * k - 1) / 8;

        // half the budget for the combiner, a quarter for bin buffers
        long maxSlots = Math.min(memory / 2 / (8L * stride), (Integer.MAX_VALUE - 8) / stride);
        this.combiner = new Table(words, (int) Long.highestOneBit(maxSlots));

        int n = 1 << binBits;
        int rec = 8 * stride;
        int capacity = (int) Math.max(1, Math.min(IO_SIZE, memory / 4 / n) / rec) * rec;

        this.dir = Files.createTempDirectory(tmpParent, "kmer-bins-");
        files = new Path[n];
        channels = new FileChannel[n];
        buffers = new ByteBuffer[n];
        for (int i = 0; i < n; i++) {
            files[i] = dir.resolve("bin" + i);
            channels[i] = FileChannel.open(files[i], CREATE_NEW, WRITE);
            buffers[i] = ByteBuffer.allocate(capacity).order(ByteOrder.nativeOrder());
        }
    }

    /** Counts one occurrence. The array is copied. */
    public void add(long[] kmer) {
        combiner.add(kmer, 0, 1);
        if (combiner.isFull()) spill();
    }

    private void spill() {
        long[] d = combiner.data;
        for (int p = 0; p < d.length; p += stride) {
            if (d[p + words] == 0) continue;
            int bin = binOf(d, p);
            ByteBuffer b = buffers[bin];
            if (!b.hasRemaining()) flush(bin);
            for (int i = 0; i < stride; i++) b.putLong(d[p + i]);
        }
        combiner.clear();
    }

    private int binOf(long[] a, int p) {
        int s = 2 * k - binBits;
        int w = s >>> 6, off = s & 63;
        long v = a[p + w] >>> off;
        if (off + binBits > 64) v |= a[p + w + 1] << (64 - off);
        return (int) v & (files.length - 1);
    }

    private void flush(int bin) {
        ByteBuffer b = buffers[bin];
        b.flip();
        try {
            while (b.hasRemaining()) channels[bin].write(b);
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
        b.clear();
    }

    /** Writes sorted "kmer TAB count" lines. Call once. */
    public void writeSorted(Path output) throws Exception {
        spill();
        combiner = null;
        for (int i = 0; i < files.length; i++) {
            flush(i);
            channels[i].close();
            buffers[i] = null;
        }

        int budgetKb = (int) Math.min(Integer.MAX_VALUE, memory >>> 10);
        Semaphore available = new Semaphore(budgetKb);
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        try (FileChannel out = FileChannel.open(output, CREATE, TRUNCATE_EXISTING, WRITE)) {
            ArrayDeque<Future<Path>> pending = new ArrayDeque<>();
            for (Path file : files) {
                // a bin that exceeds the whole budget runs alone
                int need = (int) Math.min(budgetKb, estimateBytes(file) >>> 10);
                available.acquire(need);
                pending.add(pool.submit(() -> {
                    try {
                        return processBin(file);
                    } finally {
                        available.release(need);
                    }
                }));
                while (!pending.isEmpty() && pending.peek().isDone()) {
                    append(pending.remove().get(), out);
                }
            }
            while (!pending.isEmpty()) append(pending.remove().get(), out);
        } finally {
            pool.shutdownNow();
            pool.awaitTermination(1, TimeUnit.MINUTES);
        }
    }

    /** Worst case (every record distinct), including the temporary copy while growing. */
    private long estimateBytes(Path file) throws IOException {
        long records = Files.size(file) / (8L * stride);
        long slots = 4096;
        while (slots / 10 * 7 <= records) slots *= 2;
        return slots * stride * 8 * 3 / 2 + 3L * IO_SIZE;
    }

    private static void append(Path part, FileChannel out) throws IOException {
        try (FileChannel in = FileChannel.open(part, READ)) {
            long size = in.size(), done = 0;
            while (done < size) done += in.transferTo(done, size - done, out);
        }
        Files.delete(part);
    }

    private Path processBin(Path file) throws IOException {
        Table table = new Table(words, 4096);
        int rec = 8 * stride;
        ByteBuffer b = ByteBuffer.allocate(Math.max(1, IO_SIZE / rec) * rec)
                .order(ByteOrder.nativeOrder());
        long[] chunk = new long[b.capacity() / 8];
        try (FileChannel in = FileChannel.open(file, READ)) {
            while (true) {
                b.clear();
                while (b.hasRemaining() && in.read(b) >= 0) { }
                b.flip();
                if (!b.hasRemaining()) break;
                if (b.remaining() % rec != 0) throw new EOFException("Truncated bin: " + file);
                int n = b.remaining() / 8;
                b.asLongBuffer().get(chunk, 0, n);
                for (int p = 0; p < n; p += stride) {
                    table.add(chunk, p, chunk[p + words]);
                    if (table.isFull()) table.grow();
                }
            }
        }
        Files.delete(file);
        int size = table.compact();
        radixSort(table.data, 0, size, topByte);

        Path part = dir.resolve(file.getFileName() + ".txt");
        writeText(table.data, size, part);
        return part;
    }

    private void writeText(long[] data, int size, Path part) throws IOException {
        int maxLine = k + 22; // k-mer, tab, up to 20 digits, newline
        byte[] buf = new byte[Math.max(IO_SIZE, maxLine)];
        byte[] digits = new byte[20];
        int n = 0;
        try (OutputStream out = Files.newOutputStream(part)) {
            for (int e = 0; e < size; e++) {
                if (n > buf.length - maxLine) {
                    out.write(buf, 0, n);
                    n = 0;
                }
                int p = e * stride;
                for (int i = 0; i < k; i++) {
                    int r = k - 1 - i;
                    buf[n++] = (byte) "ACGT".charAt((int) (data[p + (r >>> 5)] >>> ((r & 31) << 1)) & 3);
                }
                buf[n++] = '\t';
                long c = data[p + words];
                int d = digits.length;
                do {
                    digits[--d] = (byte) ('0' + c % 10);
                    c /= 10;
                } while (c != 0);
                System.arraycopy(digits, d, buf, n, digits.length - d);
                n += digits.length - d;
                buf[n++] = '\n';
            }
            out.write(buf, 0, n);
        }
    }

    private void radixSort(long[] a, int lo, int hi, int byteIdx) {
        if (hi - lo <= 48) {
            insertionSort(a, lo, hi);
            return;
        }
        int w = byteIdx >>> 3, shift = (byteIdx & 7) << 3;
        int[] next = new int[256], end = new int[256];
        for (int i = lo; i < hi; i++) end[(int) (a[i * stride + w] >>> shift) & 255]++;
        for (int b = 0, sum = lo; b < 256; b++) {
            next[b] = sum;
            sum += end[b];
            end[b] = sum;
        }
        for (int b = 0; b < 256; b++) {
            while (next[b] < end[b]) {
                int t = (int) (a[next[b] * stride + w] >>> shift) & 255;
                if (t == b) next[b]++;
                else swap(a, next[b], next[t]++);
            }
        }
        if (byteIdx == 0) return;
        for (int b = 0, start = lo; b < 256; start = end[b++]) {
            if (end[b] - start > 1) radixSort(a, start, end[b], byteIdx - 1);
        }
    }

    private void insertionSort(long[] a, int lo, int hi) {
        for (int i = lo + 1; i < hi; i++) {
            for (int j = i; j > lo && less(a, j, j - 1); j--) swap(a, j, j - 1);
        }
    }

    private boolean less(long[] a, int x, int y) {
        for (int w = words - 1; w >= 0; w--) {
            int c = Long.compareUnsigned(a[x * stride + w], a[y * stride + w]);
            if (c != 0) return c < 0;
        }
        return false;
    }

    private void swap(long[] a, int x, int y) {
        for (int i = 0; i < stride; i++) {
            long t = a[x * stride + i];
            a[x * stride + i] = a[y * stride + i];
            a[y * stride + i] = t;
        }
    }

    @Override
    public void close() throws IOException {
        for (FileChannel c : channels) if (c != null) c.close();
        try (DirectoryStream<Path> left = Files.newDirectoryStream(dir)) {
            for (Path f : left) Files.delete(f);
        }
        Files.delete(dir);
    }

    private static final class Table {
        private final int words, stride;
        long[] data;
        private int slots, size;

        Table(int words, int slots) {
            this.words = words;
            this.stride = words + 1;
            this.slots = slots;
            this.data = new long[Math.multiplyExact(slots, stride)];
        }

        void add(long[] key, int off, long count) {
            int mask = slots - 1;
            int i = hash(key, off) & mask;
            while (true) {
                int p = i * stride;
                if (data[p + words] == 0) {
                    System.arraycopy(key, off, data, p, words);
                    data[p + words] = count;
                    size++;
                    return;
                }
                if (Arrays.equals(data, p, p + words, key, off, off + words)) {
                    data[p + words] += count;
                    return;
                }
                i = (i + 1) & mask;
            }
        }

        private int hash(long[] key, int off) {
            long h = 0;
            for (int i = 0; i < words; i++) {
                h = (h ^ key[off + i]) * 0xff51afd7ed558ccdL;
                h ^= h >>> 33;
            }
            return (int) h;
        }

        boolean isFull() {
            return size >= slots / 10 * 7;
        }

        void grow() {
            long[] old = data;
            slots = Math.multiplyExact(slots, 2);
            data = new long[Math.multiplyExact(slots, stride)];
            size = 0;
            for (int p = 0; p < old.length; p += stride) {
                if (old[p + words] != 0) add(old, p, old[p + words]);
            }
        }

        void clear() {
            Arrays.fill(data, 0);
            size = 0;
        }

        int compact() {
            int n = 0;
            for (int p = 0; p < data.length; p += stride) {
                if (data[p + words] != 0) {
                    System.arraycopy(data, p, data, n++ * stride, stride);
                }
            }
            return n;
        }
    }
}