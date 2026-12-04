package edu.tamu.pg.kmers.tasks;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.FastaReader;
import edu.tamu.pg.kmers.data.KmerDB;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;

import java.io.EOFException;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.*;

import static java.nio.file.StandardOpenOption.*;

/** Counts canonical k-mers and writes them in globally sorted order. */
public final class SuperKmerCounter {

    private static final int CHUNK = 1 << 20;

    private final int k, skip, bins, minCount, words, recordBytes, sliceBits, indexBits;
    private final boolean text;

    private record Part(Path file, int[] records, long[] outputBytes) {}

    private record Slice(long[] first, int[] count, int total, long offset, int bytes) {}

    public SuperKmerCounter(int k, int skip, int bins, int minCount, boolean text,
                            int indexBases) {
        if (k < 1 || k > 1000 || skip < 1 || minCount < 1 || indexBases < 1
                || bins < 1 || Integer.bitCount(bins) != 1) {
            throw new IllegalArgumentException(
                    "need 1<=k<=1000, skip>=1, minCount>=1, indexBases>=1, bins a power of two");
        }
        this.k = k;
        this.skip = skip;
        this.bins = bins;
        this.minCount = minCount;
        this.text = text;
        this.words = (k - 1) / 32 + 1;
        this.recordBytes = 8 * words + 4;
        this.sliceBits = (int) Math.min(12, 2L * k);
        // at least sliceBits, so that no two threads share an index bucket
        long wanted = Math.min(2L * indexBases, Math.min(KmerDB.MAX_INDEX_BITS, 2L * k));
        this.indexBits = (int) Math.max(sliceBits, wanted);
    }

    public void run(FastaReader reader, Path output, int threads) throws Exception {
        Path dir = Files.createTempDirectory(output.toAbsolutePath().getParent(), "skm-");
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        try {
            long t0 = System.nanoTime();
            List<Path> binFiles = splitIntoBins(reader, dir, pool);
            long t1 = System.nanoTime();
            List<Part> parts = countBins(binFiles, pool);
            long t2 = System.nanoTime();
            writeSorted(parts, output, pool, threads);
            long t3 = System.nanoTime();

            Logger.info(getClass().getName(), String.format(
                    "split %.2fs, count %.2fs, write %.2fs",
                    (t1 - t0) / 1e9, (t2 - t1) / 1e9, (t3 - t2) / 1e9));
        } finally {
            pool.shutdownNow();
            pool.awaitTermination(1, TimeUnit.MINUTES);
            deleteDirectory(dir);
        }
    }

    // ---- Stage 1: split the input into bins of super-k-mers ----

    private List<Path> splitIntoBins(FastaReader reader, Path dir, ExecutorService pool)
            throws Exception {
        List<Path> files = new ArrayList<>();
        OutputStream[] out = new OutputStream[bins];
        try {
            for (int i = 0; i < bins; i++) {
                files.add(dir.resolve("bin" + i));
                out[i] = Files.newOutputStream(files.get(i));
            }
            for (Fasta record : reader) {
                List<Callable<Void>> tasks = new ArrayList<>();
                for (long s = 0; s <= record.length() - k; s += CHUNK) {
                    int from = (int) s;
                    int to = (int) Math.min(record.length(), s + CHUNK + k - 1);
                    tasks.add(() -> {
                        SuperKmers.split(record, from, to, k, skip, out);
                        return null;
                    });
                }
                runAll(pool, tasks);
            }
        } finally {
            for (OutputStream o : out) if (o != null) o.close();
        }
        return files;
    }

    // ---- Stage 2: sort and count each bin ----

    private List<Part> countBins(List<Path> binFiles, ExecutorService pool) throws Exception {
        List<Callable<Part>> tasks = new ArrayList<>();
        for (Path file : binFiles) tasks.add(() -> countBin(file));
        return runAll(pool, tasks);
    }

    private Part countBin(Path bin) throws IOException {
        long[] kmers = SuperKmers.expand(Files.readAllBytes(bin), k);
        int n = kmers.length / words;
        KmerSort.sort(kmers, k, words, n);

        int[] records = new int[1 << sliceBits];
        long[] outputBytes = new long[1 << sliceBits];
        Path file = bin.resolveSibling(bin.getFileName() + ".counts");
        ByteBuffer buffer = ByteBuffer.allocate(recordBytes * 4096);

        try (FileChannel out = FileChannel.open(file, CREATE_NEW, WRITE)) {
            for (int i = 0, j; i < n; i = j) {
                j = i + 1;
                while (j < n && Arrays.equals(kmers, i * words, (i + 1) * words,
                        kmers, j * words, (j + 1) * words)) {
                    j++;
                }
                int count = j - i;
                if (count < minCount) continue;

                if (!buffer.hasRemaining()) drain(buffer, out);
                for (int w = 0; w < words; w++) buffer.putLong(kmers[i * words + w]);
                buffer.putInt(count);

                int prefix = prefixOf(kmers, i * words, sliceBits);
                records[prefix]++;
                outputBytes[prefix] += text ? k + 2 + digits(count) : recordBytes;
            }
            drain(buffer, out);
        }
        Files.delete(bin);
        return new Part(file, records, outputBytes);
    }

    // ---- Stage 3: write all bins in global order ----

    private void writeSorted(List<Part> parts, Path output, ExecutorService pool, int threads)
            throws Exception {
        long dataStart = text ? 0 : KmerDB.HEADER_BYTES + 8L * ((1 << indexBits) + 1);
        int[] buckets = text ? null : new int[1 << indexBits];

        FileChannel[] in = new FileChannel[parts.size()];
        try (FileChannel out = FileChannel.open(output, CREATE, TRUNCATE_EXISTING, WRITE)) {
            for (int i = 0; i < in.length; i++) {
                in[i] = FileChannel.open(parts.get(i).file(), READ);
            }
            List<Callable<Void>> tasks = new ArrayList<>();
            for (Slice slice : planSlices(parts, threads)) {
                tasks.add(() -> {
                    writeSlice(slice, in, out, dataStart, buckets);
                    return null;
                });
            }
            runAll(pool, tasks);
            if (!text) writeHeaderAndIndex(out, buckets); // last, once data is complete
        } finally {
            for (FileChannel c : in) if (c != null) c.close();
        }
    }

    private List<Slice> planSlices(List<Part> parts, int threads) {
        long all = 0;
        for (Part p : parts) for (int r : p.records()) all += r;
        long target = all / (16L * threads) + 1;

        List<Slice> slices = new ArrayList<>();
        long[] next = new long[parts.size()];
        int[] count = new int[parts.size()];
        long total = 0, bytes = 0, offset = 0;

        for (int prefix = 0; prefix < (1 << sliceBits); prefix++) {
            for (int i = 0; i < parts.size(); i++) {
                int r = parts.get(i).records()[prefix];
                count[i] += r;
                total += r;
                bytes += parts.get(i).outputBytes()[prefix];
            }
            boolean last = prefix == (1 << sliceBits) - 1;
            if (total < target && !last) continue;

            slices.add(new Slice(next.clone(), count, Math.toIntExact(total),
                    offset, Math.toIntExact(bytes)));
            for (int i = 0; i < parts.size(); i++) next[i] += count[i];
            offset += bytes;
            count = new int[parts.size()];
            total = bytes = 0;
        }
        return slices;
    }

    private void writeSlice(Slice slice, FileChannel[] in, FileChannel out,
                            long dataStart, int[] buckets) throws IOException {
        int stride = words + 1;
        long[] entries = new long[Math.multiplyExact(slice.total(), stride)];
        int n = 0;

        for (int i = 0; i < in.length; i++) {
            if (slice.count()[i] == 0) continue;
            ByteBuffer b = ByteBuffer.allocate(Math.multiplyExact(slice.count()[i], recordBytes));
            long start = slice.first()[i] * recordBytes;
            while (b.hasRemaining()) {
                if (in[i].read(b, start + b.position()) < 0) throw new EOFException();
            }
            b.flip();
            while (b.hasRemaining()) {
                for (int w = 0; w < words; w++) entries[n++] = b.getLong();
                entries[n++] = b.getInt();
            }
        }
        KmerSort.sort(entries, k, stride, slice.total());

        ByteBuffer b = ByteBuffer.allocate(slice.bytes());
        long[] kmer = new long[words];
        for (int p = 0; p < entries.length; p += stride) {
            System.arraycopy(entries, p, kmer, 0, words);
            int count = (int) entries[p + words];
            if (text) {
                putLine(b, kmer, count);
            } else {
                for (long w : kmer) b.putLong(w);
                b.putInt(count);
                buckets[prefixOf(kmer, 0, indexBits)]++;
            }
        }
        b.flip();
        while (b.hasRemaining()) out.write(b, dataStart + slice.offset() + b.position());
    }

    private void writeHeaderAndIndex(FileChannel out, int[] buckets) throws IOException {
        ByteBuffer b = ByteBuffer.allocate(1 << 16);
        long position = KmerDB.HEADER_BYTES;
        long total = 0;
        b.putLong(0);
        for (int count : buckets) {
            if (!b.hasRemaining()) position = writeAt(out, b, position);
            total += count;
            b.putLong(total);
        }
        writeAt(out, b, position);

        b.putInt(KmerDB.MAGIC).putInt(KmerDB.VERSION).putInt(k).putInt(indexBits)
                .putInt(minCount).putInt(skip).putLong(total);
        writeAt(out, b, 0);
    }

    // ---- Helpers ----

    private void putLine(ByteBuffer b, long[] kmer, int count) {
        Utils.kmerToBytes(kmer, k, b.array(), b.position());
        b.position(b.position() + k);
        b.put((byte) '\t');
        int end = b.position() + digits(count);
        for (int i = end - 1, c = count; i >= b.position(); i--, c /= 10) {
            b.array()[i] = (byte) ('0' + c % 10);
        }
        b.position(end);
        b.put((byte) '\n');
    }

    private int prefixOf(long[] a, int p, int bits) {
        int shift = 2 * k - bits;
        int w = shift >>> 6, off = shift & 63;
        long v = a[p + w] >>> off;
        if (off + bits > 64) v |= a[p + w + 1] << (64 - off);
        return (int) v & ((1 << bits) - 1);
    }

    private static int digits(int value) {
        int d = 1;
        while (value >= 10) {
            value /= 10;
            d++;
        }
        return d;
    }

    private static long writeAt(FileChannel out, ByteBuffer b, long position) throws IOException {
        b.flip();
        while (b.hasRemaining()) position += out.write(b, position);
        b.clear();
        return position;
    }

    private static void drain(ByteBuffer b, FileChannel out) throws IOException {
        b.flip();
        while (b.hasRemaining()) out.write(b);
        b.clear();
    }

    private static <T> List<T> runAll(ExecutorService pool, List<Callable<T>> tasks)
            throws Exception {
        List<T> results = new ArrayList<>();
        for (Future<T> f : pool.invokeAll(tasks)) results.add(f.get());
        return results;
    }

    private static void deleteDirectory(Path dir) throws IOException {
        try (DirectoryStream<Path> files = Files.newDirectoryStream(dir)) {
            for (Path f : files) Files.delete(f);
        }
        Files.delete(dir);
    }
}