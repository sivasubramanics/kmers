package edu.tamu.pg.kmers.tasks;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.SequenceReader;
import edu.tamu.pg.kmers.data.KmerDB;
import edu.tamu.pg.kmers.utils.KmerDBLog;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;

import java.io.BufferedOutputStream;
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
import java.util.concurrent.atomic.LongAdder;

import static java.nio.file.StandardOpenOption.*;

/** Counts canonical k-mers and writes them in globally sorted order. */
public final class SuperKmerCounter {

    private static final String CLASS_NAME = SuperKmerCounter.class.getSimpleName();
    private static final int CHUNK = 1 << 20;

    private final int k, skip, bins, minCount, words, sliceBits, indexBits;
    private final int tempRecordBytes; // temporary files: full k-mer + count
    private final int suffixBytes;     // final database: k-mer suffix only
    private final int dbRecordBytes;   // final database: suffix + count
    private final boolean text;
    private final boolean verbose;

    private static final int BIN_BUFFER_BYTES = 1 << 20; // 1 MB per bin stream
    private static final int SMALL_SEQ_BATCH = 512;
    private static final int MAX_PENDING_TASKS = 64;

    private record Input(List<Path> binFiles, long sequences, long bases,
                         long superKmers, long tempBytes) {}

    /** Counting results of one bin, or of several bins added together. */
    private record Tally(long total, long unique, long singletons, long below,
                         long storedTotal, int maxCount) {
        static final Tally EMPTY = new Tally(0, 0, 0, 0, 0, 0);

        Tally add(Tally o) {
            return new Tally(total + o.total, unique + o.unique,
                    singletons + o.singletons, below + o.below,
                    storedTotal + o.storedTotal, Math.max(maxCount, o.maxCount));
        }

        long stored() {
            return unique - below;
        }
    }

    private record Part(Path file, int[] records, long[] outputBytes, long[] textBytes,
                        Tally tally) {}

    private record Slice(long[] first, int[] count, int total,
                         long offset, int bytes, long textOffset, int textBytes) {}

    private record Buckets(long used, long largest) {}

    /** Time spent in each step, summed over all threads. */
    private static final class Timers {
        final LongAdder expand = new LongAdder();
        final LongAdder sort = new LongAdder();
        final LongAdder count = new LongAdder();
        final LongAdder mergeRead = new LongAdder();
        final LongAdder mergeSort = new LongAdder();
        final LongAdder mergeWrite = new LongAdder();
    }

    public SuperKmerCounter(int k, int skip, int bins, int minCount, boolean text,
                            int indexBases) {
        this(k, skip, bins, minCount, text, indexBases, false);
    }

    public SuperKmerCounter(int k, int skip, int bins, int minCount, boolean text,
                            int indexBases, boolean verbose) {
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
        this.verbose = verbose;
        this.words = (k - 1) / 32 + 1;
        this.sliceBits = (int) Math.min(12, 2L * k);
        // at least sliceBits, so that no two threads share an index bucket
        long wanted = Math.min(2L * indexBases, Math.min(KmerDB.MAX_INDEX_BITS, 2L * k));
        this.indexBits = (int) Math.max(sliceBits, wanted);
        this.tempRecordBytes = 8 * words + Integer.BYTES;
        this.suffixBytes = KmerDB.suffixBytes(k, indexBits);
        this.dbRecordBytes = suffixBytes + Integer.BYTES;
    }

    public void run(SequenceReader reader, Path output, int threads) throws Exception {
        Timers timers = new Timers();
        Path baseTemp = resolveTempBase(output);
        Path dir = Files.createTempDirectory(baseTemp, "skm-");
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        try {
            long t0 = System.nanoTime();
            Input input = splitIntoBins(reader, dir, pool);
            long t1 = System.nanoTime();

            List<Part> parts = countBins(input.binFiles(), pool, timers);
            long t2 = System.nanoTime();

            Buckets buckets = writeSorted(parts, output, pool, threads, timers);
            long t3 = System.nanoTime();

            Tally tally = parts.stream().map(Part::tally).reduce(Tally.EMPTY, Tally::add);
            logSummary(input, tally, buckets, output, t1 - t0, t2 - t1, t3 - t2, t3 - t0, timers);
        } finally {
            pool.shutdownNow();
            pool.awaitTermination(1, TimeUnit.MINUTES);
            deleteDirectory(dir);
        }
    }

    private static Path resolveTempBase(Path output) {
        String tmp = System.getProperty("java.io.tmpdir");
        if (tmp != null && !tmp.isBlank()) {
            Path tmpPath = Path.of(tmp);
            if (Files.isDirectory(tmpPath) && Files.isWritable(tmpPath)) {
                return tmpPath;
            }
        }
        Path parent = output.toAbsolutePath().getParent();
        return parent != null ? parent : Path.of(".");
    }

    // ---- Stage 1: split the input into bins of super-k-mers ----

//    private Input splitIntoBins(SequenceReader reader, Path dir, ExecutorService pool)
//            throws Exception {
//        List<Path> files = new ArrayList<>();
//        OutputStream[] out = new OutputStream[bins];
//        LongAdder superKmers = new LongAdder();
//        long sequences = 0, bases = 0;
//        try {
//            Logger.info(CLASS_NAME, "Stage 1: Splitting into " + bins + " super-k-mer bins");
//            for (int i = 0; i < bins; i++) {
//                files.add(dir.resolve("bin" + i));
//                out[i] = Files.newOutputStream(files.get(i));
//            }
//            for (Fasta record : reader) {
//                sequences++;
//                bases += record.length();
//                List<Callable<Void>> tasks = new ArrayList<>();
//                for (long s = 0; s <= record.length() - k; s += CHUNK) {
//                    int from = (int) s;
//                    int to = (int) Math.min(record.length(), s + CHUNK + k - 1);
//                    tasks.add(() -> {
//                        superKmers.add(SuperKmers.split(record, from, to, k, skip, out));
//                        return null;
//                    });
//                }
//                runAll(pool, tasks);
//            }
//        } finally {
//            for (OutputStream o : out) if (o != null) o.close();
//        }
//        long tempBytes = 0;
//        for (Path f : files) tempBytes += Files.size(f);
//        return new Input(files, sequences, bases, superKmers.sum(), tempBytes);
//    }
    private Input splitIntoBins(SequenceReader reader, Path dir, ExecutorService pool)
            throws Exception {
        List<Path> files = new ArrayList<>(bins);
        OutputStream[] out = new OutputStream[bins];
        LongAdder superKmers = new LongAdder();
        long sequences = 0, bases = 0;

        try {
            Logger.info(CLASS_NAME, "Stage 1: Splitting into " + bins + " super-k-mer bins");
            for (int i = 0; i < bins; i++) {
                files.add(dir.resolve("bin" + i));
                out[i] = new BufferedOutputStream(Files.newOutputStream(files.get(i)), BIN_BUFFER_BYTES);
            }

            List<Callable<Void>> tasks = new ArrayList<>();
            List<Fasta> smallBatch = new ArrayList<>(SMALL_SEQ_BATCH);

            for (Fasta record : reader) {
                sequences++;
                long len = record.length();
                bases += len;
                if (len < k) {
                    continue;
                }

                if (len <= CHUNK) {
                    smallBatch.add(record.copy());
                    if (smallBatch.size() >= SMALL_SEQ_BATCH) {
                        flushSmallBatch(smallBatch, tasks, out, superKmers);
                        if (tasks.size() >= MAX_PENDING_TASKS) {
                            runAll(pool, tasks);
                            tasks.clear();
                        }
                    }
                } else {
                    flushSmallBatch(smallBatch, tasks, out, superKmers);
                    for (long s = 0; s <= len - k; s += CHUNK) {
                        int from = (int) s;
                        int to = (int) Math.min(len, s + CHUNK + k - 1);
                        Fasta snapshot = record.copy();
                        tasks.add(() -> {
                            superKmers.add(SuperKmers.split(snapshot, from, to, k, skip, out));
                            return null;
                        });
                        if (tasks.size() >= MAX_PENDING_TASKS) {
                            runAll(pool, tasks);
                            tasks.clear();
                        }
                    }
                    runAll(pool, tasks);
                    tasks.clear();
                }
            }

            flushSmallBatch(smallBatch, tasks, out, superKmers);
            if (!tasks.isEmpty()) {
                runAll(pool, tasks);
            }
        } finally {
            IOException closeEx = null;
            for (OutputStream o : out) {
                if (o != null) {
                    try {
                        o.close();
                    } catch (IOException e) {
                        if (closeEx == null) closeEx = e;
                    }
                }
            }
            if (closeEx != null) throw closeEx;
        }

        long tempBytes = 0;
        for (Path f : files) {
            tempBytes += Files.size(f);
        }
        return new Input(files, sequences, bases, superKmers.sum(), tempBytes);
    }

    private void flushSmallBatch(List<Fasta> smallBatch, List<Callable<Void>> tasks,
                                 OutputStream[] out, LongAdder superKmers) {
        if (smallBatch.isEmpty()) {
            return;
        }
        List<Fasta> batchSnapshot = new ArrayList<>(smallBatch);
        smallBatch.clear();
        tasks.add(() -> {
            long count = 0;
            for (Fasta r : batchSnapshot) {
                count += SuperKmers.split(r, 0, r.length(), k, skip, out);
            }
            superKmers.add(count);
            return null;
        });
    }

    // ---- Stage 2: sort and count each bin ----

    private List<Part> countBins(List<Path> binFiles, ExecutorService pool, Timers timers)
            throws Exception {
        List<Callable<Part>> tasks = new ArrayList<>();
        Logger.info(CLASS_NAME, "Stage 2: Sorting and counting each bin");
        for (Path file : binFiles) tasks.add(() -> countBin(file, timers));
        return runAll(pool, tasks);
    }

    private Part countBin(Path bin, Timers timers) throws IOException {
        long t0 = System.nanoTime();
        long[] kmers = SuperKmers.expand(Files.readAllBytes(bin), k);
        int n = kmers.length / words;
        long t1 = System.nanoTime();
        KmerSort.sort(kmers, k, words, n);
        long t2 = System.nanoTime();

        int[] records = new int[1 << sliceBits];
        long[] outputBytes = new long[1 << sliceBits];
        long[] textBytes = new long[1 << sliceBits];
        long unique = 0, singletons = 0, below = 0, storedTotal = 0;
        int maxCount = 0;
        Path file = bin.resolveSibling(bin.getFileName() + ".counts");
        ByteBuffer buffer = ByteBuffer.allocate(tempRecordBytes * 4096);

        try (FileChannel out = FileChannel.open(file, CREATE_NEW, WRITE)) {
            for (int i = 0, j; i < n; i = j) {
                j = i + 1;
                while (j < n && Arrays.equals(kmers, i * words, (i + 1) * words,
                        kmers, j * words, (j + 1) * words)) {
                    j++;
                }
                int count = j - i;
                unique++;
                if (count == 1) singletons++;
                if (count < minCount) {
                    below++;
                    continue;
                }
                storedTotal += count;
                maxCount = Math.max(maxCount, count);

                if (!buffer.hasRemaining()) drain(buffer, out);
                for (int w = 0; w < words; w++) buffer.putLong(kmers[i * words + w]);
                buffer.putInt(count);

                int prefix = prefixOf(kmers, i * words, sliceBits);
                records[prefix]++;
                outputBytes[prefix] += dbRecordBytes;
                if (text) {
                    textBytes[prefix] += k + 2L + digits(count);
                }
            }
            drain(buffer, out);
        }
        Files.delete(bin);

        timers.expand.add(t1 - t0);
        timers.sort.add(t2 - t1);
        timers.count.add(System.nanoTime() - t2);
        return new Part(file, records, outputBytes, textBytes,
                new Tally(n, unique, singletons, below, storedTotal, maxCount));
    }

    // ---- Stage 3: write all bins in global order ----

    private Buckets writeSorted(List<Part> parts, Path output, ExecutorService pool,
                                int threads, Timers timers) throws Exception {
        long dataStart = KmerDB.HEADER_BYTES + 8L * ((1 << indexBits) + 1);
        int[] buckets = new int[1 << indexBits];
        Path textOutput = text ? textPathFor(output) : null;
        Logger.info(CLASS_NAME, "Stage 3: Writing sorted bins");
        FileChannel[] in = new FileChannel[parts.size()];
        try (FileChannel out = FileChannel.open(output, CREATE, TRUNCATE_EXISTING, WRITE);
             FileChannel textOut = text
                     ? FileChannel.open(textOutput, CREATE, TRUNCATE_EXISTING, WRITE)
                     : null) {
            for (int i = 0; i < in.length; i++) {
                in[i] = FileChannel.open(parts.get(i).file(), READ);
            }
            List<Callable<Void>> tasks = new ArrayList<>();
            for (Slice slice : planSlices(parts, threads)) {
                tasks.add(() -> {
                    writeSlice(slice, in, out, textOut, dataStart, buckets, timers);
                    return null;
                });
            }
            runAll(pool, tasks);
            return writeHeaderAndIndex(out, buckets); // last, once data is complete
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
        long total = 0, bytes = 0, offset = 0, tBytes = 0, tOffset = 0;

        for (int prefix = 0; prefix < (1 << sliceBits); prefix++) {
            for (int i = 0; i < parts.size(); i++) {
                int r = parts.get(i).records()[prefix];
                count[i] += r;
                total += r;
                bytes += parts.get(i).outputBytes()[prefix];
                tBytes += parts.get(i).textBytes()[prefix];
            }
            boolean last = prefix == (1 << sliceBits) - 1;
            if (total < target && !last) continue;

            slices.add(new Slice(next.clone(), count, Math.toIntExact(total),
                    offset, Math.toIntExact(bytes), tOffset, Math.toIntExact(tBytes)));
            for (int i = 0; i < parts.size(); i++) next[i] += count[i];
            offset += bytes;
            tOffset += tBytes;
            count = new int[parts.size()];
            total = bytes = tBytes = 0;
        }
        return slices;
    }

    private void writeSlice(Slice slice, FileChannel[] in, FileChannel out, FileChannel textOut,
                            long dataStart, int[] buckets, Timers timers) throws IOException {
        long t0 = System.nanoTime();
        int stride = words + 1;
        long[] entries = new long[Math.multiplyExact(slice.total(), stride)];
        int n = 0;

        for (int i = 0; i < in.length; i++) {
            if (slice.count()[i] == 0) continue;
            ByteBuffer b = ByteBuffer.allocate(
                    Math.multiplyExact(slice.count()[i], tempRecordBytes));
            long start = slice.first()[i] * tempRecordBytes;
            while (b.hasRemaining()) {
                if (in[i].read(b, start + b.position()) < 0) throw new EOFException();
            }
            b.flip();
            while (b.hasRemaining()) {
                for (int w = 0; w < words; w++) entries[n++] = b.getLong();
                entries[n++] = b.getInt();
            }
        }
        long t1 = System.nanoTime();
        KmerSort.sort(entries, k, stride, slice.total());
        long t2 = System.nanoTime();

        ByteBuffer binBuf = ByteBuffer.allocate(slice.bytes());
        ByteBuffer txtBuf = text ? ByteBuffer.allocate(slice.textBytes()) : null;
        long[] kmer = new long[words];

        for (int p = 0; p < entries.length; p += stride) {
            System.arraycopy(entries, p, kmer, 0, words);
            int count = (int) entries[p + words];

            putSuffix(binBuf, kmer);
            binBuf.putInt(count);
            buckets[prefixOf(kmer, 0, indexBits)]++;

            if (text) {
                putLine(txtBuf, kmer, count);
            }
        }

        binBuf.flip();
        while (binBuf.hasRemaining()) {
            out.write(binBuf, dataStart + slice.offset() + binBuf.position());
        }
        if (text) {
            txtBuf.flip();
            while (txtBuf.hasRemaining()) {
                textOut.write(txtBuf, slice.textOffset() + txtBuf.position());
            }
        }

        timers.mergeRead.add(t1 - t0);
        timers.mergeSort.add(t2 - t1);
        timers.mergeWrite.add(System.nanoTime() - t2);
    }

    private Buckets writeHeaderAndIndex(FileChannel out, int[] buckets) throws IOException {
        ByteBuffer b = ByteBuffer.allocate(1 << 16);
        long position = KmerDB.HEADER_BYTES;
        long total = 0, used = 0, largest = 0;
        b.putLong(0);
        for (int count : buckets) {
            if (!b.hasRemaining()) position = writeAt(out, b, position);
            total += count;
            if (count > 0) used++;
            largest = Math.max(largest, count);
            b.putLong(total);
        }
        writeAt(out, b, position);

        b.putInt(KmerDB.MAGIC).putInt(KmerDB.VERSION).putInt(k).putInt(indexBits)
                .putInt(minCount).putInt(skip).putLong(total);
        writeAt(out, b, 0);
        return new Buckets(used, largest);
    }

    // ---- Logging ----

    private void logSummary(Input input, Tally tally, Buckets buckets, Path output,
                            long split, long count, long write, long total,
                            Timers t) throws IOException {
        long fileBytes = KmerDB.HEADER_BYTES + 8L * ((1L << indexBits) + 1)
                + tally.stored() * dbRecordBytes;

        KmerDBLog log = new KmerDBLog(CLASS_NAME)
                .title("Count summary")
                .row("Output", "%s", output)
                .row("K-mer length", "%d", k);
        if (skip > 1) log.row("Skip", "%d", skip);
        if (minCount > 1) log.row("Min count", "%d", minCount);
        log.count("Sequences", input.sequences())
                .count("Bases", input.bases())
                .count("Total k-mers", tally.total())
                .count("Unique k-mers", tally.unique())
                .count("Count = 1", tally.singletons());
        if (tally.below() > 0) {
            log.count("Filtered (< min)", tally.below())
                    .count("Stored", tally.stored());
        }
        log.count("Highest count", tally.maxCount())
                .row("Database size (MB)", "%,.1f", fileBytes / 1e6);
        if (text) {
            long textBytes = Files.size(textPathFor(output));
            log.row("Text size (GB)", "%.2f", textBytes / 1e9);
        }

        log.title("Elapsed time")
                .time("Split", split)
                .time("Sort and count", count)
                .time("Merge and write", write)
                .time("Total", total);

        if (verbose) {
            log.title("Internals")
                    .count("Super-k-mers", input.superKmers())
                    .count("Temp size (bytes)", input.tempBytes())
                    .row("Suffix size (bytes)", "%d", suffixBytes)
                    .row("Record size (bytes)", "%d", dbRecordBytes)
                    .row("Index prefix length", "%d", indexBits / 2)
                    .count("Used buckets", buckets.used())
                    .row("Average bucket size", "%.1f",
                            buckets.used() == 0 ? 0.0 : (double) tally.stored() / buckets.used())
                    .count("Largest bucket size", buckets.largest())
                    .title("Time summed over threads")
                    .time("Expand super-k-mers", t.expand.sum())
                    .time("Sort bins", t.sort.sum())
                    .time("Count and save bins", t.count.sum())
                    .time("Merge: read", t.mergeRead.sum())
                    .time("Merge: sort", t.mergeSort.sum())
                    .time("Merge: encode and write", t.mergeWrite.sum());
        }
        log.end();
    }

    // ---- Helpers ----

    private static Path textPathFor(Path output) {
        return output.resolveSibling(output.getFileName() + ".tsv");
    }

    /** Writes the low suffixBytes of the k-mer, most significant byte first. */
    private void putSuffix(ByteBuffer out, long[] kmer) {
        for (int b = suffixBytes - 1; b >= 0; b--) {
            out.put((byte) (kmer[b >>> 3] >>> ((b & 7) << 3)));
        }
    }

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