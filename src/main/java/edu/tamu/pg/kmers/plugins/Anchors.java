package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.KmerDB;
import edu.tamu.pg.kmers.data.SequenceReader;
import edu.tamu.pg.kmers.tasks.SuperKmerCounter;
import edu.tamu.pg.kmers.utils.KmerDBLog;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicLong;

@Command(
        name = "anchors",
        description = "Extract single-copy regions (anchors) from sequence records",
        mixinStandardHelpOptions = true,
        sortOptions = false,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class
)
public class Anchors implements Runnable {

    private static final String CLASS_NAME = Anchors.class.getSimpleName();
    private static final long MAX_PENDING_BASES = 256_000_000L;
    private static final int FASTA_LINE_WIDTH = 80;
    private static final long PROGRESS_SEQ_STEP = 1_000L;
    private static final long PROGRESS_BASES_STEP = 5L << 20; // 5 MB
    private static final int CHUNK = 1 << 20;
    private static final int LARGE_RECORD = 4 * CHUNK;
    private static final byte SINGLE = 1, REPEAT = 2; // 0 = ambiguous k-mer

    @Option(names = {"-i", "--input"}, required = true,
            description = "Input FASTA/FASTQ or list file for the genome")
    private Path input;

    @Option(names = {"-o", "--output"}, required = true,
            description = "Output FASTA file for extracted single-copy regions")
    private Path output;

    @Option(names = {"-d", "--db"},
            description = "Use an existing KmerDB (.bin) file instead of counting")
    private Path dbFile;

    @Option(names = {"--save-db"},
            description = "Keep a KmerDB of all k-mers beside the output")
    private boolean saveDb;

    @Option(names = {"-k", "--kmer"}, defaultValue = "31",
            description = "K-mer size [${DEFAULT-VALUE}]")
    private int k;

    @Option(names = {"-c", "--min-count"}, defaultValue = "2",
            description = "K-mers with this count or more are repeats [${DEFAULT-VALUE}]")
    private int minCount;

    @Option(names = {"-b", "--bins"}, defaultValue = "128",
            description = "Number of bins, power of two [${DEFAULT-VALUE}]")
    private int bins;

    @Option(names = {"-p", "--prefix"}, defaultValue = "10",
            description = "Index prefix length in bases, 6-13 [${DEFAULT-VALUE}]")
    private int indexPrefix;

    @Option(names = {"--min-length"}, defaultValue = "100",
            description = "Minimum anchor length in bases [${DEFAULT-VALUE}]")
    private int minLength;

    @Option(names = {"--max-gap"}, defaultValue = "50",
            description = "Maximum gap in bases to merge adjacent anchors [${DEFAULT-VALUE}]")
    private int maxGap;

    @Option(names = {"--strict"},
            description = "Exclude bases overlapping neighboring repeated k-mers")
    private boolean strict;

    @Option(names = {"-t", "--threads"}, defaultValue = "0",
            description = "Threads [0 = all cores]")
    private int threads;

    private record Region(int start, int end) {}

    private record Result(String fasta, String bed, int rawAnchors, int mergedAnchors) {}

    private record Pending(Future<Result> result, int bases) {}

    @Override
    public void run() {
        validateParameters();
        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();
        Utils.printCommandLine(new CommandLine(this), CLASS_NAME);

        Path outDir = output.toAbsolutePath().getParent();
        Path bedOutput = bedPathFor(output);
        ExecutorService pool = Executors.newFixedThreadPool(t);
        Path tempDb = null;

        try {
            Files.createDirectories(outDir);
            long t0 = System.nanoTime();

            Path dbPath = dbFile;
            if (dbPath == null) {
                if (saveDb) {
                    dbPath = outDir.resolve(output.getFileName() + ".k" + k + ".bin");
                } else {
                    tempDb = Files.createTempFile(outDir, "anchors-", ".bin");
                    dbPath = tempDb;
                }
                Logger.info(CLASS_NAME, "Counting k-mers (k=" + k + ", minCount=" + minCount + ")");
                // a temporary DB needs only the repeats: absent means single copy
                int storeMin = saveDb ? 1 : minCount;
                try (SequenceReader reader = SequenceReader.open(input)) {
                    new SuperKmerCounter(k, 1, bins, storeMin, false, indexPrefix)
                            .run(reader, dbPath, t);
                }
            }
            long t1 = System.nanoTime();

            KmerDB db = new KmerDB(dbPath);
            if (db.skip() != 1 || db.minCount() > minCount) {
                throw new IllegalArgumentException(
                        "KmerDB needs skip=1 and minCount <= " + minCount + ": " + dbPath);
            }
            db.preload();
            long t2 = System.nanoTime();

            Logger.info(CLASS_NAME, "Writing anchor FASTA to " + output);
            Logger.info(CLASS_NAME, "Writing anchor BED to " + bedOutput);

            ArrayDeque<Pending> pending = new ArrayDeque<>();
            long pendingBases = 0;
            long sequencesRead = 0;
            long basesRead = 0;
            long lastReportBases = 0;
            long totalRawAnchors = 0;
            long totalMergedAnchors = 0;
            AtomicLong sequencesDone = new AtomicLong();

            try (SequenceReader reader = SequenceReader.open(input);
                 BufferedWriter fastaOut = Files.newBufferedWriter(output);
                 BufferedWriter bedOut = Files.newBufferedWriter(bedOutput)) {

                Sink sink = new Sink(fastaOut, bedOut);
                for (Fasta record : reader) {
                    sequencesRead++;
                    basesRead += record.length();
                    if (sequencesRead % PROGRESS_SEQ_STEP == 0
                            || basesRead - lastReportBases >= PROGRESS_BASES_STEP) {
                        Logger.clearProgress();
                        System.out.printf("\rReading sequences: %,d sequences (%,d bases)...",
                                sequencesRead, basesRead);
                        System.out.flush();
                        lastReportBases = basesRead;
                    }

                    if (record.length() >= LARGE_RECORD) {
                        while (!pending.isEmpty()) { // keep output in input order
                            sink.write(pending.remove().result().get());
                        }
                        pendingBases = 0;
                        // all threads work on this record, so no copy is needed
                        sink.write(processLarge(record, db, pool, sequencesDone, sequencesRead));
                        continue;
                    }

                    final long seqId = sequencesRead;
                    Fasta copy = record.copy();
                    pending.add(new Pending(
                            pool.submit(() -> process(copy, db, sequencesDone, seqId)),
                            copy.length()));
                    pendingBases += copy.length();
                    // limit both the number of records and the bases held in memory
                    while (pending.size() >= 4 * t || pendingBases > MAX_PENDING_BASES) {
                        Pending p = pending.remove();
                        sink.write(p.result().get());
                        pendingBases -= p.bases();
                    }
                }
                while (!pending.isEmpty()) {
                    sink.write(pending.remove().result().get());
                }
                totalRawAnchors = sink.rawAnchors;
                totalMergedAnchors = sink.mergedAnchors;
            }
            if (sequencesRead > 0) {
                Logger.clearProgress();
            }
            long t3 = System.nanoTime();

            Logger.info(CLASS_NAME, String.format(
                    "Processed %,d sequences (%,d bases): found %,d anchors, merged into %,d anchors",
                    sequencesRead, basesRead, totalRawAnchors, totalMergedAnchors));
            Logger.info(CLASS_NAME, "Wrote anchor FASTA to " + output);
            Logger.info(CLASS_NAME, "Wrote anchor BED to " + bedOutput);

            new KmerDBLog(CLASS_NAME)
                    .title("Elapsed time")
                    .time("Count k-mers", t1 - t0)
                    .time("Load database", t2 - t1)
                    .time("Extract and write anchors", t3 - t2)
                    .time("Total", t3 - t0)
                    .end();

        } catch (Exception e) {
            Logger.clearProgress();
            throw new RuntimeException(e);
        } finally {
            pool.shutdownNow();
            if (tempDb != null) {
                try {
                    Files.deleteIfExists(tempDb);
                } catch (IOException e) {
                    Logger.info(CLASS_NAME, "Could not delete temporary file " + tempDb);
                }
            }
        }
    }

    private Result process(Fasta record, KmerDB db, AtomicLong done, long seqNumber) {
        Collector collector = new Collector(db.k());
        record.forEachKmer(db.k(), true,
                (pos, kmer) -> collector.accept(pos, isRepeat(db, kmer)));
        return finish(record, collector, done, seqNumber);
    }

    /** Looks up one large record using all threads. Call from the main thread only. */
    private Result processLarge(Fasta record, KmerDB db, ExecutorService pool,
                                AtomicLong done, long seqNumber) throws Exception {
        int kmerLen = db.k();
        int windows = record.length() - kmerLen + 1;
        byte[] status = new byte[windows];

        List<Callable<Void>> tasks = new ArrayList<>();
        for (int s = 0; s < windows; s += CHUNK) {
            int from = s;
            int to = (int) Math.min(record.length(), (long) s + CHUNK + kmerLen - 1);
            tasks.add(() -> {
                record.forEachKmer(kmerLen, true, from, to,
                        (pos, kmer) -> status[pos] = isRepeat(db, kmer) ? REPEAT : SINGLE);
                return null;
            });
        }
        for (Future<Void> f : pool.invokeAll(tasks)) {
            f.get();
        }

        Collector collector = new Collector(kmerLen);
        for (int pos = 0; pos < windows; pos++) {
            if (status[pos] != 0) {
                collector.accept(pos, status[pos] == REPEAT);
            }
        }
        return finish(record, collector, done, seqNumber);
    }

    private boolean isRepeat(KmerDB db, long[] kmer) {
        long idx = db.indexOfCanonical(kmer);
        return idx >= 0 && db.countAt(idx) >= minCount;
    }

    private Result finish(Fasta record, Collector collector, AtomicLong sequencesDone,
                          long seqNumber) {
        collector.close();
        String chrom = record.getNameString().replace('\t', ' ');
        int mergedCount = collector.regions.size();

        long done = sequencesDone.incrementAndGet();
        if (done <= 20 || done % PROGRESS_SEQ_STEP == 0) {
            Logger.info(CLASS_NAME, String.format(
                    "Sequence #%d (%s): found %d anchors, merged into %d anchors",
                    seqNumber, chrom, collector.rawCount, mergedCount));
        }

        StringBuilder fasta = new StringBuilder();
        StringBuilder bed = new StringBuilder();
        int id = 0;
        for (Region r : collector.regions) {
            String name = chrom + "_" + id++;
            fasta.append('>').append(name).append(' ')
                    .append(chrom).append(':').append(r.start()).append('-').append(r.end())
                    .append('\n');
            appendWrapped(fasta, record.getSequenceString(r.start(), r.end()), FASTA_LINE_WIDTH);
            bed.append(chrom).append('\t').append(r.start()).append('\t')
                    .append(r.end()).append('\t').append(name).append('\n');
        }
        return new Result(fasta.toString(), bed.toString(), collector.rawCount, mergedCount);
    }

    private static void appendWrapped(StringBuilder out, String seq, int width) {
        for (int pos = 0; pos < seq.length(); pos += width) {
            int end = Math.min(seq.length(), pos + width);
            out.append(seq, pos, end).append('\n');
        }
    }

    /** Builds merged single-copy regions from k-mers given in position order. */
    private final class Collector {
        private final int length;
        final List<Region> regions = new ArrayList<>();
        int rawCount;
        private int start = -1, end, lastPos = -1, repeatEnd = -1;

        Collector(int length) {
            this.length = length;
        }

        void accept(int pos, boolean repeat) {
            if (lastPos >= 0 && pos > lastPos + 1) close(); // ambiguous bases
            lastPos = pos;

            if (!repeat) {
                if (start < 0) start = strict ? Math.max(pos, repeatEnd) : pos;
                end = pos + length;
                return;
            }
            if (start >= 0) {
                if (strict) end = Math.min(end, pos);
                close();
            }
            if (strict) repeatEnd = pos + length;
        }

        void close() {
            if (start >= 0 && end - start >= minLength) {
                rawCount++;
                int last = regions.size() - 1;
                if (last >= 0 && start - regions.get(last).end() <= maxGap) {
                    Region p = regions.get(last);
                    regions.set(last, new Region(p.start(), Math.max(p.end(), end)));
                } else {
                    regions.add(new Region(start, end));
                }
            }
            start = -1;
        }
    }

    private static final class Sink {
        private final BufferedWriter fastaOut, bedOut;
        long rawAnchors, mergedAnchors;

        Sink(BufferedWriter fastaOut, BufferedWriter bedOut) {
            this.fastaOut = fastaOut;
            this.bedOut = bedOut;
        }

        void write(Result r) throws IOException {
            fastaOut.write(r.fasta());
            bedOut.write(r.bed());
            rawAnchors += r.rawAnchors();
            mergedAnchors += r.mergedAnchors();
        }
    }

    private static Path bedPathFor(Path fasta) {
        String name = fasta.getFileName().toString();
        int dot = name.lastIndexOf('.');
        return fasta.resolveSibling((dot > 0 ? name.substring(0, dot) : name) + ".bed");
    }

    private void validateParameters() {
        require(Files.isRegularFile(input), "Input file does not exist: " + input);
        require(dbFile == null || Files.isRegularFile(dbFile), "KmerDB not found: " + dbFile);
        require(k > 0 && k % 2 == 1, "K-mer size must be a positive odd integer");
        require(minCount >= 2, "min-count must be at least 2");
        require(bins > 0 && Integer.bitCount(bins) == 1, "bins must be a power of two");
        require(indexPrefix >= 6 && indexPrefix <= 13, "prefix must be between 6 and 13");
        require(minLength >= 1, "min-length must be at least 1");
        require(maxGap >= 0, "max-gap must not be negative");
        require(threads >= 0, "threads must not be negative");
        require(!bedPathFor(output).equals(output), "Output FASTA must not end in .bed");
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }
}