package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.KmerDB;
import edu.tamu.pg.kmers.data.SequenceReader;
import edu.tamu.pg.kmers.tasks.KmerSort;
import edu.tamu.pg.kmers.utils.KmerDBLog;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.BufferedOutputStream;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.concurrent.atomic.AtomicLong;

@Command(name = "count-reads", description = "Count reads matching reference k-mers per sequence",
        mixinStandardHelpOptions = true,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class)
public class CountReads implements Runnable {

    private static final String CLASS_NAME = CountReads.class.getSimpleName();
    private static final int CHUNK_SIZE = 1_000_000;
    private static final int BATCH_SIZE = 4_000;
    private static final int REF_BATCH_SIZE = 512;
    private static final int OUT_BUFFER_BYTES = 1 << 20; // 1 MB
    private static final long REPORT_INTERVAL = 1_000_000L;

    @Option(names = {"-r", "--reference"}, required = true,
            description = "Reference FASTA file containing sequences to count reads for")
    private Path refFile;

    @Option(names = {"-d", "--db"}, required = true,
            description = "Input reference KmerDB (.bin) file. Make sure to run 'kmers count' with the same reference FASTA file to generate this KmerDB file first.")
    private Path dbFile;

    @Option(names = {"-i", "--input"}, required = true, split = ",", arity = "1..*",
            description = "Input read file(s) or list file(s)")
    private List<Path> readFiles;

    @Option(names = {"-o", "--output"}, required = true, description = "Output TSV file")
    private Path outFile;

    @Option(names = {"-s", "--samplename"}, description = "Sample name to use in output file (default: derived from input file name)")
    private String sampleName;

    @Option(names = {"--relax"},
            description = "Stop checking remaining k-mers in a read after the first match")
    private boolean relax = false;

    @Option(names = {"-t", "--threads"}, defaultValue = "0",
            description = "Threads [0 = all cores]")
    private int threads = 0;

    @Override
    public void run() {
        if (threads < 0) {
            throw new IllegalArgumentException("Invalid threads count: " + threads);
        }
        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();

        Utils.printCommandLine(new CommandLine(this), CLASS_NAME);
        ExecutorService pool = Executors.newFixedThreadPool(t);

        try {
            long t0 = System.nanoTime();
            KmerDB db = new KmerDB(dbFile);
            db.preload();
            db.printSummary();
            long t1 = System.nanoTime();

            int kmerLen = db.k();
            int skip = Math.max(1, db.skip());
            long records = db.size();
            AtomicIntegerArray[] hits =
                    new AtomicIntegerArray[Math.toIntExact((records + CHUNK_SIZE - 1) / CHUNK_SIZE)];
            for (int c = 0; c < hits.length; c++) {
                hits[c] = new AtomicIntegerArray(
                        (int) Math.min(CHUNK_SIZE, records - (long) c * CHUNK_SIZE));
            }

            AtomicLong totalReads = new AtomicLong();
            AtomicLong matchedReads = new AtomicLong();
            ArrayDeque<Future<?>> pending = new ArrayDeque<>();

            for (Path input : readFiles) {
                try (SequenceReader reader = SequenceReader.open(input)) {
                    List<Fasta> batch = new ArrayList<>(BATCH_SIZE);
                    for (Fasta rec : reader) {
                        batch.add(rec.copy());
                        if (batch.size() < BATCH_SIZE) continue;
                        List<Fasta> full = batch;
                        batch = new ArrayList<>(BATCH_SIZE);
                        pending.add(pool.submit(
                                () -> scoreReads(full, kmerLen, db, hits, totalReads, matchedReads)));
                        if (pending.size() >= 2 * t) pending.remove().get();
                    }
                    if (!batch.isEmpty()) {
                        List<Fasta> rest = batch;
                        pending.add(pool.submit(
                                () -> scoreReads(rest, kmerLen, db, hits, totalReads, matchedReads)));
                    }
                }
            }
            while (!pending.isEmpty()) pending.remove().get();
            long t2 = System.nanoTime();
            Logger.clearProgress();

            long total = totalReads.get();
            long matched = matchedReads.get();
            Logger.info(CLASS_NAME, String.format("Reads: %,d total, %,d matched (%.2f%%)",
                    total, matched, total > 0 ? matched * 100.0 / total : 0.0));

            writeSequenceTable(db, kmerLen, skip, hits, pool, t);
            long t3 = System.nanoTime();
            Logger.info(CLASS_NAME, "Wrote sequence counts to " + outFile);

            new KmerDBLog(CLASS_NAME)
                    .title("Elapsed time")
                    .time("Load database", t1 - t0)
                    .time("Score reads", t2 - t1)
                    .time("Write sequence table", t3 - t2)
                    .time("Total", t3 - t0)
                    .row("Reads per second", "%,.0f", total / Math.max((t2 - t1) / 1e9, 1e-9))
                    .end();

        } catch (Exception e) {
            Logger.clearProgress();
            throw new RuntimeException(e);
        } finally {
            pool.shutdownNow();
        }
    }

    private void scoreReads(List<Fasta> batch, int kmerLen, KmerDB db, AtomicIntegerArray[] hits,
                            AtomicLong totalReads, AtomicLong matchedReads) {
        long localMatched = 0;
        boolean[] hit = new boolean[1];
        Fasta.KmerConsumer consumer = (pos, kmer) -> {
            if (relax && hit[0]) return;
            long idx = db.indexOfCanonical(kmer);
            if (idx >= 0 && db.countAt(idx) == 1) {
                hits[(int) (idx / CHUNK_SIZE)].incrementAndGet((int) (idx % CHUNK_SIZE));
                hit[0] = true;
            }
        };

        for (Fasta read : batch) {
            hit[0] = false;
            read.forEachKmer(kmerLen, true, consumer);
            if (hit[0]) localMatched++;
        }
        matchedReads.addAndGet(localMatched);

        long after = totalReads.addAndGet(batch.size());
        if (after / REPORT_INTERVAL > (after - batch.size()) / REPORT_INTERVAL) {
            Logger.clearProgress();
            System.out.printf("\rProcessed %,d reads...", after);
            System.out.flush();
        }
    }

    private void writeSequenceTable(KmerDB db, int kmerLen, int skip, AtomicIntegerArray[] hits,
                                    ExecutorService pool, int t) throws Exception {
        ArrayDeque<Future<String>> pending = new ArrayDeque<>();
        Logger.info(CLASS_NAME, "Writing sequence table to " + outFile);
        try (SequenceReader refReader = SequenceReader.open(refFile);
             BufferedWriter w = new BufferedWriter(
                     new OutputStreamWriter(
                             new BufferedOutputStream(
                                     Files.newOutputStream(outFile), OUT_BUFFER_BYTES),
                             StandardCharsets.UTF_8))) {
            String sampleLabel = (sampleName != null && !sampleName.isBlank())
                    ? sampleName.trim()
                    : deriveSampleName(readFiles.get(0));
            w.write("##sampleName=" + sampleLabel);
            w.newLine();
            w.write("##kmerSize=" + kmerLen);
            w.newLine();
            w.write("##skipSize=" + skip);
            w.newLine();
            w.write("Name\tLength\tTotalKmers\tUniqueKmers\t"
                    + "SingleCopyInDB\tCoveredKmers\tNumReads");
            w.newLine();

            List<Fasta> batch = new ArrayList<>(REF_BATCH_SIZE);
            for (Fasta seq : refReader) {
                batch.add(seq.copy());
                if (batch.size() < REF_BATCH_SIZE) continue;
                List<Fasta> full = batch;
                batch = new ArrayList<>(REF_BATCH_SIZE);
                pending.add(pool.submit(() -> summarizeBatch(full, db, kmerLen, skip, hits)));
                if (pending.size() >= 2 * t) w.write(pending.remove().get());
            }
            if (!batch.isEmpty()) {
                List<Fasta> rest = batch;
                pending.add(pool.submit(() -> summarizeBatch(rest, db, kmerLen, skip, hits)));
            }
            while (!pending.isEmpty()) w.write(pending.remove().get());
        }
    }

    private String deriveSampleName(Path path) {
        String name = path.getFileName().toString();
        int dot = name.lastIndexOf('.');
        if (dot > 0) {
            name = name.substring(0, dot);
        }
        return name;
    }

    private static String summarizeBatch(List<Fasta> batch, KmerDB db, int kmerLen, int skip,
                                         AtomicIntegerArray[] hits) {
        int words = (kmerLen - 1) / 32 + 1;
        long[] key = new long[words];
        StringBuilder sb = new StringBuilder(batch.size() * 96);

        for (Fasta seq : batch) {
            summarizeSequence(seq, db, hits, skip, kmerLen, words, key, sb);
        }
        return sb.toString();
    }

    private static void summarizeSequence(Fasta seq, KmerDB db, AtomicIntegerArray[] hits,
                                          int skip, int kmerLen, int words, long[] key,
                                          StringBuilder sb) {
        int windows = Math.max(0, seq.length() - kmerLen + 1);
        int maxSampled = windows > 0 ? (windows + skip - 1) / skip : 0;
        long[] all = new long[Math.multiplyExact(maxSampled, words)];
        int[] n = {0};

        seq.forEachKmerWithSkip(kmerLen, true, skip, (pos, kmer) -> {
            System.arraycopy(kmer, 0, all, n[0], words);
            n[0] += words;
        });

        int sampled = n[0] / words;
        KmerSort.sort(all, kmerLen, words, sampled);

        long unique = 0, singleCopy = 0, covered = 0, numReads = 0;

        for (int i = 0, j; i < sampled; i = j) {
            j = i + 1;
            while (j < sampled && Arrays.equals(all, i * words, (i + 1) * words,
                    all, j * words, (j + 1) * words)) {
                j++;
            }
            unique++;
            System.arraycopy(all, i * words, key, 0, words);
            long idx = db.indexOfCanonical(key);
            if (idx >= 0 && db.countAt(idx) == 1) {
                singleCopy++;
                int h = hits[(int) (idx / CHUNK_SIZE)].get((int) (idx % CHUNK_SIZE));
                numReads += h;
                if (h > 0) covered++;
            }
        }

        appendSanitized(sb, seq.getNameString()).append('\t');
        sb.append(seq.length()).append('\t')
                .append(windows).append('\t')
                .append(unique).append('\t')
                .append(singleCopy).append('\t')
                .append(covered).append('\t')
                .append(numReads).append('\n');
    }

    private static StringBuilder appendSanitized(StringBuilder sb, String value) {
        for (int i = 0; i < value.length(); i++) {
            char c = value.charAt(i);
            sb.append(c == '\t' ? ' ' : c);
        }
        return sb;
    }
}