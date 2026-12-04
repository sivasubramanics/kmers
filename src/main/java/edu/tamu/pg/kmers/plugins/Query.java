package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.FastaReader;
import edu.tamu.pg.kmers.data.KmerDB;
import edu.tamu.pg.kmers.tasks.KmerSort;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.concurrent.*;

@Command(name = "query", description = "Query kmer counts", mixinStandardHelpOptions = true,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class)
public class Query implements Runnable {

    @Option(names = {"-k", "--kmerdb"}, description = "Input KmerDB file", required = true)
    private Path kmerDBFile;

    @Option(names = {"-i", "--input"}, description = "Input fasta file", required = true)
    private Path fastaFile;

    @Option(names = {"-o", "--output"}, description = "Output TSV file", required = true)
    private Path outFile;

    @Option(names = {"-t", "--threads"}, description = "Threads [0 = all cores]", defaultValue = "0")
    private int threads = 0;

    private final String CLASS_NAME = Query.class.getSimpleName();
    private static final long PROGRESS_BASES_STEP = 5L << 20; // 5 MB
    private static final long PROGRESS_SEQ_STEP = 1000L;

    private record Result(String name, int length, long total, long unique,
                          long present, long uniquePresent, long cumcount) {
        String toLine() {
            return String.join("\t", name.replace('\t', ' '), Integer.toString(length),
                    Long.toString(total), Long.toString(unique),
                    Long.toString(present), Long.toString(uniquePresent), Long.toString(cumcount));
        }
    }

    public Query() {
    }

    public Query(Path kmerDBFile, Path fastaFile, Path outFile) {
        this.kmerDBFile = kmerDBFile;
        this.fastaFile = fastaFile;
        this.outFile = outFile;
    }

    @Override
    public void run() {
        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();
        Utils.printCommandLine(new picocli.CommandLine(this), CLASS_NAME);
        ExecutorService pool = Executors.newFixedThreadPool(t);
        long t0 = System.nanoTime();
        long sequences = 0;
        long bases = 0;
        long lastReportBases = 0;
        try (FastaReader reader = new FastaReader(fastaFile);
             BufferedWriter out = Files.newBufferedWriter(outFile)) {

            KmerDB db = new KmerDB(kmerDBFile);
            db.preload();
            db.printSummary();


            out.write("name\tlength\ttotal_kmers\tunique_kmers\tkmers_in_db\tunique_kmers_in_db\tcumulative_count\n");

            // at most t records in memory; results are written in input order
            // at most t records in memory; results are written in input order
            ArrayDeque<Future<Result>> pending = new ArrayDeque<>();
            for (Fasta record : reader) {
                sequences++;
                bases += record.length();
                if (sequences % PROGRESS_SEQ_STEP == 0 || bases - lastReportBases >= PROGRESS_BASES_STEP) {
                    Logger.clearProgress();
                    System.out.printf("\rQueried %,d sequences (%,d bases)", sequences, bases);
                    System.out.flush();
                    lastReportBases = bases;
                }

                Fasta copy = record.copy(); // the reader reuses its record
                pending.add(pool.submit(() -> analyze(db, copy)));
                if (pending.size() >= t) {
                    write(out, pending.remove());
                }
            }
            while (!pending.isEmpty()) {
                write(out, pending.remove());
            }

            if (sequences > 0) {
                Logger.clearProgress();
            }

        } catch (IOException | InterruptedException | ExecutionException e) {
            throw new RuntimeException(e);
        } finally {
            pool.shutdownNow();
        }
        Logger.info(CLASS_NAME, String.format("Queried %,d sequences (%,d bases) in %.2f seconds", sequences, bases, (System.nanoTime() - t0) * 1e-9));
        Logger.info(CLASS_NAME, "Results written to " + outFile);
    }

    private static void write(BufferedWriter out, Future<Result> result)
            throws IOException, InterruptedException, ExecutionException {
        out.write(result.get().toLine());
        out.newLine();
    }

    private static Result analyze(KmerDB db, Fasta record) {
        int k = db.k();
        int words = (k - 1) / 32 + 1;
        int windows = Math.max(0, record.length() - k + 1);
        long[] kmers = new long[Math.multiplyExact(windows, words)];
        final int[] used = {0};
        record.forEachKmer(k, true, 0, record.length(), (pos, kmer) -> {
            System.arraycopy(kmer, 0, kmers, used[0], words);
            used[0] += words;
        });
        int total = used[0] / words;
        KmerSort.sort(kmers, k, words, total);

        long unique = 0, present = 0, uniquePresent = 0, cumcount = 0, count = 0;
        long[] key = new long[words];
        for (int i = 0, j; i < total; i = j) {
            j = i + 1;
            while (j < total && Arrays.equals(kmers, i * words, (i + 1) * words,
                    kmers, j * words, (j + 1) * words)) {
                j++;
            }
            unique++;
            System.arraycopy(kmers, i * words, key, 0, words);
            count = db.count(key);
            if (count > 0) {
                uniquePresent++;
                present += j - i;
                cumcount += count;
            }
        }
        return new Result(record.getNameString(), record.length(), total, unique,
                present, uniquePresent, cumcount);
    }
}