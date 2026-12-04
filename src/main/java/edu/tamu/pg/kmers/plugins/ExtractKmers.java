package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.SequenceReader;
import edu.tamu.pg.kmers.utils.KmerDBLog;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicLong;

@Command(
        name = "extract-kmers",
        description = "Extract k-mers from sequence records into a FASTA file",
        mixinStandardHelpOptions = true,
        sortOptions = false,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class
)
public class ExtractKmers implements Runnable {

    private static final String CLASS_NAME = ExtractKmers.class.getSimpleName();
    private static final char[] ALPHABET = {'A', 'C', 'G', 'T'};
    private static final long PROGRESS_SEQ_STEP = 1_000L;
    private static final long PROGRESS_BASES_STEP = 5L << 20; // 5 MB

    @Option(names = {"-i", "--input"}, required = true,
            description = "Input FASTA/FASTQ file (.gz supported) or list file")
    private Path input;

    @Option(names = {"-o", "--output"}, required = true,
            description = "Output FASTA file for extracted k-mers")
    private Path output;

    @Option(names = {"-k", "--kmer"}, defaultValue = "31",
            description = "K-mer size [${DEFAULT-VALUE}]")
    private int k = 31;

    @Option(names = {"-s", "--skip"}, defaultValue = "1",
            description = "Extract every nth k-mer [${DEFAULT-VALUE}]")
    private int skip = 1;

    @Option(names = {"-c", "--canonical"}, defaultValue = "false",
            description = "Use canonical k-mers [${DEFAULT-VALUE}]")
    private boolean canonical = false;

    @Option(names = {"-t", "--threads"}, defaultValue = "0",
            description = "Threads [0 = all cores]")
    private int threads = 0;

    private record Extraction(String fasta, long count) {}

    @Override
    public void run() {
        validateParameters();
        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();
        Utils.printCommandLine(new CommandLine(this), CLASS_NAME);

        Path outDir = output.toAbsolutePath().getParent();
        ExecutorService pool = Executors.newFixedThreadPool(t);
        long t0 = System.nanoTime();

        long sequencesRead = 0;
        long basesRead = 0;
        long lastReportBases = 0;
        long totalExtracted = 0;

        try {
            if (outDir != null) {
                Files.createDirectories(outDir);
            }

            ArrayDeque<Future<Extraction>> pending = new ArrayDeque<>();
            try (SequenceReader reader = SequenceReader.open(input);
                 BufferedWriter out = Files.newBufferedWriter(output)) {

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

                    Fasta copy = record.copy();
                    pending.add(pool.submit(() -> extractForRecord(copy, k, skip, canonical)));
                    if (pending.size() >= 4 * t) {
                        Extraction ex = pending.remove().get();
                        totalExtracted += ex.count();
                        out.write(ex.fasta());
                    }
                }
                while (!pending.isEmpty()) {
                    Extraction ex = pending.remove().get();
                    totalExtracted += ex.count();
                    out.write(ex.fasta());
                }
            }

            if (sequencesRead > 0) {
                Logger.clearProgress();
            }
            long t1 = System.nanoTime();

            Logger.info(CLASS_NAME, String.format(
                    "Extracted %,d k-mers from %,d sequences to %s",
                    totalExtracted, sequencesRead, output));

        } catch (Exception e) {
            Logger.clearProgress();
            throw new RuntimeException(e);
        } finally {
            pool.shutdownNow();
        }
    }

    private static Extraction extractForRecord(Fasta record, int k, int skip, boolean canonical) {
        String baseName = record.getNameString().replace('\t', ' ');
        StringBuilder sb = new StringBuilder();
        AtomicLong kmerNum = new AtomicLong();
        char[] buf = new char[k];

        record.forEachKmer(k, canonical, 0, record.length(), skip, (pos, kmer) -> {
            long num = kmerNum.incrementAndGet();
            decodeKmer(kmer, k, buf);
            sb.append('>').append(baseName).append(':').append(num)
                    .append(' ').append(baseName).append(':').append(pos).append('-').append(pos + k)
                    .append('\n')
                    .append(buf)
                    .append('\n');
        });

        return new Extraction(sb.toString(), kmerNum.get());
    }

    /**
     * Decodes a packed k-mer (MSB-first within each 32-base word, kmer[0] lowest word)
     * into ACGT characters.
     */
    private static void decodeKmer(long[] kmer, int k, char[] out) {
        for (int i = 0; i < k; i++) {
            int rev = k - 1 - i;
            int code = (int) (kmer[rev >>> 5] >>> ((rev & 31) << 1)) & 3;
            out[i] = ALPHABET[code];
        }
    }

    private void validateParameters() {
        if (input == null || !Files.isRegularFile(input)) {
            throw new IllegalArgumentException("Input file does not exist: " + input);
        }
        if (k < 1) {
            throw new IllegalArgumentException("K-mer size must be positive: " + k);
        }
        if (skip < 1) {
            throw new IllegalArgumentException("Skip must be positive: " + skip);
        }
        if (threads < 0) {
            throw new IllegalArgumentException("Threads must not be negative: " + threads);
        }
    }
}