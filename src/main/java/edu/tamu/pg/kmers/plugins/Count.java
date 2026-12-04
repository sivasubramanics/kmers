package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.SequenceReader;
import edu.tamu.pg.kmers.tasks.SuperKmerCounter;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;

@Command(name = "count", description = "Count k-mers in a given sequence", sortOptions = false)
public class Count implements Runnable {

    @Option(names = {"-i", "--input"}, required = true,
            description = "Input FASTA/FASTQ file (.gz supported) or list file")
    private Path inFile;

    @Option(names = {"-o", "--output"}, description = "Output file [${DEFAULT-VALUE}]",
            defaultValue = "output.bin")
    private Path outFile = Path.of("output.bin");

    @Option(names = {"-k", "--kmer"}, defaultValue = "31", description = "Kmer size [${DEFAULT-VALUE}]")
    private int k = 31;

    @Option(names = {"-s", "--skip"}, defaultValue = "1", description = "Skip to next nth k-mer [${DEFAULT-VALUE}]")
    private int skip = 1;

    @Option(names = {"-b", "--bins"}, defaultValue = "0",
            description = "Number of bins, power of two; 0 = auto from input size [${DEFAULT-VALUE}]")
    private int bins = 0;

    @Option(names = {"-c", "--min-count"}, defaultValue = "1", description = "Minimum count [${DEFAULT-VALUE}]")
    private int minCount = 1;

    @Option(names = {"-p", "--prefix"}, defaultValue = "10",
            description = "Prefix length in bases, 6-13 [${DEFAULT-VALUE}]")
    private int indexPrefix = 10;

    @Option(names = {"-t", "--threads"}, defaultValue = "0", description = "Number of threads to use; 0 = all cores")
    private int threads = 0;

    @Option(names = "--text", description = "Write text along with a binary KmerDB")
    private boolean text;

    @Option(names = {"-v", "--verbose"}, description = "Print detailed internal and thread metrics")
    private boolean verbose;

    private final String CLASS_NAME = Count.class.getSimpleName();
    private static final int MIN_AUTO_BINS = 2;
    private static final int MAX_AUTO_BINS = 512;
    private static final long TARGET_BIN_BYTES = 32L << 20; // 32 MB

    public Count() {
    }

    public Count(Path inFile) {
        this.inFile = inFile;
    }

    @Override
    public void run() {
        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();
        int effectiveBins = resolveBins(bins, inFile, t);
        validateParameters();
        Utils.printCommandLine(new picocli.CommandLine(this), CLASS_NAME);
        try (SequenceReader reader = SequenceReader.open(inFile)) {
            new SuperKmerCounter(k, skip, effectiveBins, minCount, text, indexPrefix, verbose)
                    .run(reader, outFile, t);
        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }

    private static int resolveBins(int requestedBins, Path inputFile, int threads) {
        if (requestedBins > 0) {
            return requestedBins;
        }
        long bytes = 0;
        try {
            if (inputFile != null && Files.isRegularFile(inputFile)) {
                bytes = Files.size(inputFile);
            }
        } catch (IOException ignored) {
            // fall back if size cannot be read
        }
        if (bytes <= 0) {
            int threadBins = Integer.highestOneBit(Math.max(MIN_AUTO_BINS, Math.min(threads * 2, MAX_AUTO_BINS)));
            return Math.max(MIN_AUTO_BINS, threadBins);
        }
        long estimated = Math.max(MIN_AUTO_BINS, Math.min(MAX_AUTO_BINS, (bytes + TARGET_BIN_BYTES - 1) / TARGET_BIN_BYTES));
        return Math.max(MIN_AUTO_BINS, Integer.highestOneBit((int) estimated));
    }

    private void validateParameters() {
        if (k < 1 || k % 2 == 0) {
            Logger.error(CLASS_NAME, "k and skip must be positive odd numbers: k=" + k);
        }
        if (skip < 1){
            Logger.error(CLASS_NAME, "k and skip must be positive odd numbers: skip=" + skip);
        }
        // bins should be square of 2, i.e. 1, 2, 4, 8, 16, 32, 64, 128, 256, 512
        if (bins < 0 || (bins & (bins - 1)) != 0) {
            Logger.error(CLASS_NAME, "bins must be a non-negative power of 2: bins (e.g. 1, 2, 4, 8, 16, 32, 64, 128, 256, 512) = " + bins);
        }
        if (minCount < 1) {
            Logger.error(CLASS_NAME, "minCount must be a positive integer: minCount=" + minCount);
        }
        if (indexPrefix < 6 || indexPrefix > 13) {
            Logger.error(CLASS_NAME, "indexPrefix must be between 6 and 13: indexPrefix=" + indexPrefix);
        }
        if (threads < 0) {
            Logger.error(CLASS_NAME, "threads must be a non-negative integer: threads=" + threads);
        }
    }
}