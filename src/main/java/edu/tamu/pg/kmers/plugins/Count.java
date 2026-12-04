package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.FastaReader;
import edu.tamu.pg.kmers.data.Kmer;
import edu.tamu.pg.kmers.tasks.KmerSorter;
import edu.tamu.pg.kmers.tasks.SuperKmerCounter;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;

@Command(name = "count", description = "Count k-mers in a given sequence")
public class Count implements Runnable {

    @Option(names = {"-i", "--input"}, description = "Input FASTA file", required = true)
    private Path inFile;

    @Option(names = {"-o", "--output"}, description = "Output file [${DEFAULT-VALUE}]",
            defaultValue = "output.bin")
    private Path outFile = Path.of("output.bin");

    @Option(names = {"-k", "--kmer"}, defaultValue = "31", description = "[${DEFAULT-VALUE}]")
    private int k = 31;

    @Option(names = {"-s", "--skip"}, defaultValue = "1", description = "[${DEFAULT-VALUE}]")
    private int skip = 1;

    @Option(names = {"-b", "--bins"}, defaultValue = "512", description = "[${DEFAULT-VALUE}]")
    private int bins = 512;

    @Option(names = {"-c", "--min-count"}, defaultValue = "2", description = "[${DEFAULT-VALUE}]")
    private int minCount = 2;

    @Option(names = {"-p", "--index-prefix"}, defaultValue = "10",
            description = "Index prefix length in bases, 6-13 [${DEFAULT-VALUE}]")
    private int indexPrefix = 10;

    @Option(names = {"-t", "--threads"}, defaultValue = "0", description = "0 = all cores")
    private int threads = 0;

    @Option(names = "--text", description = "Write text instead of a binary KmerDB")
    private boolean text;

    public Count() {
    }

    public Count(Path inFile) {
        this.inFile = inFile;
    }

    @Override
    public void run() {
        if (k < 1 || skip < 1) {
            throw new IllegalArgumentException("k and skip must be positive: k=" + k + ", skip=" + skip);
        }
        Path output = Path.of("/Users/selva001/git/kmers/test_data/output.txt");

//        try (FastaReader reader = new FastaReader(inFile);
//             KmerSorter sorter = new KmerSorter(k, output.getParent(),
//                     (long) memoryGb << 30, bins, threads)) {
//
//            for (Fasta record : reader) {
////                record.forEachKmerWithSkip(k, true, skip, (pos, kmer) -> sorter.add(kmer));
//                record.forEachKmer(k, true, 0, record.length(), skip, (pos, kmer) -> sorter.add(kmer));
//            }
//            sorter.writeSorted(output);   // replaces the OutputStream block
//        } catch (Exception e) {
//            throw new RuntimeException(e);
//        }

        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();
        try (FastaReader reader = new FastaReader(inFile)) {
            new SuperKmerCounter(k, skip, bins, minCount, text, indexPrefix)
                    .run(reader, outFile, t);
        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }
}