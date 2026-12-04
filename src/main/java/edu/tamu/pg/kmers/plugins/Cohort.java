package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.CohortEntry;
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

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

@Command(
        name = "cohort",
        description = "Compile count-reads coverage across samples into a cohort pan-matrix (.tsv.gz)",
        mixinStandardHelpOptions = true,
        sortOptions = false,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class
)
public class Cohort implements Runnable {

    private static final String CLASS_NAME = Cohort.class.getSimpleName();
    private static final double SCALE = 1_000_000_000.0;
    private static final int FIXED_COLS = 13;

    @Option(names = {"-r", "--rep"},
            description = "Path to pan-cluster representative TSV (<prefix>_rep.tsv)")
    private Path repFile;

    @Option(names = {"-f", "--fasta"},
            description = "Path to pan-cluster representative FASTA (<prefix>.fasta)")
    private Path repFasta;

    @Option(names = {"-d", "--db"}, required = true,
            description = "Input reference KmerDB (.bin) file")
    private Path dbFile;

    @Option(names = {"-i", "--input"}, required = true, split = ",", arity = "1..*",
            description = "Input count-reads TSV file(s) or list file")
    private List<Path> inputs;

    @Option(names = {"-o", "--outprefix"}, required = true,
            description = "Output prefix for <outprefix>.pan_matrix.tsv.gz")
    private String outPrefix;

    @Option(names = {"-t", "--threads"}, defaultValue = "0",
            description = "Threads [0 = all cores]")
    private int threads = 0;

    @Option(names = {"--force"}, defaultValue = "false",
            description = "Overwrite existing output matrix instead of resuming [${DEFAULT-VALUE}]")
    private boolean force = false;

    private int kmerSize;
    private int skipSize;

    @Override
    public void run() {
        int t = threads > 0 ? threads : Runtime.getRuntime().availableProcessors();
        Utils.printCommandLine(new CommandLine(this), CLASS_NAME);
        long t0 = System.nanoTime();

        try {
            Path matrixFile = Path.of(outPrefix + ".pan_matrix.tsv.gz");
            Path parent = matrixFile.toAbsolutePath().getParent();
            if (parent != null) {
                Files.createDirectories(parent);
            }

            boolean createNew = !Files.exists(matrixFile) || force;
            validateParameters(createNew);

            KmerDB db = new KmerDB(dbFile);
            db.preload();
            db.printSummary();
            this.kmerSize = db.k();
            this.skipSize = Math.max(1, db.skip());

            List<Path> covFiles = resolveCoverageFiles(inputs);
            Map<String, CohortEntry> entries = new LinkedHashMap<>();
            List<String> sampleNames = new ArrayList<>();

            if (createNew) {
                Logger.info(CLASS_NAME, "Creating new cohort pan-matrix: " + matrixFile);
                loadRepFile(repFile, entries);
                populateKmerCountsFromDb(repFasta, db, entries, t);
            } else {
                Logger.info(CLASS_NAME, "Resuming from existing pan-matrix: " + matrixFile);
                loadExistingMatrix(matrixFile, entries, sampleNames);
            }

            for (Path covFile : covFiles) {
                String sampleName = sampleNameFromPath(covFile);
                if (sampleNames.contains(sampleName)) {
                    throw new IllegalArgumentException("Duplicate sample name: " + sampleName);
                }
                long coveredSum = ingestCountReadsFile(covFile, entries);
                sampleNames.add(sampleName);
                Logger.info(CLASS_NAME, String.format(
                        "Added sample '%s' from %s (total CoveredKmers: %,d)",
                        sampleName, covFile.getFileName(), coveredSum));
            }

            List<CohortEntry> sorted = new ArrayList<>(entries.values());
            Collections.sort(sorted);

            double[] rateTotals = computeSampleRateTotals(sorted, sampleNames.size());
            for (CohortEntry entry : sorted) {
                entry.recompute(rateTotals, SCALE);
            }

            writeMatrix(matrixFile, sorted, sampleNames);
            long t1 = System.nanoTime();

            Logger.info(CLASS_NAME, String.format(
                    "Wrote %,d loci across %,d samples to %s",
                    sorted.size(), sampleNames.size(), matrixFile));

        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }

    private static double[] computeSampleRateTotals(List<CohortEntry> entries, int numSamples) {
        double[] totals = new double[numSamples];
        for (CohortEntry entry : entries) {
            for (int i = 0; i < numSamples; i++) {
                totals[i] += entry.coverageRateAt(i);
            }
        }
        return totals;
    }

    private static List<Path> resolveCoverageFiles(List<Path> inputs) throws IOException {
        List<Path> resolved = new ArrayList<>();
        for (Path p : inputs) {
            if (!Files.isRegularFile(p)) {
                throw new IllegalArgumentException("Input path does not exist: " + p);
            }
            if (isListFile(p)) {
                try (BufferedReader br = Files.newBufferedReader(p, StandardCharsets.UTF_8)) {
                    String line;
                    while ((line = br.readLine()) != null) {
                        String trimmed = line.trim();
                        if (trimmed.isEmpty() || trimmed.startsWith("#")) continue;
                        Path entry = Path.of(trimmed);
                        if (!Files.isRegularFile(entry)) {
                            throw new IllegalArgumentException("Listed file not found: " + entry);
                        }
                        resolved.add(entry);
                    }
                }
            } else {
                resolved.add(p);
            }
        }
        return resolved;
    }

    private static boolean isListFile(Path p) {
        String name = p.getFileName().toString().toLowerCase(Locale.ROOT);
        return name.endsWith(".list") || name.endsWith(".fofn") || name.endsWith(".txt");
    }

    private static String sampleNameFromPath(Path p) {
        String name = p.getFileName().toString();
        for (String suffix : List.of(".tsv.gz", ".tsv", ".gz")) {
            if (name.toLowerCase(Locale.ROOT).endsWith(suffix)) {
                return name.substring(0, name.length() - suffix.length());
            }
        }
        int dot = name.lastIndexOf('.');
        return dot > 0 ? name.substring(0, dot) : name;
    }

    private static void loadRepFile(Path repFile, Map<String, CohortEntry> entries) throws IOException {
        Logger.info(CLASS_NAME, "Loading pan-cluster representatives from " + repFile);
        try (BufferedReader br = Files.newBufferedReader(repFile, StandardCharsets.UTF_8)) {
            String line;
            boolean header = true;
            while ((line = br.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] cols = line.split("\t", -1);
                if (header) {
                    header = false;
                    if (cols.length >= 2 && cols[0].equalsIgnoreCase("clusterId")) {
                        continue;
                    }
                }
                if (cols.length < 9) continue;
                entries.putIfAbsent(cols[1].trim(), new CohortEntry(
                        cols[1].trim(),
                        cols[2].trim(),
                        cols[3].trim(),
                        cols[4].trim(),
                        cols[5].trim(),
                        parseIntOrDefault(cols[7], -1),
                        parseIntOrDefault(cols[8], -1),
                        parseIntOrDefault(cols[6], 0)));
            }
        }
        Logger.info(CLASS_NAME, String.format("Loaded %,d representative loci", entries.size()));
    }

    private void populateKmerCountsFromDb(Path fastaPath, KmerDB db,
                                          Map<String, CohortEntry> entries, int t) throws Exception {
        Logger.info(CLASS_NAME, String.format(
                "Counting reference k-mers (k=%d, skip=%d) using KmerDB on %s",
                kmerSize, skipSize, fastaPath));

        ExecutorService pool = Executors.newFixedThreadPool(t);
        try {
            List<Future<?>> futures = new ArrayList<>();
            try (SequenceReader reader = SequenceReader.open(fastaPath)) {
                for (Fasta rec : reader) {
                    Fasta copy = rec.copy();
                    futures.add(pool.submit(() -> {
                        CohortEntry entry = entries.get(copy.getNameString());
                        if (entry == null) return;
                        int words = (kmerSize - 1) / 32 + 1;
                        int windows = Math.max(0, copy.length() - kmerSize + 1);
                        int maxSampled = windows > 0 ? (windows + skipSize - 1) / skipSize : 0;
                        long[] all = new long[Math.multiplyExact(maxSampled, words)];
                        int[] count = {0};

                        copy.forEachKmerWithSkip(kmerSize, true, skipSize, (pos, kmer) -> {
                            System.arraycopy(kmer, 0, all, count[0], words);
                            count[0] += words;
                        });

                        int sampled = count[0] / words;
                        KmerSort.sort(all, kmerSize, words, sampled);

                        long[] prev = new long[words];
                        long[] curr = new long[words];
                        boolean hasPrev = false;
                        int unique = 0;

                        for (int i = 0; i < sampled; i++) {
                            System.arraycopy(all, i * words, curr, 0, words);
                            if (hasPrev && Arrays.equals(prev, curr)) {
                                continue;
                            }
                            System.arraycopy(curr, 0, prev, 0, words);
                            hasPrev = true;

                            if (db.indexOfCanonical(curr) >= 0) {
                                unique++;
                            }
                        }
                        synchronized (entry) {
                            entry.setTotKmers(sampled);
                            entry.setUniqueKmers(unique);
                        }
                    }));
                }
            }
            for (Future<?> f : futures) {
                f.get();
            }
        } finally {
            pool.shutdownNow();
        }
    }

    private long ingestCountReadsFile(Path covFile, Map<String, CohortEntry> entries)
            throws IOException {
        Map<String, CohortEntry.SampleObservation> seen = new LinkedHashMap<>();
        long totalCovered = 0L;

        try (BufferedReader br = Files.newBufferedReader(covFile, StandardCharsets.UTF_8)) {
            String line;
            boolean header = true;
            while ((line = br.readLine()) != null) {
                if (line.isBlank()) continue;
                if (line.startsWith("##")) {
                    validateMetaLine(line.substring(2), covFile);
                    continue;
                }
                if (line.startsWith("#")) continue;
                String[] cols = line.split("\t", -1);
                if (header) {
                    header = false;
                    if (cols.length >= 6 && cols[0].equalsIgnoreCase("Name")
                            && cols[5].equalsIgnoreCase("CoveredKmers")) {
                        continue;
                    }
                }
                if (cols.length < 6) continue;
                String seqName = cols[0].trim();
                int covered = parseIntOrDefault(cols[5], 0);
                long numReads = cols.length >= 7 ? parseLongOrDefault(cols[6], 0L) : 0L;
                seen.put(seqName, new CohortEntry.SampleObservation(covered, numReads));
            }
        }

        for (Map.Entry<String, CohortEntry> e : entries.entrySet()) {
            CohortEntry.SampleObservation obs = seen.getOrDefault(
                    e.getKey(), new CohortEntry.SampleObservation(0, 0L));
            e.getValue().addSample(obs.coveredKmers(), obs.numReads());
            totalCovered += obs.coveredKmers();
        }
        return totalCovered;
    }

    private void validateMetaLine(String raw, Path covFile) {
        String kv = raw.startsWith("parameter=<") && raw.endsWith(">")
                ? raw.substring("parameter=<".length(), raw.length() - 1) : raw;
        if (kv.startsWith("kmerSize=")) {
            int fileK = parseIntOrDefault(kv.substring("kmerSize=".length()), kmerSize);
            if (fileK != kmerSize) {
                Logger.info(CLASS_NAME, String.format(
                        "Warning: %s has kmerSize=%d (KmerDB kmerSize=%d)",
                        covFile.getFileName(), fileK, kmerSize));
            }
        } else if (kv.startsWith("skipSize=")) {
            int fileSkip = parseIntOrDefault(kv.substring("skipSize=".length()), skipSize);
            if (fileSkip != skipSize) {
                Logger.info(CLASS_NAME, String.format(
                        "Warning: %s has skipSize=%d (KmerDB skipSize=%d)",
                        covFile.getFileName(), fileSkip, skipSize));
            }
        }
    }

    private void loadExistingMatrix(Path matrixFile,
                                    Map<String, CohortEntry> entries,
                                    List<String> sampleNames) throws IOException {
        try (BufferedReader br = new BufferedReader(
                new InputStreamReader(
                        new GZIPInputStream(Files.newInputStream(matrixFile)),
                        StandardCharsets.UTF_8))) {
            String line;
            while ((line = br.readLine()) != null) {
                if (line.isBlank()) continue;
                if (line.startsWith("##")) {
                    parseExistingMeta(line.substring(2));
                    continue;
                }
                if (line.startsWith("# locusId\t") || line.startsWith("locusId\t")) {
                    String[] cols = line.replaceFirst("^#\\s*", "").split("\t", -1);
                    for (int i = FIXED_COLS; i < cols.length; i++) {
                        sampleNames.add(cols[i].trim());
                    }
                    continue;
                }
                String[] cols = line.split("\t", -1);
                if (cols.length < FIXED_COLS) continue;

                CohortEntry entry = new CohortEntry(
                        cols[0], cols[1], cols[2], cols[3], cols[4],
                        parseIntOrDefault(cols[5], -1),
                        parseIntOrDefault(cols[6], -1),
                        parseIntOrDefault(cols[7], 0));
                entry.setTotKmers(parseIntOrDefault(cols[8], 0));
                entry.setUniqueKmers(parseIntOrDefault(cols[9], 0));

                for (int s = 0; s < sampleNames.size() && (FIXED_COLS + s) < cols.length; s++) {
                    String[] parts = cols[FIXED_COLS + s].split(":", -1);
                    int gtVal = parts.length >= 1 ? parseIntOrDefault(parts[0], 0) : 0;
                    double gtScaledVal = parts.length >= 2 ? parseDoubleOrDefault(parts[1], 0.0) : 0.0;
                    double normVal = parts.length >= 3 ? parseDoubleOrDefault(parts[2], 0.0) : 0.0;
                    int cov = parts.length >= 4 ? parseIntOrDefault(parts[3], 0) : 0;
                    long reads = parts.length >= 5 ? parseLongOrDefault(parts[4], 0L) : 0L;

                    entry.setExistingSample(gtVal, gtScaledVal, normVal, cov, reads);
                }
                entries.put(entry.getLocusId(), entry);
            }
        }
    }

    private void parseExistingMeta(String raw) {
        if (raw.startsWith("parameter=<") && raw.endsWith(">")) {
            String body = raw.substring("parameter=<".length(), raw.length() - 1);
            String key = "", value = "";
            for (String kv : body.split(",")) {
                String[] t = kv.split("=", 2);
                if (t.length < 2) continue;
                if (t[0].equals("ID")) key = t[1];
                else if (t[0].equals("Value")) value = t[1];
            }
            if ("kmerSize".equals(key)) kmerSize = parseIntOrDefault(value, kmerSize);
            else if ("skipSize".equals(key)) skipSize = parseIntOrDefault(value, skipSize);
        }
    }

    private void writeMatrix(Path matrixFile, List<CohortEntry> sorted, List<String> sampleNames)
            throws IOException {
        try (BufferedWriter bw = new BufferedWriter(
                new OutputStreamWriter(
                        new GZIPOutputStream(Files.newOutputStream(matrixFile)),
                        StandardCharsets.UTF_8))) {

            bw.write("##fileformat=kmers-cohort v0.1\n");
            bw.write("##fileDate=" + LocalDateTime.now()
                    .format(DateTimeFormatter.ofPattern("yyyyMMdd_HHmmss")) + "\n");
            bw.write("##parameter=<ID=kmerSize,Value=" + kmerSize + ">\n");
            bw.write("##parameter=<ID=skipSize,Value=" + skipSize + ">\n");
            bw.write("##parameter=<ID=numLoci,Value=" + sorted.size() + ">\n");
            bw.write("##parameter=<ID=numSamples,Value=" + sampleNames.size() + ">\n");
            bw.write("##FORMAT=<ID=GT:GTScaled:NORM:COV:READS,Number=5,"
                    + "Description=\"Genotype:GenotypeScaled:NormalizedRate:CoveredKmers:NumReads\">\n");

            bw.write("# locusId\tgenome\tchrom\torgGenome\torgChrom\tstart\tend\tlength\t"
                    + "totKmers\tuniqueKmers\tnormMean\tnormSd\tnormCv");
            for (String s : sampleNames) {
                bw.write("\t" + s);
            }
            bw.newLine();

            for (CohortEntry e : sorted) {
                bw.write(e.toMatrixLine());
                bw.newLine();
            }
        }
    }

    private static int parseIntOrDefault(String s, int fallback) {
        try {
            return Integer.parseInt(s.trim());
        } catch (Exception e) {
            return fallback;
        }
    }

    private static long parseLongOrDefault(String s, long fallback) {
        try {
            return Long.parseLong(s.trim());
        } catch (Exception e) {
            return fallback;
        }
    }

    private static double parseDoubleOrDefault(String s, double fallback) {
        try {
            return Double.parseDouble(s.trim());
        } catch (Exception e) {
            return fallback;
        }
    }

    private void validateParameters(boolean createNew) {
        if (dbFile == null || !Files.isRegularFile(dbFile)) {
            throw new IllegalArgumentException("KmerDB file does not exist: " + dbFile);
        }
        if (inputs == null || inputs.isEmpty()) {
            throw new IllegalArgumentException("At least one input coverage file is required");
        }
        if (outPrefix == null || outPrefix.isBlank()) {
            throw new IllegalArgumentException("Output prefix must not be blank");
        }
        if (createNew) {
            if (repFile == null || !Files.isRegularFile(repFile)) {
                throw new IllegalArgumentException("Representative TSV does not exist: " + repFile);
            }
            if (repFasta == null || !Files.isRegularFile(repFasta)) {
                throw new IllegalArgumentException("Representative FASTA does not exist: " + repFasta);
            }
        }
        if (threads < 0) {
            throw new IllegalArgumentException("threads must not be negative: " + threads);
        }
    }
}