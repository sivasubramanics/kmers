package edu.tamu.pg.kmers.plugins;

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
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPInputStream;

@Command(
        name = "export-matrix",
        description = "Export filtered genotype, scaled GT, or normalized rate matrices from cohort pan-matrix",
        mixinStandardHelpOptions = true,
        sortOptions = false,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class
)
public class ExportMatrix implements Runnable {

    private static final String CLASS_NAME = ExportMatrix.class.getSimpleName();
    private static final int FIXED_COLS = 13;
    private static final int CV_COL_INDEX = 12;

    @Option(names = {"-p", "--panmatrix"}, required = true,
            description = "Input cohort pan-matrix (.pan_matrix.tsv.gz)")
    private Path panMatrixFile;

    @Option(names = {"-o", "--outprefix"}, required = true,
            description = "Output prefix for exported matrix and map files")
    private String outPrefix;

    @Option(names = {"-i", "--include"},
            description = "Optional file with sample/genotype IDs to include (one per line)")
    private Path includeGenotypeIdsFile;

    @Option(names = {"-e", "--exclude"},
            description = "Optional file with sample/genotype IDs to exclude (one per line)")
    private Path excludeGenotypeIdsFile;

    @Option(names = {"-a", "--attribute"}, defaultValue = "GT",
            description = "Sample field to export [GT, GTScaled, NORM] [${DEFAULT-VALUE}]")
    private String attribute = "GT";

    @Option(names = {"--cv"}, defaultValue = "0.0",
            description = "Minimum normCv required to retain a marker [${DEFAULT-VALUE}]")
    private double cvCutoff = 0.0;

    @Option(names = {"--min-maf"}, defaultValue = "0.0",
            description = "Minimum minor allele frequency for GT export [${DEFAULT-VALUE}]")
    private double minMAF = 0.0;

    @Option(names = {"--max-missing-marker"}, defaultValue = "1.0",
            description = "Maximum missing proportion (-1) for GT export [${DEFAULT-VALUE}]")
    private double maxMissingMarker = 1.0;

    @Option(names = {"--max-heterozygosity"}, defaultValue = "1.0",
            description = "Maximum heterozygosity (GT=1) proportion for GT export [${DEFAULT-VALUE}]")
    private double maxHeterozygosity = 1.0;

    @Option(names = {"--gapit"}, defaultValue = "false",
            description = "Convert exported matrix to GAPIT .RData via Rscript [${DEFAULT-VALUE}]")
    private boolean gapit = false;

    @Override
    public void run() {
        Utils.printCommandLine(new CommandLine(this), CLASS_NAME);
        long t0 = System.nanoTime();

        try {
            validateInputs();

            String attrUpper = attribute.trim().toUpperCase(Locale.ROOT);
            int attrIndex = switch (attrUpper) {
                case "GT" -> 0;
                case "GTSCALED" -> 1;
                case "NORM" -> 2;
                default -> throw new IllegalArgumentException(
                        "Unsupported attribute: " + attribute + " (expected GT, GTScaled, or NORM)");
            };
            boolean isGT = (attrIndex == 0);

            Path outFile = Path.of(outPrefix + "." + attrUpper.toLowerCase(Locale.ROOT) + ".tsv");
            Path outMapFile = Path.of(outPrefix + ".map.tsv");
            Path gapitOutFile = Path.of(outPrefix + "." + attrUpper.toLowerCase(Locale.ROOT) + ".GAPIT.RData");

            Path parent = outFile.toAbsolutePath().getParent();
            if (parent != null) {
                Files.createDirectories(parent);
            }

            Set<String> includeSet = loadIdSet(includeGenotypeIdsFile);
            Set<String> excludeSet = loadIdSet(excludeGenotypeIdsFile);
            if (includeSet != null && excludeSet != null) {
                Set<String> overlap = new HashSet<>(excludeSet);
                overlap.retainAll(includeSet);
                for (String id : overlap) {
                    Logger.info(CLASS_NAME, "Sample '" + id + "' in both include and exclude; keeping included.");
                }
                excludeSet.removeAll(overlap);
            }

            int[] targetSampleCols = null;
            List<String> retainedSamples = new ArrayList<>();
            int totalSamplesInHeader = 0;

            long totalMarkers = 0;
            long failedCV = 0;
            long failedMissing = 0;
            long failedMAF = 0;
            long failedHet = 0;
            long passedMarkers = 0;

            long globalMissing = 0, globalHom0 = 0, globalHet1 = 0, globalHom2 = 0;
            Map<String, Integer> chrOffsets = new LinkedHashMap<>();

            try (BufferedReader reader = openMatrixReader(panMatrixFile);
                 BufferedWriter writer = Files.newBufferedWriter(outFile, StandardCharsets.UTF_8);
                 BufferedWriter mapWriter = Files.newBufferedWriter(outMapFile, StandardCharsets.UTF_8)) {

                mapWriter.write("ID\tGENOME\tCHROM\tORG_GENOME\tORG_CHROM\tSTART\tEND\tLENGTH\tTOT_KMERS\tUNIQUE_KMERS\n");

                String line;
                while ((line = reader.readLine()) != null) {
                    if (line.isBlank() || line.startsWith("##")) continue;

                    if (line.startsWith("# locusId\t") || line.startsWith("locusId\t")) {
                        String[] header = line.replaceFirst("^#\\s*", "").split("\t", -1);
                        totalSamplesInHeader = Math.max(0, header.length - FIXED_COLS);

                        List<Integer> colsIdx = new ArrayList<>();
                        for (int i = FIXED_COLS; i < header.length; i++) {
                            String sName = header[i].trim();
                            if (includeSet != null && !includeSet.contains(sName)) continue;
                            if (excludeSet != null && excludeSet.contains(sName)) continue;
                            colsIdx.add(i);
                            retainedSamples.add(sName);
                        }
                        targetSampleCols = colsIdx.stream().mapToInt(Integer::intValue).toArray();

                        writer.write("ID\tCHR\tSTART\tEND");
                        for (String s : retainedSamples) {
                            writer.write("\t" + s);
                        }
                        writer.newLine();
                        continue;
                    }

                    if (targetSampleCols == null) continue;
                    String[] tokens = line.split("\t", -1);
                    if (tokens.length < FIXED_COLS) continue;

                    totalMarkers++;
                    double cv = parseDoubleSafe(tokens[CV_COL_INDEX], 0.0);
                    boolean cvFail = cv < cvCutoff;
                    if (cvFail) failedCV++;

                    List<String> extracted = new ArrayList<>(targetSampleCols.length);
                    if (isGT) {
                        MarkerStats stats = new MarkerStats(tokens, targetSampleCols);
                        boolean missFail = stats.missingProp > maxMissingMarker;
                        boolean mafFail = stats.maf < minMAF;
                        boolean hetFail = stats.hetProp > maxHeterozygosity;

                        if (missFail) failedMissing++;
                        if (mafFail) failedMAF++;
                        if (hetFail) failedHet++;

                        if (cvFail || missFail || mafFail || hetFail) {
                            continue;
                        }

                        globalMissing += stats.counts[0];
                        globalHom0 += stats.counts[1];
                        globalHet1 += stats.counts[2];
                        globalHom2 += stats.counts[3];

                        for (int g : stats.gtValues) {
                            extracted.add(Integer.toString(g));
                        }
                    } else {
                        if (cvFail) continue;
                        for (int colIdx : targetSampleCols) {
                            String[] parts = tokens[colIdx].split(":", -1);
                            if (attrIndex >= parts.length) {
                                throw new IllegalArgumentException(
                                        "Missing field index " + attrIndex + " in cell: " + tokens[colIdx]);
                            }
                            extracted.add(parts[attrIndex]);
                        }
                    }

                    passedMarkers++;
                    String locusId = tokens[0];
                    String chr = formatChromNumber(tokens[2], tokens[4]);
                    long startPos = Math.max(0L, parseLongSafe(tokens[5], 0L));
                    long endPos = Math.max(startPos, parseLongSafe(tokens[6], startPos));
                    long span = endPos - startPos;

                    String coordKey = chr + ":" + startPos;
                    int offset = chrOffsets.getOrDefault(coordKey, 0);
                    if (offset > 0) {
                        startPos += offset;
                        endPos = startPos + span;
                    }
                    chrOffsets.put(coordKey, offset + 1);

                    writer.write(locusId + "\t" + chr + "\t" + startPos + "\t" + endPos);
                    for (String val : extracted) {
                        writer.write("\t" + val);
                    }
                    writer.newLine();

                    mapWriter.write(String.join("\t",
                            locusId, tokens[1], tokens[2], tokens[3], tokens[4],
                            tokens[5], tokens[6], tokens[7], tokens[8], tokens[9]) + "\n");
                }
            }

            long removedMarkers = totalMarkers - passedMarkers;
            double retainPct = totalMarkers > 0 ? (passedMarkers * 100.0 / totalMarkers) : 0.0;

            Logger.info(CLASS_NAME, "-------------------- Export Summary --------------------");
            Logger.info(CLASS_NAME, String.format("Samples: %,d / %,d retained",
                    retainedSamples.size(), totalSamplesInHeader));
            Logger.info(CLASS_NAME, String.format("Markers: %,d / %,d passed (%.2f%%), %,d removed",
                    passedMarkers, totalMarkers, retainPct, removedMarkers));
            Logger.info(CLASS_NAME, String.format(
                    "Filters -> low CV (<%.2f): %,d | missing (>%.2f): %,d | MAF (<%.2f): %,d | het (>%.2f): %,d",
                    cvCutoff, failedCV, maxMissingMarker, failedMissing, minMAF, failedMAF, maxHeterozygosity, failedHet));

            if (isGT) {
                long totalCalls = globalHom0 + globalHet1 + globalHom2 + globalMissing;
                Logger.info(CLASS_NAME, String.format(
                        "GT calls -> 0: %,d | 1: %,d | 2: %,d | missing(-1): %,d (total: %,d)",
                        globalHom0, globalHet1, globalHom2, globalMissing, totalCalls));
            }

            if (gapit) {
                convertToGapit(outFile, gapitOutFile);
            }

            long t1 = System.nanoTime();
            new KmerDBLog(CLASS_NAME)
                    .title("Elapsed time")
                    .time("Export matrix", t1 - t0)
                    .end();

        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }

    private static BufferedReader openMatrixReader(Path path) throws IOException {
        if (path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".gz")) {
            return new BufferedReader(new InputStreamReader(
                    new GZIPInputStream(Files.newInputStream(path)), StandardCharsets.UTF_8));
        }
        return Files.newBufferedReader(path, StandardCharsets.UTF_8);
    }

    private static Set<String> loadIdSet(Path file) throws IOException {
        if (file == null) return null;
        Set<String> ids = new HashSet<>();
        try (BufferedReader br = Files.newBufferedReader(file, StandardCharsets.UTF_8)) {
            String line;
            while ((line = br.readLine()) != null) {
                String t = line.trim();
                if (!t.isEmpty() && !t.startsWith("#")) {
                    ids.add(t);
                }
            }
        }
        return ids;
    }

    private static String formatChromNumber(String chromCode, String orgChrom) {
        if (orgChrom != null) {
            String digits = orgChrom.replaceAll("[^0-9]", "");
            if (!digits.isEmpty()) {
                return Integer.toString(Integer.parseInt(digits));
            }
        }
        if (chromCode != null && !chromCode.isEmpty()) {
            long val = 0;
            for (int i = 0; i < chromCode.length(); i++) {
                char c = Character.toLowerCase(chromCode.charAt(i));
                if (c < 'a' || c > 'z') return chromCode;
                val = val * 26 + (c - 'a');
            }
            return Long.toString(val + 1);
        }
        return "0";
    }

    private static final class MarkerStats {
        final int[] gtValues;
        final int[] counts = new int[4]; // [-1, 0, 1, 2]
        final double maf;
        final double missingProp;
        final double hetProp;

        MarkerStats(String[] tokens, int[] sampleCols) {
            this.gtValues = new int[sampleCols.length];
            for (int i = 0; i < sampleCols.length; i++) {
                String cell = tokens[sampleCols[i]];
                int colon = cell.indexOf(':');
                String gtStr = colon >= 0 ? cell.substring(0, colon) : cell;
                int g = Integer.parseInt(gtStr.trim());
                this.gtValues[i] = g;
                switch (g) {
                    case -1 -> counts[0]++;
                    case 0 -> counts[1]++;
                    case 1 -> counts[2]++;
                    case 2 -> counts[3]++;
                    default -> throw new IllegalArgumentException("Unexpected GT value: " + g);
                }
            }
            int n = gtValues.length;
            int nonMissing = n - counts[0];
            this.missingProp = n > 0 ? (double) counts[0] / n : 0.0;
            if (nonMissing > 0) {
                double f0 = (double) counts[1] / nonMissing;
                double f2 = (double) counts[3] / nonMissing;
                this.maf = Math.min(f0, f2);
                this.hetProp = (double) counts[2] / nonMissing;
            } else {
                this.maf = 0.0;
                this.hetProp = 0.0;
            }
        }
    }

    private void convertToGapit(Path matrixPath, Path gapitOut) {
        Logger.info(CLASS_NAME, "Converting " + matrixPath + " to GAPIT RData via Rscript...");
        Path tempScript = null;
        try {
            tempScript = Files.createTempFile("export_gapit_", ".R");
            String rCode = String.format(Locale.ROOT,
                    "gt <- read.table('%s', header = TRUE, sep = '\\t', check.names = FALSE)\n"
                            + "GM <- data.frame(Name = gt$ID, Chromosome = gt$CHR, Position = gt$START, stringsAsFactors = FALSE)\n"
                            + "mat <- as.matrix(gt[, 5:ncol(gt)])\n"
                            + "rownames(mat) <- gt$ID\n"
                            + "tmat <- t(mat)\n"
                            + "GD <- data.frame(Taxa = rownames(tmat), tmat, row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)\n"
                            + "save(GD, GM, file = '%s')\n",
                    escapeR(matrixPath), escapeR(gapitOut));
            Files.writeString(tempScript, rCode, StandardCharsets.UTF_8);

            ProcessBuilder pb = new ProcessBuilder("Rscript", tempScript.toAbsolutePath().toString());
            pb.redirectErrorStream(true);
            Process proc = pb.start();
            try (BufferedReader br = new BufferedReader(
                    new InputStreamReader(proc.getInputStream(), StandardCharsets.UTF_8))) {
                String rLine;
                while ((rLine = br.readLine()) != null) {
                    Logger.info(CLASS_NAME, "[Rscript] " + rLine);
                }
            }
            int exit = proc.waitFor();
            if (exit == 0) {
                Logger.info(CLASS_NAME, "Wrote GAPIT file: " + gapitOut);
            } else {
                Logger.error(CLASS_NAME, "Rscript failed with exit code " + exit);
            }
        } catch (Exception e) {
            Logger.error(CLASS_NAME, "GAPIT export error: " + e.getMessage());
            if (e instanceof InterruptedException) {
                Thread.currentThread().interrupt();
            }
        } finally {
            if (tempScript != null) {
                try {
                    Files.deleteIfExists(tempScript);
                } catch (IOException ignored) {
                }
            }
        }
    }

    private static String escapeR(Path p) {
        return p.toAbsolutePath().toString().replace("\\", "/").replace("'", "\\'");
    }

    private static long parseLongSafe(String s, long fallback) {
        try {
            return Long.parseLong(s.trim());
        } catch (Exception e) {
            return fallback;
        }
    }

    private static double parseDoubleSafe(String s, double fallback) {
        try {
            return Double.parseDouble(s.trim());
        } catch (Exception e) {
            return fallback;
        }
    }

    private void validateInputs() {
        if (panMatrixFile == null || !Files.isRegularFile(panMatrixFile)) {
            throw new IllegalArgumentException("Pan-matrix file does not exist: " + panMatrixFile);
        }
        if (outPrefix == null || outPrefix.isBlank()) {
            throw new IllegalArgumentException("Output prefix must not be blank");
        }
    }
}