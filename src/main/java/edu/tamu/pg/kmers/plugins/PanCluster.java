package edu.tamu.pg.kmers.plugins;

import edu.tamu.pg.kmers.data.Fasta;
import edu.tamu.pg.kmers.data.SequenceReader;
import edu.tamu.pg.kmers.utils.KmerDBLog;
import edu.tamu.pg.kmers.utils.Logger;
import edu.tamu.pg.kmers.utils.Utils;
import org.jgrapht.Graph;
import org.jgrapht.alg.connectivity.ConnectivityInspector;
import org.jgrapht.graph.DefaultEdge;
import org.jgrapht.graph.SimpleGraph;
import picocli.CommandLine;
import picocli.CommandLine.Command;
import picocli.CommandLine.Option;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.stream.Collectors;

@Command(
        name = "pan-cluster",
        description = "Parse clustering TSV output to generate cluster FASTA, summary TSVs, and BED",
        mixinStandardHelpOptions = true,
        sortOptions = false,
        versionProvider = edu.tamu.pg.kmers.utils.Configs.VersionProvider.class
)
public class PanCluster implements Runnable {

    private static final String CLASS_NAME = PanCluster.class.getSimpleName();
    private static final int FASTA_LINE_WIDTH = 80;

    @Option(names = {"-s", "--single-copy-fasta"}, required = true,
            description = "Input FASTA/list file of single-copy regions / anchors")
    private Path scrFile;

    @Option(names = {"-c", "--clusters"}, required = true,
            description = "Input clustering TSV file (two tab-separated IDs per line)")
    private Path clustersFile;

    @Option(names = {"-g", "--genome-map"}, required = true,
            description = "Input genome map TSV file (id, genome, chrom [, orgGenome, orgChrom])")
    private Path genomeMapFile;

    @Option(names = {"-o", "--outprefix"}, required = true,
            description = "Output prefix for generated FASTA, TSV, and BED files")
    private Path outPrefix;

    @Option(names = {"--force"}, defaultValue = "false",
            description = "Overwrite existing output files [${DEFAULT-VALUE}]")
    private boolean force = false;

    @Override
    public void run() {
        validateParameters();
        Utils.printCommandLine(new CommandLine(this), CLASS_NAME);
        long t0 = System.nanoTime();

        try {
            Path resolvedPrefix = Files.isDirectory(outPrefix)
                    ? outPrefix.resolve("pan_clusters")
                    : outPrefix;
            Path parent = resolvedPrefix.toAbsolutePath().getParent();
            if (parent != null) {
                Files.createDirectories(parent);
            }

            Path panClustersFasta = Path.of(resolvedPrefix + ".fasta");
            Path repOut = Path.of(resolvedPrefix + "_rep.tsv");
            Path membOut = Path.of(resolvedPrefix + "_members.tsv");
            Path bedOut = Path.of(resolvedPrefix + ".bed");

            if (!force && Files.exists(panClustersFasta) && Files.exists(repOut)
                    && Files.exists(membOut) && Files.exists(bedOut)) {
                Logger.info(CLASS_NAME,
                        "Skipping pan-cluster: output files already exist. Use --force to overwrite.");
                return;
            }

            Logger.info(CLASS_NAME, "Step 1/5: Loading genome map from " + genomeMapFile);
            Map<String, GenomeInfo> genomeMap = loadGenomeMap(genomeMapFile);
            Logger.info(CLASS_NAME, String.format("Loaded %,d genome map entries", genomeMap.size()));

            Logger.info(CLASS_NAME, "Step 2/5: Building cluster graph from " + clustersFile);
            Graph<String, DefaultEdge> graph = new SimpleGraph<>(DefaultEdge.class);
            long edgeLines = 0;
            try (BufferedReader br = Files.newBufferedReader(clustersFile, StandardCharsets.UTF_8)) {
                String line;
                while ((line = br.readLine()) != null) {
                    if (line.isBlank() || line.startsWith("#")) continue;
                    String[] fields = line.split("\t");
                    if (fields.length < 2) continue;
                    String a = fields[0].trim();
                    String b = fields[1].trim();
                    graph.addVertex(a);
                    graph.addVertex(b);
                    if (!a.equals(b)) {
                        graph.addEdge(a, b);
                    }
                    edgeLines++;
                }
            }
            Logger.info(CLASS_NAME, String.format(
                    "Parsed %,d cluster rows -> %,d vertices, %,d edges",
                    edgeLines, graph.vertexSet().size(), graph.edgeSet().size()));

            Logger.info(CLASS_NAME, "Step 3/5: Reading single-copy sequences from " + scrFile);
            Map<String, SeqMeta> seqMetaMap = new LinkedHashMap<>();
            Map<String, String> seqByName = new LinkedHashMap<>();
            Map<String, String> descByName = new HashMap<>();

            try (SequenceReader reader = SequenceReader.open(scrFile)) {
                for (Fasta rec : reader) {
                    String name = rec.getNameString();
                    if (!graph.containsVertex(name)) {
                        graph.addVertex(name);
                    }
                    int len = rec.length();
                    String desc = rec.getDescriptionString();
                    int[] coords = parseCoords(desc);

                    SeqMeta meta = new SeqMeta(name, genomeMap);
                    meta.setLength(len);
                    meta.setStart(coords[0]);
                    meta.setEnd(coords[1]);

                    seqMetaMap.put(name, meta);
                    seqByName.put(name, rec.getSequenceString());
                    descByName.put(name, desc);
                }
            }
            Logger.info(CLASS_NAME, String.format("Loaded %,d sequences", seqMetaMap.size()));

            Logger.info(CLASS_NAME, "Step 4/5: Identifying connected components and representatives");
            ConnectivityInspector<String, DefaultEdge> inspector = new ConnectivityInspector<>(graph);
            List<Set<String>> components = inspector.connectedSets();

            Set<String> repIdSet = new HashSet<>();
            List<Cluster> clusters = new ArrayList<>();
            int clusterIdx = 0;

            for (Set<String> comp : components) {
                List<SeqMeta> members = comp.stream()
                        .map(seqMetaMap::get)
                        .filter(Objects::nonNull)
                        .sorted(Comparator.comparingInt(SeqMeta::getLength).reversed()
                                .thenComparing(SeqMeta::getId))
                        .collect(Collectors.toList());

                if (members.isEmpty()) continue;

                repIdSet.add(members.get(0).getId());
                clusters.add(new Cluster("clstr" + clusterIdx++, members));
            }
            Logger.info(CLASS_NAME, String.format(
                    "Identified %,d connected components with valid sequences (%,d representatives)",
                    clusters.size(), repIdSet.size()));

            Logger.info(CLASS_NAME, "Step 5/5: Writing FASTA, TSV summaries, and BED outputs");
            try (BufferedWriter fw = Files.newBufferedWriter(panClustersFasta, StandardCharsets.UTF_8)) {
                for (Map.Entry<String, String> entry : seqByName.entrySet()) {
                    String id = entry.getKey();
                    if (!repIdSet.contains(id)) continue;
                    String desc = descByName.getOrDefault(id, "");
                    fw.write(desc.isEmpty() ? (">" + id + "\n") : (">" + id + " " + desc + "\n"));
                    appendWrapped(fw, entry.getValue(), FASTA_LINE_WIDTH);
                }
            }

            try (BufferedWriter repBw = Files.newBufferedWriter(repOut, StandardCharsets.UTF_8);
                 BufferedWriter membBw = Files.newBufferedWriter(membOut, StandardCharsets.UTF_8);
                 BufferedWriter bedBw = Files.newBufferedWriter(bedOut, StandardCharsets.UTF_8)) {

                repBw.write(String.join("\t",
                        "clusterId", "repId", "genome", "chrom", "orgGenome", "orgChrom",
                        "length", "start", "end", "size", "ngenotypes", "minLength",
                        "maxLength", "meanLength", "sdLength", "cvLength", "mainChrom",
                        "mainChromFraction", "nChroms"));
                repBw.newLine();

                membBw.write(String.join("\t",
                        "clusterId", "seqId", "genome", "chrom", "orgGenome", "orgChrom",
                        "length", "start", "end"));
                membBw.newLine();

                for (Cluster c : clusters) {
                    repBw.write(c.repSummaryTSV());
                    repBw.newLine();

                    for (String line : c.membersSummaryTSV()) {
                        membBw.write(line);
                        membBw.newLine();
                    }

                    bedBw.write(c.repBEDLine());
                    bedBw.newLine();
                }
            }

            long t1 = System.nanoTime();
            Logger.info(CLASS_NAME, String.format(
                    "Built %,d clusters; wrote %s, %s, %s, and %s",
                    clusters.size(), panClustersFasta, repOut, membOut, bedOut));

        } catch (Exception e) {
            throw new RuntimeException(e);
        }
    }

    private static int[] parseCoords(String desc) {
        int start = -1, end = -1;
        if (desc != null && desc.contains(":") && desc.contains("-")) {
            try {
                String[] chromAndRange = desc.trim().split("\\s+")[0].split(":");
                if (chromAndRange.length == 2) {
                    String[] bounds = chromAndRange[1].split("-");
                    if (bounds.length == 2) {
                        start = Integer.parseInt(bounds[0]);
                        end = Integer.parseInt(bounds[1]);
                    }
                }
            } catch (NumberFormatException ignored) {
                start = -1;
                end = -1;
            }
        }
        return new int[]{start, end};
    }

    private static void appendWrapped(BufferedWriter w, String seq, int width) throws IOException {
        for (int pos = 0; pos < seq.length(); pos += width) {
            int len = Math.min(width, seq.length() - pos);
            w.write(seq, pos, len);
            w.newLine();
        }
    }

    private static Map<String, GenomeInfo> loadGenomeMap(Path path) throws IOException {
        Map<String, GenomeInfo> map = new HashMap<>();
        String delimiter = path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".csv")
                ? "," : "\t";
        try (BufferedReader br = Files.newBufferedReader(path, StandardCharsets.UTF_8)) {
            String line;
            boolean first = true;
            while ((line = br.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] cols = line.split(delimiter, -1);
                if (first) {
                    first = false;
                    if (cols.length >= 3 && cols[0].trim().equalsIgnoreCase("chrom")
                            && cols[1].trim().equalsIgnoreCase("genome")) {
                        continue;
                    }
                }
                if (cols.length < 3) continue;
                String chromCode = cols[0].trim();
                String orgGenome = cols[1].trim();
                String orgChrom = cols[2].trim();
                String genome = chromCode.length() >= 2 ? chromCode.substring(0, 2) : chromCode;
                map.put(chromCode, new GenomeInfo(genome, chromCode, orgGenome, orgChrom));
            }
        }
        return map;
    }

    private record GenomeInfo(String genome, String chrom, String orgGenome, String orgChrom) {}

    public static final class SeqMeta {
        private final String id;
        private final String genome;
        private final String chrom;
        private final String orgGenome;
        private final String orgChrom;
        private int length = -1;
        private int start = -1;
        private int end = -1;

        public SeqMeta(String id, Map<String, GenomeInfo> genomeMap) {
            this.id = Objects.requireNonNull(id, "id");
            String defaultGenome = id.length() >= 2 ? id.substring(0, 2) : id;
            String defaultChrom = id.length() >= 4 ? id.substring(0, 4) : id;

            GenomeInfo info = genomeMap.get(defaultChrom);
            if (info != null) {
                this.genome = info.genome();
                this.chrom = info.chrom();
                this.orgGenome = info.orgGenome();
                this.orgChrom = info.orgChrom();
            } else {
                this.genome = defaultGenome;
                this.chrom = defaultChrom;
                this.orgGenome = defaultGenome;
                this.orgChrom = defaultChrom;
            }
        }

        public String getId() { return id; }
        public String getGenome() { return genome; }
        public String getChrom() { return chrom; }
        public String getChromCode() {
            return chrom.length() > genome.length() ? chrom.substring(genome.length()) : chrom;
        }
        public String getOrgGenome() { return orgGenome; }
        public String getOrgChrom() { return orgChrom; }
        public int getLength() { return length; }
        public int getStart() { return start; }
        public int getEnd() { return end; }

        public void setLength(int length) { this.length = length; }
        public void setStart(int start) { this.start = start; }
        public void setEnd(int end) { this.end = end; }
    }

    public static final class Cluster {
        private final String clusterId;
        private final List<SeqMeta> members;
        private final SeqMeta rep;
        private final int size;
        private final int ngenotypes;
        private final int minLength;
        private final int maxLength;
        private final double meanLength;
        private final double sdLength;
        private final double cvLength;
        private final String mainChrom;
        private final double mainChromFraction;
        private final int nChroms;

        public Cluster(String clusterId, List<SeqMeta> members) {
            this.clusterId = clusterId;
            if (members == null || members.isEmpty()) {
                throw new IllegalArgumentException("Cluster must have at least one member");
            }
            this.members = new ArrayList<>(members);
            this.members.sort(Comparator.comparingInt(SeqMeta::getLength).reversed()
                    .thenComparing(SeqMeta::getId));
            this.rep = this.members.get(0);
            this.size = this.members.size();

            Set<String> genotypes = this.members.stream()
                    .map(SeqMeta::getGenome)
                    .collect(Collectors.toSet());
            this.ngenotypes = genotypes.size();

            List<Integer> lengths = this.members.stream()
                    .map(SeqMeta::getLength)
                    .collect(Collectors.toList());
            this.minLength = Collections.min(lengths);
            this.maxLength = Collections.max(lengths);
            this.meanLength = lengths.stream().mapToInt(Integer::intValue).average().orElse(0.0);
            double mean = this.meanLength;
            this.sdLength = Math.sqrt(lengths.stream()
                    .mapToDouble(l -> Math.pow(l - mean, 2))
                    .average().orElse(0.0));
            this.cvLength = mean == 0.0 ? 0.0 : this.sdLength / mean;

            Map<String, Integer> chromCounts = new HashMap<>();
            int chromValidTotal = 0;
            for (SeqMeta seq : this.members) {
                String c = seq.getChrom();
                if (c != null && !c.equals("chrUn")) {
                    chromCounts.merge(c, 1, Integer::sum);
                    chromValidTotal++;
                }
            }
            String majorChrom = "NA";
            int maxCount = 0;
            for (Map.Entry<String, Integer> e : chromCounts.entrySet()) {
                if (e.getValue() > maxCount) {
                    maxCount = e.getValue();
                    majorChrom = e.getKey();
                }
            }
            this.mainChrom = majorChrom;
            this.nChroms = chromCounts.size();
            this.mainChromFraction = chromValidTotal == 0
                    ? 0.0 : ((double) maxCount) / chromValidTotal;
        }

        public String repSummaryTSV() {
            return String.join("\t",
                    clusterId,
                    rep.getId(),
                    rep.getGenome(),
                    rep.getChrom(),
                    rep.getOrgGenome(),
                    rep.getOrgChrom(),
                    Integer.toString(rep.getLength()),
                    Integer.toString(rep.getStart()),
                    Integer.toString(rep.getEnd()),
                    Integer.toString(size),
                    Integer.toString(ngenotypes),
                    Integer.toString(minLength),
                    Integer.toString(maxLength),
                    fmt(meanLength),
                    fmt(sdLength),
                    fmt(cvLength),
                    mainChrom,
                    fmt(mainChromFraction),
                    Integer.toString(nChroms));
        }

        public List<String> membersSummaryTSV() {
            List<String> lines = new ArrayList<>(members.size());
            for (SeqMeta m : members) {
                lines.add(String.join("\t",
                        clusterId,
                        m.getId(),
                        m.getGenome(),
                        m.getChrom(),
                        m.getOrgGenome(),
                        m.getOrgChrom(),
                        Integer.toString(m.getLength()),
                        Integer.toString(m.getStart()),
                        Integer.toString(m.getEnd())));
            }
            return lines;
        }

        public String repBEDLine() {
            int bedStart = rep.getStart() > 0 ? rep.getStart() - 1 : 0;
            int bedEnd = Math.max(bedStart, rep.getEnd());
            return String.join("\t",
                    rep.getChromCode(),
                    Integer.toString(bedStart),
                    Integer.toString(bedEnd),
                    rep.getId());
        }

        private static String fmt(double v) {
            return String.format(Locale.ROOT, "%.4f", v);
        }
    }

    private void validateParameters() {
        if (scrFile == null || !Files.isRegularFile(scrFile)) {
            throw new IllegalArgumentException("Single-copy FASTA file does not exist: " + scrFile);
        }
        if (clustersFile == null || !Files.isRegularFile(clustersFile)) {
            throw new IllegalArgumentException("Clusters TSV file does not exist: " + clustersFile);
        }
        if (genomeMapFile == null || !Files.isRegularFile(genomeMapFile)) {
            throw new IllegalArgumentException("Genome map file does not exist: " + genomeMapFile);
        }
        if (outPrefix == null) {
            throw new IllegalArgumentException("Output prefix must not be null");
        }
    }
}