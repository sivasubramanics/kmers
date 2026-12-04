package edu.tamu.pg.kmers.data;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

public class CohortEntry implements Comparable<CohortEntry> {

    public record SampleObservation(int coveredKmers, long numReads) {}

    private final String locusId;
    private final String genome;
    private final String chrom;
    private final String orgGenome;
    private final String orgChrom;
    private final int start;
    private final int end;
    private final int length;

    private int totKmers;
    private int uniqueKmers;

    private final List<SampleObservation> observations = new ArrayList<>();
    private int[] gt = new int[0];
    private double[] gtScaled = new double[0];
    private double[] normalized = new double[0];

    private double minNorm;
    private double maxNorm;
    private double meanNorm;
    private double sdNorm;
    private double cvNorm;

    public CohortEntry(String locusId, String genome, String chrom,
                       String orgGenome, String orgChrom,
                       int start, int end, int length) {
        this.locusId = locusId;
        this.genome = genome;
        this.chrom = chrom;
        this.orgGenome = orgGenome;
        this.orgChrom = orgChrom;
        this.start = start;
        this.end = end;
        this.length = length;
    }

    public void addSample(int coveredKmers, long numReads) {
        observations.add(new SampleObservation(coveredKmers, numReads));
    }

    public void setExistingSample(int gtVal, double gtScaledVal, double normVal,
                                  int coveredKmers, long numReads) {
        observations.add(new SampleObservation(coveredKmers, numReads));
        int idx = observations.size() - 1;
        ensureArrays(idx + 1);
        gt[idx] = gtVal;
        gtScaled[idx] = gtScaledVal;
        normalized[idx] = normVal;
    }

    private void ensureArrays(int n) {
        if (gt.length < n) {
            gt = Arrays.copyOf(gt, n);
            gtScaled = Arrays.copyOf(gtScaled, n);
            normalized = Arrays.copyOf(normalized, n);
        }
    }

    /**
     * Coverage rate for a sample at this locus: coveredKmers / uniqueKmers.
     */
    public double coverageRateAt(int sampleIdx) {
        if (sampleIdx < 0 || sampleIdx >= observations.size() || uniqueKmers <= 0) {
            return 0.0;
        }
        return (double) observations.get(sampleIdx).coveredKmers() / uniqueKmers;
    }

    /**
     * Computes NORM = (rate_i / sampleRateTotals[i]) * scale,
     * followed by GTScaled in [0.0, 2.0] and GT = round(GTScaled).
     */
    public void recompute(double[] sampleRateTotals, double scale) {
        int n = observations.size();
        if (n == 0) {
            gt = new int[0];
            gtScaled = new double[0];
            normalized = new double[0];
            minNorm = maxNorm = meanNorm = sdNorm = cvNorm = 0.0;
            return;
        }

        gt = new int[n];
        gtScaled = new double[n];
        normalized = new double[n];

        double sum = 0.0;
        minNorm = Double.POSITIVE_INFINITY;
        maxNorm = Double.NEGATIVE_INFINITY;

        for (int i = 0; i < n; i++) {
            double rate = coverageRateAt(i);
            double denom = i < sampleRateTotals.length ? sampleRateTotals[i] : 0.0;
            double norm = denom > 0.0 ? (rate / denom) * scale : 0.0;
            normalized[i] = norm;
            sum += norm;
            if (norm < minNorm) minNorm = norm;
            if (norm > maxNorm) maxNorm = norm;
        }

        meanNorm = sum / n;
        double sqSum = 0.0;
        for (double v : normalized) {
            double d = v - meanNorm;
            sqSum += d * d;
        }
        sdNorm = Math.sqrt(sqSum / n);
        cvNorm = meanNorm > 0.0 ? sdNorm / meanNorm : 0.0;

        double range = maxNorm - minNorm;
        for (int i = 0; i < n; i++) {
            double scaled = range > 0.0 ? (2.0 * (normalized[i] - minNorm) / range) : 0.0;
            scaled = Math.max(0.0, Math.min(2.0, scaled));
            gtScaled[i] = scaled;
            gt[i] = (int) Math.round(scaled);
        }
    }

    public String toMatrixLine() {
        StringBuilder sb = new StringBuilder(128 + observations.size() * 24);
        sb.append(locusId).append('\t')
                .append(genome).append('\t')
                .append(chrom).append('\t')
                .append(orgGenome).append('\t')
                .append(orgChrom).append('\t')
                .append(start).append('\t')
                .append(end).append('\t')
                .append(length).append('\t')
                .append(totKmers).append('\t')
                .append(uniqueKmers).append('\t')
                .append(fmt(meanNorm)).append('\t')
                .append(fmt(sdNorm)).append('\t')
                .append(fmt(cvNorm));

        for (int i = 0; i < observations.size(); i++) {
            SampleObservation obs = observations.get(i);
            sb.append('\t')
                    .append(gt[i]).append(':')
                    .append(fmt(gtScaled[i])).append(':')
                    .append(fmt(normalized[i])).append(':')
                    .append(obs.coveredKmers()).append(':')
                    .append(obs.numReads());
        }
        return sb.toString();
    }

    private static String fmt(double v) {
        return String.format(Locale.ROOT, "%.4f", v);
    }

    public String getLocusId() { return locusId; }
    public String getChrom() { return chrom; }
    public int getStart() { return start; }
    public int getTotKmers() { return totKmers; }
    public int getUniqueKmers() { return uniqueKmers; }
    public List<SampleObservation> getObservations() { return observations; }

    public void setTotKmers(int totKmers) { this.totKmers = totKmers; }
    public void setUniqueKmers(int uniqueKmers) { this.uniqueKmers = uniqueKmers; }

    @Override
    public int compareTo(CohortEntry o) {
        int c = this.chrom.compareTo(o.chrom);
        if (c != 0) return c;
        c = Integer.compare(this.start, o.start);
        if (c != 0) return c;
        return this.locusId.compareTo(o.locusId);
    }
}