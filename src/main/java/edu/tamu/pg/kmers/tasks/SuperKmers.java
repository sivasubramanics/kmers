package edu.tamu.pg.kmers.tasks;

import edu.tamu.pg.kmers.data.Fasta;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.OutputStream;

/**
 * - A super-k-mer is a run of neighboring k-mers sharing a minimizer.
 * - Stored as a 2-byte length followed by the bases, 4 per byte.
 */
final class SuperKmers {

    private static final int MINIMIZER = 9;
    private static final int MAX_LENGTH = 65_535;

    private SuperKmers() {
    }

    /** Splits record[from, to) into super-k-mers and appends them to the bins. */
    static int split(Fasta record, int from, int to, int k, int skip, OutputStream[] bins)
            throws IOException {
        Splitter splitter = new Splitter(record, k, skip, bins.length);
        record.forEachKmer(Math.min(MINIMIZER, k), true, from, to,
                (pos, mmer) -> splitter.accept(pos, mmer[0]));
        splitter.emit();

        for (int i = 0; i < bins.length; i++) {
            if (splitter.local[i] == null) continue;
            synchronized (bins[i]) {
                splitter.local[i].writeTo(bins[i]);
            }
        }
        return splitter.emitted;
    }

    /** Decodes a whole bin into canonical k-mers, packed back to back. */
    static long[] expand(byte[] bin, int k) {
        int words = (k - 1) / 32 + 1;
        int last = words - 1;
        int topBits = 2 * k - 64 * last;
        long mask = -1L >>> (64 - topBits);

        long total = 0;
        for (int p = 0; p < bin.length; p += 2 + (length(bin, p) + 3) / 4) {
            total += length(bin, p) - k + 1;
        }
        long[] out = new long[Math.toIntExact(total * words)];
        long[] fwd = new long[words], rev = new long[words];
        int n = 0;

        for (int p = 0; p < bin.length; p += 2 + (length(bin, p) + 3) / 4) {
            int len = length(bin, p);
            // no reset needed: the first k bases push out all earlier contents
            for (int i = 0; i < len; i++) {
                long c = (bin[p + 2 + (i >>> 2)] >>> (6 - ((i & 3) << 1))) & 3;
                for (int j = last; j > 0; j--) {
                    fwd[j] = (fwd[j] << 2) | (fwd[j - 1] >>> 62);
                }
                fwd[0] = (fwd[0] << 2) | c;
                fwd[last] &= mask;
                for (int j = 0; j < last; j++) {
                    rev[j] = (rev[j] >>> 2) | (rev[j + 1] << 62);
                }
                rev[last] = (rev[last] >>> 2) | ((3 - c) << (topBits - 2));

                if (i < k - 1) continue;
                long[] canonical = fwd;
                for (int j = last; j >= 0; j--) {
                    if (fwd[j] != rev[j]) {
                        if (Long.compareUnsigned(rev[j], fwd[j]) < 0) canonical = rev;
                        break;
                    }
                }
                for (int j = 0; j < words; j++) out[n++] = canonical[j];
            }
        }
        return out;
    }

    private static int length(byte[] bin, int p) {
        return ((bin[p] & 255) << 8) | (bin[p + 1] & 255);
    }

    private static long mix(long x) {
        x ^= 0x9E3779B97F4A7C15L;
        x = (x ^ (x >>> 33)) * 0xff51afd7ed558ccdL;
        x = (x ^ (x >>> 33)) * 0xc4ceb9fe1a85ec53L;
        return x ^ (x >>> 33);
    }

    /** Tracks the smallest m-mer hash in a sliding window. One instance per chunk. */
    private static final class Splitter {
        private final Fasta record;
        private final int k, skip, window;
        private final long[] hashes;
        private final int[] positions;
        final ByteArrayOutputStream[] local;

        private int head, tail, run, previousPos = -2;
        private int first = -1, previousStart;
        private long minimizer;
        int emitted;

        Splitter(Fasta record, int k, int skip, int bins) {
            this.record = record;
            this.k = k;
            this.skip = skip;
            this.window = k - Math.min(MINIMIZER, k) + 1;
            this.hashes = new long[window];
            this.positions = new int[window];
            this.local = new ByteArrayOutputStream[bins];
        }

        void accept(int pos, long mmer) {
            if (pos != previousPos + 1) { // gap caused by an ambiguous base
                head = tail = run = 0;
            }
            previousPos = pos;
            run++;

            long hash = mix(mmer);
            while (head < tail && positions[head % window] <= pos - window) head++;
            while (head < tail && hashes[(tail - 1) % window] >= hash) tail--;
            hashes[tail % window] = hash;
            positions[tail % window] = pos;
            tail++;
            if (run < window) return;

            int start = pos - window + 1;
            if (start % skip != 0) return;
            long min = hashes[head % window];

            boolean extends_ = first >= 0 && start == previousStart + 1
                    && min == minimizer && start + k - first <= MAX_LENGTH;
            if (!extends_) {
                emit();
                first = start;
                minimizer = min;
            }
            previousStart = start;
        }

        void emit() {
            if (first < 0) return;
            int len = previousStart + k - first;
            int packedBytes = (len + 3) / 4;
            byte[] rec = new byte[2 + packedBytes];
            rec[0] = (byte) (len >>> 8);
            rec[1] = (byte) len;
            for (int i = 0, outIdx = 2; i < len; i += 4, outIdx++) {
                int packed = 0;
                for (int j = 0; j < 4; j++) {
                    packed <<= 2;
                    if (i + j < len) packed |= record.getRawCodeUnchecked(first + i + j);
                }
                rec[outIdx] = (byte) packed;
            }

            int bin = (int) (mix(minimizer) >>> 40) & (local.length - 1);
            if (local[bin] == null) local[bin] = new ByteArrayOutputStream(256);
            local[bin].write(rec, 0, rec.length);
            emitted++;
        }
    }
}