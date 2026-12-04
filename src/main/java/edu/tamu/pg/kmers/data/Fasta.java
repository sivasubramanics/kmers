package edu.tamu.pg.kmers.data;

import java.nio.charset.StandardCharsets;
import java.util.Arrays;

/**
 * 2-bit packed FASTA record: A=0, C=1, G=2, T/U=3.
 * First base of each 32-base word sits in the highest bits (bits 63..62).
 */
public class Fasta {

    public static final int BASE_A = 0;
    public static final int BASE_C = 1;
    public static final int BASE_G = 2;
    public static final int BASE_T = 3;
    public static final int BASE_AMBIGUOUS = -1;

    private static final byte[] CODE = new byte[256];
    static {
        Arrays.fill(CODE, (byte) -1);
        String acgt = "ACGTacgt";
        for (int i = 0; i < acgt.length(); i++) {
            CODE[acgt.charAt(i)] = (byte) (i & 3);
        }
        CODE['U'] = CODE['u'] = 3;
    }

    private byte[] name = new byte[0];
    private int nameLength = 0;
    private byte[] description = new byte[0];
    private int descriptionLength = 0;
    private long[] bases = new long[128];    // 32 bases per long
    private long[] ambiguous = new long[64]; // 1 bit per base, 64 per long
    private int seqLength = 0;

    public void setName(byte[] buf, int off, int len) {
        if (name.length < len) {
            name = new byte[len];
        }
        System.arraycopy(buf, off, name, 0, len);
        nameLength = len;
    }

    public String getNameString() {
        return new String(name, 0, nameLength, StandardCharsets.UTF_8);
    }

    public void setDescription(byte[] buf, int off, int len) {
        if (len <= 0) {
            descriptionLength = 0;
            return;
        }
        if (description.length < len) {
            description = new byte[len];
        }
        System.arraycopy(buf, off, description, 0, len);
        descriptionLength = len;
    }

    public String getDescriptionString() {
        return new String(description, 0, descriptionLength, StandardCharsets.UTF_8);
    }

    /**
     * Splits a full header line into name (before the first space) and
     * description (everything after the first space until end of line).
     */
    public void setHeader(byte[] buf, int off, int len) {
        int spaceIdx = -1;
        for (int i = 0; i < len; i++) {
            if (buf[off + i] == ' ') {
                spaceIdx = i;
                break;
            }
        }
        if (spaceIdx < 0) {
            setName(buf, off, len);
            descriptionLength = 0;
        } else {
            setName(buf, off, spaceIdx);
            int descStart = off + spaceIdx + 1;
            int descLen = len - spaceIdx - 1;
            setDescription(buf, descStart, descLen);
        }
    }

    public void reset() {
        nameLength = 0;
        descriptionLength = 0;
        seqLength = 0;
    }

    public void resetSequence() {
        seqLength = 0;
    }

    public int length() {
        return seqLength;
    }

    public void appendSequence(byte[] buf, int off, int len) {
        if (len <= 0) {
            return;
        }
        int end = Math.addExact(seqLength, len);
        ensureCapacity(end);
        long[] b = bases;
        long[] a = ambiguous;
        for (int i = seqLength, j = off; i < end; i++, j++) {
            int c = CODE[buf[j] & 0xFF];
            long code = c & (~c >> 31);          // invalid (-1) becomes 0
            long bad = c >>> 31;                 // 1 if invalid, 0 if valid
            long v = code << (62 - ((i & 31) << 1));
            long m = bad << i;                   // shift is taken mod 64 in Java
            // Overwrite on a new word so reused arrays need no clearing
            if ((i & 31) == 0) {
                b[i >>> 5] = v;
            } else {
                b[i >>> 5] |= v;
            }
            if ((i & 63) == 0) {
                a[i >>> 6] = m;
            } else {
                a[i >>> 6] |= m;
            }
        }
        seqLength = end;
    }

    private void ensureCapacity(int n) {
        int words = (int) ((n + 31L) >>> 5);
        if (words > bases.length) {
            bases = Arrays.copyOf(bases, Math.max(words, bases.length * 2));
        }
        int maskWords = (int) ((n + 63L) >>> 6);
        if (maskWords > ambiguous.length) {
            ambiguous = Arrays.copyOf(ambiguous, Math.max(maskWords, ambiguous.length * 2));
        }
    }

    /** Returns true if position {@code i} is ambiguous (not A/C/G/T/U). */
    public boolean isAmbiguous(int i) {
        checkIndex(i);
        return isAmbiguousUnchecked(i);
    }

    /** Fast unchecked ambiguity test for tight loops where {@code 0 <= i < length()}. */
    public boolean isAmbiguousUnchecked(int i) {
        return ((ambiguous[i >>> 6] >>> i) & 1L) != 0;
    }

    /**
     * Returns the 2-bit base code (0=A, 1=C, 2=G, 3=T/U) at position {@code i},
     * or {@link #BASE_AMBIGUOUS} (-1) if position {@code i} is ambiguous.
     */
    public int getBase(int i) {
        checkIndex(i);
        return getBaseUnchecked(i);
    }

    /**
     * Fast unchecked base lookup for tight loops where {@code 0 <= i < length()}.
     * Returns 0..3 for A/C/G/T/U, or -1 if ambiguous.
     */
    public int getBaseUnchecked(int i) {
        if (((ambiguous[i >>> 6] >>> i) & 1L) != 0) {
            return BASE_AMBIGUOUS;
        }
        return (int) (bases[i >>> 5] >>> (62 - ((i & 31) << 1))) & 3;
    }

    /**
     * Fast unchecked raw 2-bit code (0..3) at position {@code i} without checking
     * ambiguity; pair with {@link #isAmbiguousUnchecked(int)} when needed.
     */
    public int getRawCodeUnchecked(int i) {
        return (int) (bases[i >>> 5] >>> (62 - ((i & 31) << 1))) & 3;
    }

    /** Direct read-only access to packed 32-base words for word-level scanners. */
    public long[] baseWords() {
        return bases;
    }

    /** Direct read-only access to 64-bit ambiguity bitset words. */
    public long[] ambiguityWords() {
        return ambiguous;
    }

    /** Ambiguous bases come back as 'N'; case and 'U' are not preserved. */
    /** Ambiguous bases come back as 'N'; case and 'U' are not preserved. */
    public String getSequenceString() {
        return getSequenceString(0, seqLength);
    }

    /** Bases [start, end) as text. */
    public String getSequenceString(int start, int end) {
        java.util.Objects.checkFromToIndex(start, end, seqLength);
        byte[] s = new byte[end - start];
        for (int i = start; i < end; i++) {
            s[i - start] = (byte) (isAmbiguousUnchecked(i) ? 'N' : "ACGT".charAt(getRawCodeUnchecked(i)));
        }
        return new String(s, StandardCharsets.US_ASCII);
    }

    @FunctionalInterface
    public interface KmerConsumer {
        /** kmer is reused: copy it if you need to keep it. Do not modify it. */
        void accept(int pos, long[] kmer);
    }

    public void forEachKmer(int k, boolean canonical, KmerConsumer consumer) {
        forEachKmer(k, canonical, 0, seqLength, consumer);
    }

    /** K-mers within [start, end), every position. */
    public void forEachKmer(int k, boolean canonical, int start, int end, KmerConsumer consumer) {
        forEachKmer(k, canonical, start, end, 1, consumer);
    }

    /** K-mers over the whole record, every skip positions. */
    public void forEachKmerWithSkip(int k, boolean canonical, int skip, KmerConsumer consumer) {
        forEachKmer(k, canonical, 0, seqLength, skip, consumer);
    }

    /**
     * K-mers lying entirely within [start, end), starting at start, start + skip, ...
     * The pos passed to the consumer is relative to the whole record.
     */
    public void forEachKmer(int k, boolean canonical, int start, int end, int skip,
                            KmerConsumer consumer) {
        if (k < 1) throw new IllegalArgumentException("k must be positive");
        if (skip < 1) throw new IllegalArgumentException("skip must be positive");
        if (start < 0 || end > seqLength || start > end) {
            throw new IndexOutOfBoundsException(
                    "start=" + start + ", end=" + end + ", length=" + seqLength);
        }
        if (end - start < k) return;

        int words = (k - 1) / 32 + 1;
        int last = words - 1;
        int topBits = 2 * k - 64 * last;
        long topMask = -1L >>> (64 - topBits);
        long[] fwd = new long[words];
        long[] rev = new long[words];
        long word = bases[start >>> 5] << ((start & 31) << 1);
        long amb = ambiguous[start >>> 6] >>> start;
        int run = 0;
        long nextEnd = (long) start + k - 1; // last base of the next wanted k-mer

        for (int i = start; i < end; i++) {
            if ((i & 31) == 0) word = bases[i >>> 5];
            if ((i & 63) == 0) amb = ambiguous[i >>> 6];
            long c = word >>> 62;
            word <<= 2;

            for (int j = last; j > 0; j--) {
                fwd[j] = (fwd[j] << 2) | (fwd[j - 1] >>> 62);
            }
            fwd[0] = (fwd[0] << 2) | c;
            fwd[last] &= topMask;

            if (canonical) {
                for (int j = 0; j < last; j++) {
                    rev[j] = (rev[j] >>> 2) | (rev[j + 1] << 62);
                }
                rev[last] = (rev[last] >>> 2) | ((3 - c) << (topBits - 2));
            }

            run = (amb & 1) == 0 ? run + 1 : 0;
            amb >>>= 1;

            if (i != nextEnd) continue;
            nextEnd += skip;
            if (run < k) continue;

            long[] result = fwd;
            if (canonical) {
                for (int j = last; j >= 0; j--) {
                    if (fwd[j] != rev[j]) {
                        if (Long.compareUnsigned(rev[j], fwd[j]) < 0) result = rev;
                        break;
                    }
                }
            }
            consumer.accept(i - k + 1, result);
        }
    }

    /** Random access in O(W). Returns null if the window has an ambiguous base. */
    public long[] kmer(int pos, int k, boolean canonical) {
        if (k < 1 || pos < 0 || k > seqLength - pos) {
            throw new IllegalArgumentException(
                    "Invalid window: pos=" + pos + ", k=" + k + ", length=" + seqLength);
        }
        if (hasAmbiguity(pos, k)) return null;

        int words = (k - 1) / 32 + 1;
        long[] out = new long[words];

        boolean useReverse = false;
        if (canonical) {
            for (int j = words - 1; j >= 0; j--) {
                long f = forwardWord(pos, k, j);
                long r = reverseWord(pos, k, j);
                if (f != r) {
                    useReverse = Long.compareUnsigned(r, f) < 0;
                    break;
                }
            }
        }
        for (int j = 0; j < words; j++) {
            out[j] = useReverse ? reverseWord(pos, k, j) : forwardWord(pos, k, j);
        }
        return out;
    }

    private boolean hasAmbiguity(int pos, int k) {
        int end = pos + k - 1;
        int first = pos >>> 6;
        int lastWord = end >>> 6;
        for (int w = first; w <= lastWord; w++) {
            long m = ambiguous[w];
            if (w == first) m &= -1L << pos;
            if (w == lastWord) m &= -1L >>> (63 - (end & 63));
            if (m != 0) return true;
        }
        return false;
    }

    /** n bases (1..32) starting at p, right-aligned. */
    private long chunk(int p, int n) {
        int w = p >>> 5;
        int offset = p & 31;
        long x = bases[w] << (2 * offset);
        if (offset + n > 32) x |= bases[w + 1] >>> (64 - 2 * offset);
        return x >>> (64 - 2 * n);
    }

    private long forwardWord(int pos, int k, int j) {
        int n = Math.min(32, k - 32 * j);
        return chunk(pos + k - 32 * j - n, n);
    }

    private long reverseWord(int pos, int k, int j) {
        int n = Math.min(32, k - 32 * j);
        long x = Long.reverseBytes(~chunk(pos + 32 * j, n));
        x = ((x & 0x0F0F0F0F0F0F0F0FL) << 4) | ((x >>> 4) & 0x0F0F0F0F0F0F0F0FL);
        x = ((x & 0x3333333333333333L) << 2) | ((x >>> 2) & 0x3333333333333333L);
        return x >>> (64 - 2 * n);
    }

    public Fasta copy() {
        Fasta f = new Fasta();
        f.name = Arrays.copyOf(name, nameLength);
        f.nameLength = nameLength;
        f.description = Arrays.copyOf(description, descriptionLength);
        f.descriptionLength = descriptionLength;
        f.bases = Arrays.copyOf(bases, Math.max(1, (int) ((seqLength + 31L) >>> 5)));
        f.ambiguous = Arrays.copyOf(ambiguous, Math.max(1, (int) ((seqLength + 63L) >>> 6)));
        f.seqLength = seqLength;
        return f;
    }

    private void checkIndex(int i) {
        if (i < 0 || i >= seqLength) {
            throw new IndexOutOfBoundsException("index=" + i + ", length=" + seqLength);
        }
    }
}