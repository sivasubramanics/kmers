package edu.tamu.pg.kmers.data;

import java.util.Objects;

public final class Kmer {

    private final int k;
    private final long hi; // upper bits
    private final long lo; // lower 64 bits

    public Kmer(int k, long hi, long lo) {
        this.k = k;
        this.hi = hi;
        this.lo = lo;
    }

    public int length() {
        return k;
    }

    public long hi() {
        return hi;
    }

    public long lo() {
        return lo;
    }

    @Override
    public String toString() {
        char[] chars = new char[k];
        for (int i = 0; i < k; i++) {
            int bitPos = 2 * (k - 1 - i);
            int code = (int) (bitPos >= 64
                    ? ((hi >>> (bitPos - 64)) & 0b11L)
                    : ((lo >>> bitPos) & 0b11L));
            chars[i] = switch (code) {
                case 0 -> 'A';
                case 1 -> 'C';
                case 2 -> 'G';
                case 3 -> 'T';
                default -> 'N';
            };
        }
        return new String(chars);
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof Kmer other)) return false;
        return k == other.k && hi == other.hi && lo == other.lo;
    }

    @Override
    public int hashCode() {
        return Objects.hash(k, hi, lo);
    }
}