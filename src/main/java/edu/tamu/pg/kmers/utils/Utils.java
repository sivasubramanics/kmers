package edu.tamu.pg.kmers.utils;

public class Utils {

    private static final byte[] BASES = {'A', 'C', 'G', 'T'};

    /** Writes k ASCII bases into dest[off .. off+k-1]. kmer[0] is the least significant word. */
    public static void kmerToBytes(long[] kmer, int k, byte[] dest, int off) {
        int p = off + k - 1;
        for (int w = 0; p >= off; w++) {
            long x = kmer[w];
            for (int j = 0; j < 32 && p >= off; j++) {
                dest[p--] = BASES[(int) x & 3];
                x >>>= 2;
            }
        }
    }

}
