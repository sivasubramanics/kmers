package edu.tamu.pg.kmers.tasks;

/**
 * In-place radix sort. Each entry is {@code stride} longs and begins with the
 * k-mer, least significant word first.
 */
public final class KmerSort {

    private KmerSort() {
    }

    public static void sort(long[] a, int k, int stride, int entries) {
        int words = (k - 1) / 32 + 1;
        radix(a, words, stride, 0, entries, (2 * k - 1) / 8);
    }

    private static void radix(long[] a, int words, int stride, int lo, int hi, int byteIndex) {
        if (hi - lo <= 48) {
            insertion(a, words, stride, lo, hi);
            return;
        }
        int w = byteIndex >>> 3, shift = (byteIndex & 7) << 3;
        int[] next = new int[256], end = new int[256];
        for (int i = lo; i < hi; i++) end[(int) (a[i * stride + w] >>> shift) & 255]++;
        for (int b = 0, sum = lo; b < 256; b++) {
            next[b] = sum;
            sum += end[b];
            end[b] = sum;
        }
        for (int b = 0; b < 256; b++) {
            while (next[b] < end[b]) {
                int target = (int) (a[next[b] * stride + w] >>> shift) & 255;
                if (target == b) next[b]++;
                else swap(a, stride, next[b], next[target]++);
            }
        }
        if (byteIndex == 0) return;
        for (int b = 0, start = lo; b < 256; start = end[b++]) {
            if (end[b] - start > 1) radix(a, words, stride, start, end[b], byteIndex - 1);
        }
    }

    private static void insertion(long[] a, int words, int stride, int lo, int hi) {
        for (int i = lo + 1; i < hi; i++) {
            for (int j = i; j > lo && less(a, words, stride, j, j - 1); j--) {
                swap(a, stride, j, j - 1);
            }
        }
    }

    private static boolean less(long[] a, int words, int stride, int x, int y) {
        for (int w = words - 1; w >= 0; w--) {
            int c = Long.compareUnsigned(a[x * stride + w], a[y * stride + w]);
            if (c != 0) return c < 0;
        }
        return false;
    }

    private static void swap(long[] a, int stride, int x, int y) {
        for (int i = 0; i < stride; i++) {
            long t = a[x * stride + i];
            a[x * stride + i] = a[y * stride + i];
            a[y * stride + i] = t;
        }
    }
}