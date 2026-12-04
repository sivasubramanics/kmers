package edu.tamu.pg.kmers.data;

import edu.tamu.pg.kmers.utils.KmerDBLog;

import java.io.EOFException;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.MappedByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.util.Arrays;

import static java.nio.file.StandardOpenOption.READ;

/**
 * Read-only, memory-mapped k-mer count table. Safe for concurrent queries.
 *
 * File layout (big-endian):
 *   header : int magic, version, k, indexBits, minCount, skip; long records
 *   index  : (2^indexBits + 1) longs; first record number of each prefix
 *   records: sorted; k-mer suffix (most significant byte first), int count
 *
 * The top indexBits of a k-mer are implied by its index bucket. The suffix is
 * the low suffixBytes(k, indexBits) bytes of the k-mer; its first byte may
 * repeat a few prefix bits.
 */
public final class KmerDB {

    public static final int MAGIC = 0x4B4D4442; // "KMDB"
    public static final int VERSION = 2;
    public static final int HEADER_BYTES = 32;
    public static final int MAX_INDEX_BITS = 26;

    private static final String CLASS_NAME = KmerDB.class.getSimpleName();

    private final int k, words, suffixBytes, recordBytes, indexBits, minCount, skip, perSegment;
    private final long size;
    private final long[] index;
    private final MappedByteBuffer[] segments;
    private final Path file;

    /** Bytes needed to store the part of a k-mer not covered by the index. */
    public static int suffixBytes(int k, int indexBits) {
        return (2 * k - indexBits + 7) / 8;
    }

    public KmerDB(Path file) throws IOException {
        this.file = file;
        try (FileChannel ch = FileChannel.open(file, READ)) {
            ByteBuffer h = read(ch, 0, HEADER_BYTES);
            if (h.getInt() != MAGIC || h.getInt() != VERSION) {
                throw new IOException("Not a KmerDB file, or wrong version: " + file);
            }
            k = h.getInt();
            indexBits = h.getInt();
            minCount = h.getInt();
            skip = h.getInt();
            size = h.getLong();
            if (k < 1 || indexBits < 1 || indexBits > Math.min(MAX_INDEX_BITS, 2L * k) || size < 0) {
                throw new IOException("Corrupt header: " + file);
            }
            words = (k - 1) / 32 + 1;
            suffixBytes = suffixBytes(k, indexBits);
            recordBytes = suffixBytes + Integer.BYTES;

            index = new long[(1 << indexBits) + 1];
            long position = HEADER_BYTES;
            for (int i = 0; i < index.length; ) {
                int n = Math.min(index.length - i, 1 << 16);
                read(ch, position, 8 * n).asLongBuffer().get(index, i, n);
                position += 8L * n;
                i += n;
            }
            if (ch.size() != position + size * recordBytes || index[index.length - 1] != size) {
                throw new IOException("Truncated or corrupt file: " + file);
            }

            // map in pieces of up to 1 GB, never splitting a record
            perSegment = (1 << 30) / recordBytes;
            segments = new MappedByteBuffer[Math.toIntExact((size + perSegment - 1) / perSegment)];
            for (int i = 0; i < segments.length; i++) {
                long first = (long) i * perSegment;
                long n = Math.min(perSegment, size - first);
                segments[i] = ch.map(FileChannel.MapMode.READ_ONLY,
                        position + first * recordBytes, n * recordBytes);
            }
        }
    }

    public int k() { return k; }
    public long size() { return size; }
    public int minCount() { return minCount; }
    public int skip() { return skip; }

    /** Asks the OS to bring the records into memory, so early queries are faster. */
    public void preload() {
        for (MappedByteBuffer s : segments) s.load();
    }

    /**
     * Record index {@code 0 .. size() - 1} of this k-mer or its reverse complement,
     * or {@code -1} if not in the table.
     */
    public long indexOf(long[] kmer) {
        if (kmer.length != words) {
            throw new IllegalArgumentException("Expected " + words + " words for k=" + k);
        }
        int topBits = 2 * k - 64 * (words - 1);
        if (topBits < 64 && (kmer[words - 1] >>> topBits) != 0) {
            throw new IllegalArgumentException("Unused high bits must be zero");
        }
        long[] key = canonical(kmer);

        int prefix = prefixOf(key);
        long lo = index[prefix], hi = index[prefix + 1] - 1;
        while (lo <= hi) {
            long mid = (lo + hi) >>> 1;
            MappedByteBuffer s = segments[(int) (mid / perSegment)];
            int offset = (int) (mid % perSegment) * recordBytes;
            int cmp = compareSuffix(s, offset, key);
            if (cmp < 0) lo = mid + 1;
            else if (cmp > 0) hi = mid - 1;
            else return mid;
        }
        return -1L;
    }

    /** Returns the stored count at a known record index from {@link #indexOf(long[])}. */
    public int countAt(long recordIndex) {
        if (recordIndex < 0 || recordIndex >= size) {
            throw new IndexOutOfBoundsException("recordIndex=" + recordIndex + ", size=" + size);
        }
        MappedByteBuffer s = segments[(int) (recordIndex / perSegment)];
        int offset = (int) (recordIndex % perSegment) * recordBytes;
        return s.getInt(offset + suffixBytes);
    }

    /**
     * Count of this k-mer or its reverse complement; 0 if not in the table.
     * Same layout as Fasta: kmer[0] is the least significant word. Not modified.
     */
    public int count(long[] kmer) {
        long idx = indexOf(kmer);
        return idx < 0 ? 0 : countAt(idx);
    }

    /** Convenience method for a k-mer given as text. */
    public int count(String sequence) {
        if (sequence.length() != k) {
            throw new IllegalArgumentException("Expected length " + k);
        }
        long[] kmer = new long[words];
        for (int i = 0; i < k; i++) {
            long code = switch (sequence.charAt(i)) {
                case 'A', 'a' -> 0;
                case 'C', 'c' -> 1;
                case 'G', 'g' -> 2;
                case 'T', 't', 'U', 'u' -> 3;
                default -> -1;
            };
            if (code < 0) return 0; // ambiguous k-mers are never stored
            int r = k - 1 - i;
            kmer[r >>> 5] |= code << ((r & 31) << 1);
        }
        return count(kmer);
    }

    // ---- Summary ----

    public record Stats(long totalCount, long singletons, int maxCount) {
        Stats merge(Stats o) {
            return new Stats(totalCount + o.totalCount, singletons + o.singletons,
                    Math.max(maxCount, o.maxCount));
        }
    }

    /** Everything reported about a database, however the numbers were obtained. */
    public record Summary(Path file, int k, int indexBits, int minCount, int skip, long size,
                          Stats stats, long usedBuckets, long largestBucket) {

        public void log() {
            int suffix = suffixBytes(k, indexBits);
            int record = suffix + Integer.BYTES;
            long entries = (1L << indexBits) + 1;
            long fileBytes = HEADER_BYTES + 8L * entries + size * record;
            double average = usedBuckets == 0 ? 0.0 : (double) size / usedBuckets;

            new KmerDBLog(CLASS_NAME)
                    .title("KmerDB info")
                    .row("KmerDB file", "%s", file)
                    .row("Version", "%d", VERSION)
                    .row("K-mer length", "%d", k)
                    .row("Mode", "canonical (both strands)")
                    .row("Words per query k-mer", "%d", (k - 1) / 32 + 1)
                    .row("Suffix size (bytes)", "%d", suffix)
                    .row("Counter size (bytes)", "%d", Integer.BYTES)
                    .row("Record size (bytes)", "%d", record)
                    .row("Index prefix length", "%d", indexBits / 2)
                    .count("Index entries", entries)
                    .row("Min count", "%d", minCount)
                    .row("Skip", "%d", skip)
                    .count("Unique k-mers stored", size)
                    .count("Stored with count 1", stats.singletons())
                    .count("Total occurrences stored", stats.totalCount())
                    .count("Highest count", stats.maxCount())
                    .count("Used buckets", usedBuckets)
                    .row("Average bucket size", "%.1f", average)
                    .count("Largest bucket size", largestBucket)
                    .row("File size (MB)", "%,.1f", fileBytes / 1e6)
                    .end();
        }
    }

    /** Computes the summary of an existing database by scanning it. */
    public Summary summary() {
        long used = 0, largest = 0;
        for (int i = 0; i < index.length - 1; i++) {
            long n = index[i + 1] - index[i];
            if (n > 0) used++;
            largest = Math.max(largest, n);
        }
        return new Summary(file, k, indexBits, minCount, skip, size, stats(), used, largest);
    }

    public void printSummary() {
        summary().log();
    }

    /** Scans all records in parallel. */
    public Stats stats() {
        return Arrays.stream(segments).parallel()
                .map(this::scan)
                .reduce(new Stats(0, 0, 0), Stats::merge);
    }

    private Stats scan(MappedByteBuffer s) {
        long total = 0, singletons = 0;
        int max = 0;
        for (int p = suffixBytes; p < s.limit(); p += recordBytes) {
            int c = s.getInt(p);
            total += c;
            if (c == 1) singletons++;
            max = Math.max(max, c);
        }
        return new Stats(total, singletons, max);
    }

    // ---- Helpers ----

    private int compareSuffix(ByteBuffer s, int offset, long[] key) {
        if (suffixBytes >= 4 && suffixBytes <= 8) { // 8 bytes stay inside the record
            int shift = 64 - 8 * suffixBytes;
            long stored = s.getLong(offset) >>> shift;
            long wanted = (key[0] << shift) >>> shift;
            return Long.compareUnsigned(stored, wanted);
        }
        for (int b = suffixBytes - 1, p = offset; b >= 0; b--, p++) {
            int stored = s.get(p) & 255;
            int wanted = (int) (key[b >>> 3] >>> ((b & 7) << 3)) & 255;
            if (stored != wanted) return stored - wanted;
        }
        return 0;
    }

    private long[] canonical(long[] kmer) {
        for (int w = words - 1; w >= 0; w--) {
            long rc = reverseComplementWord(kmer, w);
            if (rc == kmer[w]) continue;
            if (Long.compareUnsigned(kmer[w], rc) < 0) return kmer;
            long[] out = new long[words];
            for (int i = 0; i < words; i++) out[i] = reverseComplementWord(kmer, i);
            return out;
        }
        return kmer; // its own reverse complement
    }

    /** Word j of the reverse complement. */
    private long reverseComplementWord(long[] kmer, int j) {
        int shift = 64 * words - 2 * k;
        long x = reversePairs(~kmer[words - 1 - j]) >>> shift;
        if (shift != 0 && j + 1 < words) {
            x |= reversePairs(~kmer[words - 2 - j]) << (64 - shift);
        }
        return x;
    }

    private static long reversePairs(long x) {
        long y = Long.reverse(x);
        return ((y >>> 1) & 0x5555555555555555L) | ((y & 0x5555555555555555L) << 1);
    }

    private int prefixOf(long[] key) {
        int shift = 2 * k - indexBits;
        int w = shift >>> 6, off = shift & 63;
        long v = key[w] >>> off;
        if (off + indexBits > 64) v |= key[w + 1] << (64 - off);
        return (int) v & ((1 << indexBits) - 1);
    }

    private static ByteBuffer read(FileChannel ch, long position, int bytes) throws IOException {
        ByteBuffer b = ByteBuffer.allocate(bytes);
        while (b.hasRemaining()) {
            if (ch.read(b, position + b.position()) < 0) throw new EOFException();
        }
        return b.flip();
    }

    /** Like indexOf, but the k-mer must already be canonical. Returns -1 if absent. */
    public long indexOfCanonical(long[] key) {
        int prefix = prefixOf(key);
        long lo = index[prefix], hi = index[prefix + 1] - 1;
        while (lo <= hi) {
            long mid = (lo + hi) >>> 1;
            MappedByteBuffer s = segments[(int) (mid / perSegment)];
            int offset = (int) (mid % perSegment) * recordBytes;
            int cmp = compareSuffix(s, offset, key);
            if (cmp < 0) lo = mid + 1;
            else if (cmp > 0) hi = mid - 1;
            else return mid;
        }
        return -1;
    }
}