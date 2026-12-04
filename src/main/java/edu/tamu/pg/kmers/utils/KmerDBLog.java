package edu.tamu.pg.kmers.utils;

/** Prints an aligned "label : value" block through Logger. */
public final class KmerDBLog {

    private static final int WIDTH = 55;

    private final String source;

    public KmerDBLog(String source) {
        this.source = source;
    }

    public KmerDBLog title(String title) {
        String text = " " + title + " ";
        int left = Math.max(0, (WIDTH - text.length()) / 2);
        int right = Math.max(0, WIDTH - text.length() - left);
        Logger.info(source, "=".repeat(left) + text + "=".repeat(right));
        return this;
    }

    public KmerDBLog row(String label, String format, Object... values) {
        Logger.info(source, String.format("%-28s: ", label) + String.format(format, values));
        return this;
    }

    /** Whole number with thousands separators. */
    public KmerDBLog count(String label, long value) {
        return row(label, "%,d", value);
    }

    /** A duration given in nanoseconds, shown in seconds. */
    public KmerDBLog time(String label, long nanos) {
        return row(label, "%.2f s", nanos / 1e9);
    }

    public void end() {
        Logger.info(source, "=".repeat(WIDTH));
    }
}