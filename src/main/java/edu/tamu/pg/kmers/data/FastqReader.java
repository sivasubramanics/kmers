package edu.tamu.pg.kmers.data;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Iterator;
import java.util.NoSuchElementException;
import java.util.zip.GZIPInputStream;

/**
 * Streaming FASTQ reader that discards quality scores and yields {@link Fasta} records.
 * It can be iterated only once.
 *
 * <p>The returned {@link Fasta} is reused: its contents are valid only until the
 * next call to {@code hasNext()} or {@code next()}. Use {@link Fasta#copy()}
 * to keep a record longer.
 */
public final class FastqReader implements Iterable<Fasta>, AutoCloseable {

    private static final int DEFAULT_BUFFER_SIZE = 262_144; // 256 KB

    private final InputStream in;
    private final byte[] buffer;
    private int pos = 0;
    private int limit = 0;
    private boolean eof = false;
    private boolean iteratorCreated = false;

    public FastqReader(Path path) throws IOException {
        this(path, DEFAULT_BUFFER_SIZE);
    }

    public FastqReader(Path path, int bufferSize) throws IOException {
        if (bufferSize <= 0) {
            throw new IllegalArgumentException("bufferSize must be positive: " + bufferSize);
        }
        this.buffer = new byte[bufferSize];
        this.in = open(path, bufferSize);
    }

    private static InputStream open(Path path, int bufferSize) throws IOException {
        InputStream stream = Files.newInputStream(path);
        if (!path.getFileName().toString().endsWith(".gz")) {
            return stream;
        }
        try {
            return new GZIPInputStream(stream, bufferSize);
        } catch (IOException | RuntimeException e) {
            try {
                stream.close();
            } catch (IOException suppressed) {
                e.addSuppressed(suppressed);
            }
            throw e;
        }
    }

    @Override
    public Iterator<Fasta> iterator() {
        if (iteratorCreated) {
            throw new IllegalStateException("FastqReader can only be iterated once");
        }
        iteratorCreated = true;

        return new Iterator<>() {
            private final Fasta current = new Fasta();
            private final ByteArrayOutputStream headerBuf = new ByteArrayOutputStream(128);
            private boolean ready = false;
            private boolean finished = false;

            @Override
            public boolean hasNext() {
                if (!ready && !finished) {
                    try {
                        ready = readRecord();
                    } catch (IOException e) {
                        throw new UncheckedIOException(e);
                    }
                    finished = !ready;
                }
                return ready;
            }

            @Override
            public Fasta next() {
                if (!hasNext()) {
                    throw new NoSuchElementException();
                }
                ready = false;
                return current;
            }

            private boolean readRecord() throws IOException {
                current.reset();
                headerBuf.reset();

                fillIfNeeded();
                if (pos >= limit) {
                    return false; // clean EOF between records
                }

                // 1. Header line: '@' ...
                int first = nextByte();
                if (first != '@') {
                    throw new IOException("Invalid FASTQ: expected '@' header, got '" + (char) first + "'");
                }
                readLineTo(headerBuf);
                current.setHeader(headerBuf.toByteArray(), 0, headerBuf.size());

                // 2. Sequence line(s) until '+' separator (handles both single-line and wrapped FASTQ)
                while (true) {
                    fillIfNeeded();
                    if (pos >= limit) {
                        throw new IOException("Invalid FASTQ: unexpected EOF before '+' quality separator");
                    }
                    if (buffer[pos] == '+') {
                        skipLine();
                        break;
                    }
                    int start = pos;
                    while (pos < limit && buffer[pos] != '\n' && buffer[pos] != '\r') {
                        pos++;
                    }
                    current.appendSequence(buffer, start, pos - start);
                    consumeLineBreak();
                }

                // 3. Quality line(s) matching sequence length (discarded without allocating)
                int remainingQual = current.length();
                while (remainingQual > 0) {
                    fillIfNeeded();
                    if (pos >= limit) {
                        throw new IOException("Invalid FASTQ: truncated quality string (missing "
                                + remainingQual + " bases)");
                    }
                    int start = pos;
                    while (pos < limit && buffer[pos] != '\n' && buffer[pos] != '\r') {
                        pos++;
                    }
                    int lineLen = pos - start;
                    if (lineLen > remainingQual) {
                        throw new IOException("Invalid FASTQ: quality length exceeds sequence length");
                    }
                    remainingQual -= lineLen;
                    consumeLineBreak();
                }

                return true;
            }

            private int nextByte() throws IOException {
                fillIfNeeded();
                return pos < limit ? (buffer[pos++] & 0xFF) : -1;
            }

            private void readLineTo(ByteArrayOutputStream out) throws IOException {
                while (true) {
                    fillIfNeeded();
                    if (pos >= limit) {
                        break;
                    }
                    int start = pos;
                    while (pos < limit && buffer[pos] != '\n' && buffer[pos] != '\r') {
                        pos++;
                    }
                    out.write(buffer, start, pos - start);
                    if (pos < limit && (buffer[pos] == '\n' || buffer[pos] == '\r')) {
                        consumeLineBreak();
                        break;
                    }
                }
            }

            private void skipLine() throws IOException {
                while (true) {
                    fillIfNeeded();
                    if (pos >= limit) {
                        break;
                    }
                    while (pos < limit && buffer[pos] != '\n' && buffer[pos] != '\r') {
                        pos++;
                    }
                    if (pos < limit && (buffer[pos] == '\n' || buffer[pos] == '\r')) {
                        consumeLineBreak();
                        break;
                    }
                }
            }

            private void consumeLineBreak() throws IOException {
                fillIfNeeded();
                if (pos < limit && buffer[pos] == '\r') {
                    pos++;
                }
                fillIfNeeded();
                if (pos < limit && buffer[pos] == '\n') {
                    pos++;
                }
            }
        };
    }

    private void fillIfNeeded() throws IOException {
        if (pos >= limit && !eof) {
            pos = 0;
            limit = 0;
            int n = in.read(buffer, 0, buffer.length);
            if (n < 0) {
                eof = true;
            } else {
                limit = n;
            }
        }
    }

    @Override
    public void close() throws IOException {
        in.close();
    }
}