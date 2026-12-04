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
 * Streaming FASTA reader. It can be iterated only once.
 *
 * <p>The returned {@link Fasta} is reused: its contents are valid only until the
 * next call to {@code hasNext()} or {@code next()}. Use {@link Fasta#copy()}
 * to keep a record longer.
 */
public final class FastaReader implements Iterable<Fasta>, AutoCloseable {

    private static final int DEFAULT_BUFFER_SIZE = 262_144; // 256 KB

    private final InputStream in;
    private final byte[] buffer;
    private int pos = 0;
    private int limit = 0;
    private boolean eof = false;
    private boolean atLineStart = true;
    private boolean iteratorCreated = false;

    public FastaReader(Path path) throws IOException {
        this(path, DEFAULT_BUFFER_SIZE);
    }

    public FastaReader(Path path, int bufferSize) throws IOException {
        if (bufferSize <= 0) {
            throw new IllegalArgumentException("bufferSize must be positive: " + bufferSize);
        }
        this.buffer = new byte[bufferSize];
        this.in = open(path, bufferSize);
    }

    private static InputStream open(Path path, int bufferSize) throws IOException {
        InputStream stream = Files.newInputStream(path);
        if (!path.getFileName().toString().endsWith(".gz")) {
            return stream; // we do our own buffering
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
            throw new IllegalStateException("FastaReader can only be iterated once");
        }
        iteratorCreated = true;

        return new Iterator<>() {
            private final Fasta current = new Fasta();
            private final ByteArrayOutputStream headerBuf = new ByteArrayOutputStream(128);
            private boolean ready = false;    // loaded but not yet returned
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
                ready = false; // read ahead only when asked again
                return current;
            }

            private boolean readRecord() throws IOException {
                current.reset();
                headerBuf.reset();
                boolean started = false;
                boolean inHeader = false;

                while (true) {
                    fillIfNeeded();
                    if (pos >= limit) {
                        break;
                    }

                    byte b = buffer[pos];
                    if (b == '\n') {
                        pos++;
                        atLineStart = true;
                        if (inHeader) {
                            inHeader = false;
                            current.setHeader(headerBuf.toByteArray(), 0, headerBuf.size());
                        }
                        continue;
                    }
                    if (b == '\r') {
                        pos++;
                        continue;
                    }

                    if (atLineStart && b == '>') {
                        if (started) {
                            return true; // leave '>' for the next record
                        }
                        started = true;
                        inHeader = true;
                        atLineStart = false;
                        pos++;
                        continue;
                    }
                    atLineStart = false;

                    if (inHeader) {
                        headerBuf.write(b);
                        pos++;
                        continue;
                    }

                    if (!started) {
                        throw new IOException("Invalid FASTA: data before the first '>' header");
                    }

                    int start = pos;
                    while (pos < limit && buffer[pos] != '\n' && buffer[pos] != '\r') {
                        if (buffer[pos] == '>') {
                            throw new IOException("Invalid FASTA: '>' inside a sequence line");
                        }
                        pos++;
                    }
                    current.appendSequence(buffer, start, pos - start);
                }

                if (inHeader) { // last header had no trailing newline
                    current.setHeader(headerBuf.toByteArray(), 0, headerBuf.size());
                }
                return started;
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