package edu.tamu.pg.kmers.data;

import edu.tamu.pg.kmers.utils.FileUtils;
import edu.tamu.pg.kmers.utils.FileUtils.Format;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;

/**
 * Streams {@link Fasta} records across one or more FASTA/FASTQ files (plain or .gz),
 * optionally expanded from a list file (one path per line; blank lines and '#' comments ignored).
 */
public final class SequenceReader implements Iterable<Fasta>, AutoCloseable {

    private final List<Path> sources;

    private SequenceReader(List<Path> sources) {
        this.sources = List.copyOf(sources);
    }

    public static SequenceReader open(Path input) throws IOException {
        Format fmt = FileUtils.format(input);
        if (fmt != Format.LIST) {
            return new SequenceReader(List.of(input));
        }
        Path baseDir = input.toAbsolutePath().getParent();
        List<Path> resolved = new ArrayList<>();
        try (BufferedReader br = Files.newBufferedReader(input, StandardCharsets.UTF_8)) {
            String line;
            int lineNum = 0;
            while ((line = br.readLine()) != null) {
                lineNum++;
                String trimmed = line.trim();
                if (trimmed.isEmpty() || trimmed.startsWith("#")) {
                    continue;
                }
                Path entry = Path.of(trimmed);
                if (!entry.isAbsolute() && baseDir != null) {
                    entry = baseDir.resolve(entry);
                }
                Format entryFormat = FileUtils.format(entry);
                if (entryFormat == Format.LIST) {
                    throw new IOException("Nested list files are not supported (line "
                            + lineNum + "): " + entry);
                }
                resolved.add(entry);
            }
        }
        if (resolved.isEmpty()) {
            throw new IOException("Input list file is empty: " + input);
        }
        return new SequenceReader(resolved);
    }

    @Override
    public Iterator<Fasta> iterator() {
        return new Iterator<>() {
            private int idx = 0;
            private AutoCloseable activeCloseable = null;
            private Iterator<Fasta> activeIter = null;

            @Override
            public boolean hasNext() {
                while ((activeIter == null || !activeIter.hasNext()) && idx < sources.size()) {
                    closeCurrent();
                    Path file = sources.get(idx++);
                    try {
                        Format fmt = FileUtils.format(file);
                        if (fmt == Format.FASTA) {
                            FastaReader r = new FastaReader(file);
                            activeCloseable = r;
                            activeIter = r.iterator();
                        } else {
                            FastqReader r = new FastqReader(file);
                            activeCloseable = r;
                            activeIter = r.iterator();
                        }
                    } catch (IOException e) {
                        throw new java.io.UncheckedIOException(e);
                    }
                }
                boolean more = activeIter != null && activeIter.hasNext();
                if (!more) {
                    closeCurrent();
                }
                return more;
            }

            @Override
            public Fasta next() {
                if (!hasNext()) {
                    throw new NoSuchElementException();
                }
                return activeIter.next();
            }

            private void closeCurrent() {
                if (activeCloseable != null) {
                    try {
                        activeCloseable.close();
                    } catch (Exception ignored) {
                    }
                    activeCloseable = null;
                    activeIter = null;
                }
            }
        };
    }

    @Override
    public void close() {
        // Individual readers close as each file finishes;
        // if aborted early, pool shutdown / GC cleans up unclosed streams.
    }
}