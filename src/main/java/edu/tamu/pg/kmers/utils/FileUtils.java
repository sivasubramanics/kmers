package edu.tamu.pg.kmers.utils;

import java.nio.file.Path;
import java.util.Locale;

public final class FileUtils {

    public enum Format {
        FASTA,
        FASTQ,
        LIST
    }
    private static final String CLASS_NAME = FileUtils.class.getSimpleName();

    private FileUtils() {}

    public static Format format(Path path) {
        if (path == null || path.getFileName() == null) {
            throw new IllegalArgumentException("Input path must have a file name: " + path);
        }
        String name = path.getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.endsWith(".gz")) {
            name = name.substring(0, name.length() - 3);
        }
        if (name.endsWith(".fna") || name.endsWith(".fasta") || name.endsWith(".fa")) {
            return Format.FASTA;
        }
        if (name.endsWith(".fastq") || name.endsWith(".fq")) {
            return Format.FASTQ;
        }
        if (name.endsWith(".list") || name.endsWith(".fofn")) {
            return Format.LIST;
        }
        Logger.error(CLASS_NAME, "Unsupported input file format: " + path);
        return null;
    }
}