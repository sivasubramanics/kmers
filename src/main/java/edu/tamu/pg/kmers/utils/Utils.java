package edu.tamu.pg.kmers.utils;

import picocli.CommandLine;

import java.util.Arrays;
import java.util.Collection;
import java.lang.management.ManagementFactory;
import java.lang.management.MemoryPoolMXBean;
import java.lang.management.MemoryType;
import java.lang.management.MemoryUsage;

public class Utils {

    private static final byte[] BASES = {'A', 'C', 'G', 'T'};
    private static final long MB = 1L << 20;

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

    public static void printCommandLine(CommandLine commandLine, String className) {
        String name;
        String value;
        Logger.info(className, "========== CMD options - " + className + " ==========");
        for (CommandLine.Model.OptionSpec option : commandLine.getCommandSpec().options()) {
            if (option.isOption()) {
                // if it's help or version skip
                if (option.names()[0].equals("-h") || option.names()[0].equals("--help") || option.names()[0].equals("--version")) {
                    continue;
                }

                if (option.names().length == 1) {
                    name = option.names()[0];
                } else {
                    name = option.names()[1];
                }

                // Skip if getValue is null
                Object rawValue = option.getValue();
                if (rawValue == null) {
                    continue;
                }

                // Format arrays and collections cleanly
                if (rawValue.getClass().isArray()) {
                    value = Arrays.toString((Object[]) rawValue);
                } else if (rawValue instanceof Collection<?>) {
                    value = rawValue.toString();
                } else {
                    value = rawValue.toString();
                }

                Logger.info(className, String.format("%-20s: %s", name, value));
            }
        }
        Logger.info(className, "==================================================");
    }

    public static String memstats() {
        Runtime rt = Runtime.getRuntime();
        long maxMB = rt.maxMemory() / MB;
        long committedMB = rt.totalMemory() / MB;
        long usedMB = (rt.totalMemory() - rt.freeMemory()) / MB;

        long peakUsedBytes = 0L;
        for (MemoryPoolMXBean pool : ManagementFactory.getMemoryPoolMXBeans()) {
            if (pool.getType() == MemoryType.HEAP) {
                MemoryUsage peak = pool.getPeakUsage();
                if (peak != null && peak.getUsed() > 0) {
                    peakUsedBytes += peak.getUsed();
                }
            }
        }

        if (peakUsedBytes > 0) {
            return String.format("Heap (MB): used %,d, peak %,d, committed %,d, max %,d",
                    usedMB, peakUsedBytes / MB, committedMB, maxMB);
        }
        return String.format("Heap (MB): used %,d, committed %,d, max %,d",
                usedMB, committedMB, maxMB);
    }

}
