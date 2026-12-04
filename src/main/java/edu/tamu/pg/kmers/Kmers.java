package edu.tamu.pg.kmers;


import edu.tamu.pg.kmers.plugins.*;
import edu.tamu.pg.kmers.utils.Configs;
import edu.tamu.pg.kmers.utils.Utils;
import picocli.CommandLine;
import picocli.CommandLine.*;
import edu.tamu.pg.kmers.utils.Logger;

import java.io.IOException;
import java.util.Locale;

@Command(name = "kmers", description = "kmer utilities", sortOptions = false, mixinStandardHelpOptions = true, versionProvider = Configs.VersionProvider.class,
        subcommands = {
                Count.class,
                Query.class,
                CountReads.class,
                Anchors.class,
                ExtractKmers.class,
                PanCluster.class,
                Cohort.class,
                ExportMatrix.class
        })
public class Kmers {
    public static void main(String[] args) throws IOException {
        Locale.setDefault(Locale.US);
        final Kmers kmers = new Kmers();
        final CommandLine cmd = new CommandLine(kmers);

        // Custom section renderer for grouped subcommands
        cmd.getHelpSectionMap().put(
                CommandLine.Model.UsageMessageSpec.SECTION_KEY_COMMAND_LIST,
                help ->
                        renderCommands(
                                cmd,
                                "Kmer Utilities:",
                                "count",
                                "query",
                                "count-reads",
                                "extract-kmers",
                                "anchors",
                                "pan-cluster",
                                "cohort",
                                "export-matrix"
                        )
        );

        boolean isHelpOrVersion = false;

        for (String arg : args) {
            if (arg.equals("--help") || arg.equals("-h") || arg.equals("--version") || arg.equals("-V")) {
                isHelpOrVersion = true;
                break;
            }
        }

        long startTime = isHelpOrVersion ? 0 : System.currentTimeMillis();

        int exitCode = cmd.execute(args);
        long endTime = System.currentTimeMillis();

        if (!isHelpOrVersion) {
            String executionTime = String.format("%02d:%02d:%02d",
                    (endTime - startTime) / 3600000,
                    ((endTime - startTime) % 3600000) / 60000,
                    ((endTime - startTime) % 60000) / 1000);

            switch (exitCode) {
                case 0:
                    Logger.info(Kmers.class.getSimpleName(), Utils.memstats());
                    Logger.info(Kmers.class.getSimpleName(), "Total execution time: " + executionTime);
                    break;
                case 2:
                    break;
                default:
                    Logger.error(Kmers.class.getSimpleName(), "Execution failed");
                    break;
            }
        }

        System.exit(exitCode);
    }

    private static String renderCommands(
            CommandLine cmd,
            String heading,
            String... commandNames) {

        StringBuilder sb = new StringBuilder();

        sb.append(System.lineSeparator())
                .append(heading)
                .append(System.lineSeparator());

        for (String name : commandNames) {
            CommandLine command = cmd.getSubcommands().get(name);

            if (command != null) {
                String description =
                        command.getCommandSpec()
                                .usageMessage()
                                .description()[0];

                sb.append(String.format(
                        "  %-15s %s%n",
                        name,
                        description
                ));
            }
        }

        return sb.toString();
    }
}