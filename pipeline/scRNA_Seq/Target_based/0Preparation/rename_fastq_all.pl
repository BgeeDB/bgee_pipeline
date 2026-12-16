#!/usr/bin/env perl

# This script is not integrated in the pipeline. It renames again the fastq files of all runs already
# downloaded, using 0Preparation/rename_fastq.R (the R1 file is the one whose reads start with 10X barcodes).
# It was created to correct runs downloaded with fastq-dump and renamed with the former approach based on
# read length, that swapped R1 and R2 files when both had the same length
# (see https://www.biostars.org/p/9588563/#9588575). The pipeline now renames fastq-dump files with
# rename_fastq.R (rule parallelized_download), so this script is only useful for runs downloaded before.
# Files already properly named are not modified. A file renaming.info is written in the FASTQ directory of
# each renamed run. /!\ all results generated from a renamed run (kallisto, bustools, ...) have to be regenerated.

# example of command to run it on the sensitive cluster (use the value of $(CLUSTER_CONTAINER_CMD_WITH_BIND) from
# Makefile.common for -containerCmd. On curnagl use $(CLUSTER_LOAD_APPTAINER) $(CLUSTER_CONTAINER_CMD_WITH_BIND_CURNAGL)):
# nohup perl 0Preparation/rename_fastq_all.pl -metadataFile=../../../generated_files/scRNA_Seq/Target_based/metadata_info_10X.txt -whitelistFolder=../../../source_files/scRNA_Seq/Target_based/ -fastqDir=/data/FAC/FBM/DEE/mrobinso/bgee_sensitive/FASTQ/scRNAseq/10X/ -queue=urblauna -account=mrobinso_bgee_sensitive -containerCmd="..." &
#

use strict;
use warnings;
use diagnostics;
use Getopt::Long;
use FindBin;
use lib "$FindBin::Bin/../../.."; # Get lib path for Utils.pm
use Utils;
use File::Path qw(make_path remove_tree);
use Time::Piece;
use Cwd qw(abs_path);

## Define arguments & their default value
my ($metadataFile, $fastqDir, $whitelistFolder, $queue, $account, $containerCmd) = ('', '', '', '', '', '');
my %opts = ('metadataFile=s'        => \$metadataFile,
            'fastqDir=s'            => \$fastqDir,
            'whitelistFolder=s'     => \$whitelistFolder,
            'queue=s'               => \$queue,
            'account=s'             => \$account,
            'containerCmd=s'        => \$containerCmd
           );


######################## Check arguments ########################
my $test_options = Getopt::Long::GetOptions(%opts);
if ( !$metadataFile || $fastqDir eq '' || $whitelistFolder eq '' || $queue eq '' ||
    $account eq '' || $containerCmd eq '') {
    print "\n\tInvalid or missing argument:
\t-metadataFile            path to the metadata_info_10X.txt file
\t-whitelistFolder         path to directory containing the zipped 10X whitelists
\t-fastqDir                parent directory containing all FASTQ files
\t-queue                   queue to use to run jobs on the cluster
\t-account                 account to use to run jobs on the cluster
\t-containerCmd            command loading the Bgee container
\n";
    exit 1;
}
-d $whitelistFolder or die "whitelist folder $whitelistFolder not found\n";
# the path is written in the sbatch files: make it absolute so that jobs do not depend on their working directory
$whitelistFolder = abs_path($whitelistFolder);

require("$FindBin::Bin/../../rna_seq_utils.pl");
require("$FindBin::Bin/../../target_base_utils.pl");

# Info of processed libraries coming from the pipeline
my $isTargetBased = 1;
my %processedLibraries = get_processed_libraries_info($metadataFile, $isTargetBased);

## create directory
my $jobPrefix = "rename_";
my $sbatchDir = "$fastqDir/${jobPrefix}sbatch";
my $clusterOutputDir = "$fastqDir/${jobPrefix}clusterOutput";
make_path("$sbatchDir");
make_path("$clusterOutputDir");

my $jobs_created = 0;
my %sbatchToRun = ();
foreach my $experimentId (keys %processedLibraries){
    foreach my $libraryId (keys %{$processedLibraries{$experimentId}}){
        my $speciesId = $processedLibraries{$experimentId}{$libraryId}{'speciesId'};
        my $libDirectory = "$fastqDir/$speciesId/$libraryId";
        foreach my $runId (keys %{$processedLibraries{$experimentId}{$libraryId}{'runIds'}}){
            my $fastqRunDir = "$libDirectory/$runId/FASTQ/";
            next if ! -e $fastqRunDir;
            my $jobName = "$jobPrefix$runId";
            my $sbatchTemplate = Utils::sbatch_template($queue, $account, 1,
              5, "$clusterOutputDir/$jobName.out", "$clusterOutputDir/$jobName.err", $jobName);
            $sbatchTemplate .=  "$containerCmd Rscript $FindBin::Bin/rename_fastq.R 'fastqPath=\"${fastqRunDir}\"' 'runId=\"$runId\"' 'renaming=\"fastqdump\"' 'whitelistFolder=\"$whitelistFolder\"' || exit 1;";
            $jobs_created++;
            ## create sbatch file and add its path to the hash of sbatch files
            my $sbatchFilePath = "$sbatchDir/$jobName.sbatch";
            $sbatchToRun{$experimentId}{$libraryId}{"runIds"}{$runId} = $sbatchFilePath;
            $sbatchToRun{$experimentId}{$libraryId}{'speciesId'} = $speciesId;
            open(FH, '>', $sbatchFilePath) or die $!;
            print FH $sbatchTemplate;
            close(FH);
        }
    }
}

print "created $jobs_created sbatch files.\n";
my $parallelJobs = 100;
# if jobs had to be run
if ($jobs_created > 0) {
    
    my $numberJobRun = 0;
    my $startTime = localtime->strftime('%Y-%m-%dT%H:%M:%S');

    my $jobsRunning = Utils::check_active_jobs_number_per_account_and_name($account, $jobPrefix);
    foreach my $experimentId (keys %sbatchToRun){
        foreach my $libraryId (keys %{$sbatchToRun{$experimentId}}){
            my $speciesId = $processedLibraries{$experimentId}{$libraryId}{'speciesId'};
            my $libDirectory = "$fastqDir/$speciesId/$libraryId";
            foreach my $runId (keys %{$sbatchToRun{$experimentId}{$libraryId}{"runIds"}}){
                $numberJobRun++;
                while ($jobsRunning >= $parallelJobs) {
                    sleep(15);
                    $jobsRunning = Utils::check_active_jobs_number_per_account_and_name($account, $jobPrefix);
                }
                system("sbatch ".$sbatchToRun{$experimentId}{$libraryId}{"runIds"}{$runId});
                $jobsRunning = Utils::check_active_jobs_number_per_account_and_name($account, $jobPrefix);
            }
        }
    }
    while ($jobsRunning > 0) {
        sleep(15);
        $jobsRunning = Utils::check_active_jobs_number_per_account_and_name($account, $jobPrefix);
    }

    print "all download jobs finished. Run $numberJobRun jobs.\n";

    my %jobs_status = Utils::count_status_finished_jobs($jobPrefix, $startTime);
    print $jobs_status{"completed"}." jobs completed, ".$jobs_status{"failed"}." jobs failed, ".$jobs_status{"out_of_memory"}." jobs failed with an out of memory issue and ".$jobs_status{"cancelled"}." jobs have been cancelled.\n";
}
