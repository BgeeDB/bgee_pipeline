#!/usr/bin/env perl

use strict;
use warnings;
use diagnostics;
use Parallel::ForkManager;
use Getopt::Long;
use FindBin;
use lib "$FindBin::Bin/..";
use Utils;


# -----------------------------------------------------------------------------
# Script: insert_raw_data_count.pl
# Created: Nov. 2026
#
# Description:
#   This script fills the table 'rawDataCount', that stores the counts of raw data displayed by
#   the web application: for each data type (in situ, bulk RNA-Seq, single-cell RNA-Seq), the number of
#   experiments, libraries (RNA-Seq only), assays, and processed expression values (column 'callCount'),
#   for each species and for all species together (NULL speciesId).
#
#   It must be run once all raw data are inserted, and run again each time raw data are inserted or deleted.
#
# Usage Example:
#   perl insert_raw_data_count.pl -bgee=<BGEECMD> -numberThreads=10
#
# Steps performed by the script:
#   1. Compute all the counts, except the number of processed expression values for RNA-Seq data. The counts
#      over all species are retrieved by their own queries. The numbers of experiments of the species must never
#      be summed, as an experiment can study several species.
#   2. Count the RNA-Seq processed expression values by batches of annotated samples, in parallel, so that each
#      row of rnaSeqLibraryAnnotatedSampleGeneResult is read only once. This is the only count over all species
#      obtained by a sum: a value belongs to one annotated sample, thus to one condition and one species.
#   3. Check the consistency of the counts.
#   4. Replace the content of 'rawDataCount' in one transaction, so that the table never contains partial counts.
#      The counts are computed first, rather than with an INSERT ... SELECT, that would lock the rows it reads.
#
# If anything fails, the content of the table is left unchanged.
# -----------------------------------------------------------------------------


###############################################################################
# Argument parsing and default values
###############################################################################

my $bgee_connector  = '';
my $debug           = 0;
my $number_threads  = 1;
my $samples_per_job = 100;

my %opts = (
    'bgee=s'          => \$bgee_connector,
    'numberThreads=i' => \$number_threads,
    'samplesPerJob=i' => \$samples_per_job,
    'debug'           => \$debug,
);

my $test_options = Getopt::Long::GetOptions(%opts);
if ( !$test_options || $bgee_connector eq '' ){
    print "\n\tInvalid or missing argument:
\te.g. $0  -bgee=\$(BGEECMD)
\t-bgee             Bgee connector string (required)
\t-numberThreads    Number of threads used to count the RNA-Seq processed expression values (default 1)
\t-samplesPerJob    Number of RNA-Seq annotated samples considered in each query (default 100)
\t-debug            Compute and print the counts, do not update the table rawDataCount
\n";
    exit 1;
}
if ( $number_threads < 1 || $samples_per_job < 1 ){
    die "Invalid argument numberThreads/samplesPerJob\n";
}

# Values of the column rawDataCount.dataType
my $IN_SITU    = 'in situ';
my $RNA_SEQ    = 'rna-seq';
my $SC_RNA_SEQ = 'single-cell RNA-Seq';
my @DATA_TYPES = ($IN_SITU, $RNA_SEQ, $SC_RNA_SEQ);

# Key used instead of a species ID for the counts over all species
my $ALL_SPECIES = 'all species';

$| = 1;

###############################################################################
# All counts, except the RNA-Seq processed expression values
###############################################################################

my $bgee = connect_db();

# Fail now rather than after having computed all the counts
if ( !$debug ){
    $bgee->selectrow_array('SELECT COUNT(*) FROM rawDataCount');
}

my @species_ids = @{ $bgee->selectcol_arrayref('SELECT speciesId FROM species ORDER BY speciesId') };
die "No species found in the database\n"  if ( !@species_ids );

# $counts{dataType}{speciesId or $ALL_SPECIES}{column of rawDataCount} = count
# All rows are initialized, so that the species with no data for a data type have counts of 0
my %counts = ();
for my $data_type ( @DATA_TYPES ){
    for my $species ( @species_ids, $ALL_SPECIES ){
        $counts{$data_type}{$species} = {
            'experimentCount' => 0,
            'libraryCount'    => $data_type eq $IN_SITU ? undef : 0,
            'assayCount'      => 0,
            'callCount'       => 0,
        };
    }
}

print "Counting RNA-Seq experiments, libraries and annotated samples...\n";
my $rna_seq_select = 'COUNT(DISTINCT t1.rnaSeqExperimentId), COUNT(DISTINCT t1.rnaSeqLibraryId), COUNT(*) '.
                     'FROM rnaSeqLibrary AS t1 '.
                     'INNER JOIN rnaSeqLibraryAnnotatedSample AS t2 ON t1.rnaSeqLibraryId = t2.rnaSeqLibraryId ';
my $rna_seq_counts = $bgee->selectall_arrayref(
    'SELECT t1.rnaSeqTechnologyIsSingleCell, t3.speciesId, '.$rna_seq_select.
    'INNER JOIN cond AS t3 ON t2.conditionId = t3.conditionId '.
    'GROUP BY t1.rnaSeqTechnologyIsSingleCell, t3.speciesId');
my $rna_seq_counts_all_species = $bgee->selectall_arrayref(
    'SELECT t1.rnaSeqTechnologyIsSingleCell, NULL, '.$rna_seq_select.
    'GROUP BY t1.rnaSeqTechnologyIsSingleCell');
for my $row ( @$rna_seq_counts, @$rna_seq_counts_all_species ){
    my ($is_single_cell, $species_id, $experiment_count, $library_count, $assay_count) = @$row;
    my $row_counts = get_counts(get_rna_seq_data_type($is_single_cell), $species_id);
    $row_counts->{'experimentCount'} = $experiment_count;
    $row_counts->{'libraryCount'}    = $library_count;
    $row_counts->{'assayCount'}      = $assay_count;
}

print "Counting in situ experiments, assays and processed expression values...\n";
my $in_situ_experiment_counts = $bgee->selectall_arrayref(
    'SELECT t1.speciesId, COUNT(DISTINCT t3.inSituExperimentId) '.
    'FROM cond AS t1 '.
    'INNER JOIN inSituSpot AS t2 ON t1.conditionId = t2.conditionId '.
    'INNER JOIN inSituEvidence AS t3 ON t2.inSituEvidenceId = t3.inSituEvidenceId '.
    'GROUP BY t1.speciesId');
my $in_situ_experiment_counts_all_species = $bgee->selectall_arrayref(
    'SELECT NULL, COUNT(DISTINCT inSituExperimentId) FROM inSituEvidence');
for my $row ( @$in_situ_experiment_counts, @$in_situ_experiment_counts_all_species ){
    my ($species_id, $experiment_count) = @$row;
    get_counts($IN_SITU, $species_id)->{'experimentCount'} = $experiment_count;
}
my $in_situ_select = 'COUNT(DISTINCT t1.inSituEvidenceId, t1.conditionId), COUNT(*) FROM inSituSpot AS t1 ';
my $in_situ_counts = $bgee->selectall_arrayref(
    'SELECT t2.speciesId, '.$in_situ_select.
    'INNER JOIN cond AS t2 ON t1.conditionId = t2.conditionId '.
    'GROUP BY t2.speciesId');
my $in_situ_counts_all_species = $bgee->selectall_arrayref('SELECT NULL, '.$in_situ_select);
for my $row ( @$in_situ_counts, @$in_situ_counts_all_species ){
    my ($species_id, $assay_count, $call_count) = @$row;
    my $row_counts = get_counts($IN_SITU, $species_id);
    $row_counts->{'assayCount'} = $assay_count;
    $row_counts->{'callCount'}  = $call_count;
}

###############################################################################
# RNA-Seq processed expression values
###############################################################################

print "Retrieving RNA-Seq annotated samples...\n";
my $samples = $bgee->selectall_arrayref(
    'SELECT t2.rnaSeqLibraryAnnotatedSampleId, t1.rnaSeqTechnologyIsSingleCell, t3.speciesId '.
    'FROM rnaSeqLibrary AS t1 '.
    'INNER JOIN rnaSeqLibraryAnnotatedSample AS t2 ON t1.rnaSeqLibraryId = t2.rnaSeqLibraryId '.
    'INNER JOIN cond AS t3 ON t2.conditionId = t3.conditionId '.
    'ORDER BY t2.rnaSeqLibraryAnnotatedSampleId');
# The connection is not shared with the child processes, and would be idle for too long
$bgee->disconnect;

my %samples_to_count = ();
for my $row ( @$samples ){
    my ($sample_id, $is_single_cell, $species_id) = @$row;
    push @{ $samples_to_count{get_rna_seq_data_type($is_single_cell)}{$species_id} }, $sample_id;
}

# Each job counts the values of some samples of one data type in one species
my @jobs = ();
for my $data_type ( $RNA_SEQ, $SC_RNA_SEQ ){
    for my $species_id ( @species_ids ){
        my @sample_ids = @{ $samples_to_count{$data_type}{$species_id} || [] };
        my $assay_count = $counts{$data_type}{$species_id}{'assayCount'};
        if ( scalar @sample_ids != $assay_count ){
            die 'Retrieved '.scalar(@sample_ids)." annotated samples instead of $assay_count ".
                "for $data_type in species $species_id, were raw data modified in the meantime?\n";
        }
        while ( my @job_sample_ids = splice(@sample_ids, 0, $samples_per_job) ){
            push @jobs, { 'dataType' => $data_type, 'speciesId' => $species_id, 'sampleIds' => \@job_sample_ids };
        }
    }
}

print 'Counting the RNA-Seq processed expression values of ', scalar(@$samples), ' annotated samples in ',
      scalar(@jobs), " jobs...\n";
my $done_jobs   = 0;
my $failed_jobs = 0;
my $pm = Parallel::ForkManager->new($number_threads);
$pm->run_on_finish( sub {
    my ($pid, $exit_code, $job_index, $exit_signal, $core_dump, $call_count_ref) = @_;
    my $job = $jobs[$job_index];
    if ( $exit_code != 0 || $exit_signal != 0 || !defined $call_count_ref ){
        warn "Job failed for $job->{'dataType'} in species $job->{'speciesId'}, ".
             "first annotated sample $job->{'sampleIds'}->[0]\n";
        $failed_jobs++;
        return;
    }
    $counts{$job->{'dataType'}}{$job->{'speciesId'}}{'callCount'} += $$call_count_ref;
    $done_jobs++;
    print "$done_jobs/", scalar(@jobs), " jobs done\n"  if ( $done_jobs % 100 == 0 );
});

for my $job_index ( 0..$#jobs ){
    # No need to go on, nothing will be inserted
    last  if ( $failed_jobs > 0 );

    # Forks and returns the pid for the child
    $pm->start($job_index) and next;
    my @sample_ids  = @{ $jobs[$job_index]->{'sampleIds'} };
    my $bgee_thread = connect_db();
    my ($call_count) = $bgee_thread->selectrow_array(
        'SELECT COUNT(*) FROM rnaSeqLibraryAnnotatedSampleGeneResult '.
        'WHERE rnaSeqLibraryAnnotatedSampleId IN ('.join(', ', ('?') x @sample_ids).')',
        undef, @sample_ids);
    $bgee_thread->disconnect;
    $pm->finish(0, \$call_count); # Terminates the child process
}
$pm->wait_all_children;

if ( $failed_jobs > 0 || $done_jobs != scalar @jobs ){
    die "$failed_jobs jobs failed, $done_jobs jobs done out of ".scalar(@jobs).
        ", the table rawDataCount was not modified\n";
}
for my $data_type ( $RNA_SEQ, $SC_RNA_SEQ ){
    $counts{$data_type}{$ALL_SPECIES}{'callCount'} = sum_over_species($data_type, 'callCount');
}

###############################################################################
# Checks and insertion
###############################################################################

# Each assay and each in situ processed expression value has one condition, thus one species:
# the counts of the species must add up to the count retrieved over all species.
for my $check ( [$IN_SITU, 'assayCount'], [$IN_SITU, 'callCount'],
                [$RNA_SEQ, 'assayCount'], [$SC_RNA_SEQ, 'assayCount'] ){
    my ($data_type, $column) = @$check;
    my $sum   = sum_over_species($data_type, $column);
    my $total = $counts{$data_type}{$ALL_SPECIES}{$column};
    if ( $sum != $total ){
        die "Inconsistent $column for $data_type: $sum when adding all species, $total over all species, ".
            "the table rawDataCount was not modified\n";
    }
}

my @columns = ('experimentCount', 'libraryCount', 'assayCount', 'callCount');
my @rows    = ();
for my $data_type ( @DATA_TYPES ){
    for my $species ( $ALL_SPECIES, @species_ids ){
        push @rows, [$species eq $ALL_SPECIES ? undef : $species, $data_type,
                     @{ $counts{$data_type}{$species} }{@columns}];
    }
}

print join("\t", 'speciesId', 'dataType', @columns), "\n";
for my $row ( @rows ){
    print join("\t", map { defined $_ ? $_ : 'NULL' } @$row), "\n";
}

if ( $debug ){
    print "[DEBUG] the table rawDataCount was not modified\n";
    exit 0;
}

$bgee = connect_db();
# Without the strict mode, MySQL stores another value instead of failing
# when a value is not valid for its column (e.g., an unknown data type)
$bgee->do("SET SESSION sql_mode = 'STRICT_ALL_TABLES'");
$bgee->{AutoCommit} = 0;
my $inserted = eval {
    # Not a TRUNCATE, that would commit the transaction
    $bgee->do('DELETE FROM rawDataCount');
    my $insert = $bgee->prepare('INSERT INTO rawDataCount (speciesId, dataType, '.join(', ', @columns).') '.
                                'VALUES (?, ?, ?, ?, ?, ?)');
    for my $row ( @rows ){
        $insert->execute(@$row);
    }
    $insert->finish;
    # The unique index of the table accepts several rows with a NULL speciesId for a same data type,
    # for instance if the script was run twice at the same time
    my ($row_count) = $bgee->selectrow_array('SELECT COUNT(*) FROM rawDataCount');
    if ( $row_count != scalar @rows ){
        die "$row_count rows in rawDataCount instead of ".scalar(@rows)."\n";
    }
    $bgee->commit;
    1;
};
if ( !$inserted ){
    my $error = $@;
    eval { $bgee->rollback };
    die "Could not insert the counts, the table rawDataCount was not modified: $error";
}
$bgee->disconnect;
print 'Done, ', scalar(@rows), " rows inserted in rawDataCount.\n";


###############################################################################
# Subroutines
###############################################################################

# Opens a connection for which any error makes the script fail
sub connect_db {
    my $dbh = Utils::connect_bgee_db($bgee_connector);
    $dbh->{RaiseError} = 1;
    return $dbh;
}

# Returns the data type corresponding to a value of rnaSeqLibrary.rnaSeqTechnologyIsSingleCell
sub get_rna_seq_data_type {
    my ($is_single_cell) = @_;
    return $is_single_cell ? $SC_RNA_SEQ : $RNA_SEQ;
}

# Returns the counts of a data type in a species, or over all species if the species ID is undefined
sub get_counts {
    my ($data_type, $species_id) = @_;
    my $species = defined $species_id ? $species_id : $ALL_SPECIES;
    if ( !exists $counts{$data_type}{$species} ){
        die "Species $species has $data_type data but is not in the table species\n";
    }
    return $counts{$data_type}{$species};
}

# Returns the sum over all species of a count. Must never be used for the number of experiments
sub sum_over_species {
    my ($data_type, $column) = @_;
    my $sum = 0;
    for my $species_id ( @species_ids ){
        $sum += $counts{$data_type}{$species_id}{$column};
    }
    return $sum;
}
