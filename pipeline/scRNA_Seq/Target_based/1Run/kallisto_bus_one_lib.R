## SFonsecaCosta, 20 Sep 2019
## Modified May 2020

## This script is used to run Kallisto bus in one library

## Usage:
## R CMD BATCH --no-save --no-restore '--args metadata_file="metadata_info_10X.txt" libraryId="libraryId" speciesId="speciesId" fastqDir="fastqDir" gtfDir="gtfDir" scRNASeqInfoFile="scRNASeqInfoFile" kallisto_bus_results="folder_save_Results_from_kallisto_bus"' kallisto_bus_one_lib.R kallisto_bus_one_lib.Rout
## libraryId            --> ID of the library to process
## speciesId            --> ensembl ID of the species for which the library corresponds to
## fastqDir             --> Folder where all the libraries are located after download (the libaries are 
##                          organized by: species_ID/library_ID)
## gtfDir               --> Folder where is placed the informative files as transcriptomes index + gtf_all
## scRNASeqInfoFile     --> Path to the scRNA_Seq_info_TargetBased file
## kallisto_bus_results --> Path where should be saved the kallisto bus results
## number_threads	--> number of threads used by kallisto

## libraries used
library(stringr)
library(dplyr)

## reading arguments
cmd_args = commandArgs(TRUE);
print(cmd_args)
if( length(cmd_args) == 0 ){ stop("no arguments provided\n") } else {
  for( i in 1:length(cmd_args) ){
    eval(parse(text=cmd_args[i]))
  }
}

## checking if all necessary arguments were passed.
command_arg <- c("libraryId","speciesId", "fastqDir", "gtfDir", "scRNASeqInfoFile", "kallisto_bus_results", "number_threads")
for( c_arg in command_arg ){
  if( !exists(c_arg) ){
    stop( paste(c_arg,"command line argument not provided\n") )
  }
}

##########################################################################################################################################################
## first merge information from the metadata (like: reads information and SRR) and annotation file (from Bgee)
scRNASeqInfo <- read.table(scRNASeqInfoFile, sep = "\t", header = TRUE, quote = "\"")

species <- unique(as.character(scRNASeqInfo$scientific_name[scRNASeqInfo$libraryId == libraryId]))
message("Species:", species)
## collect species info
speciesName <- gsub(" ", "_", species)
transcriptomeIndexFiles <- list.files(gtfDir, pattern = paste0("^", speciesName, ".*transcriptome.*\\.idx$"))

#TODO: transcriptome index can potentially be compressed with xz.

if (! file.exists(file.path(kallisto_bus_results, libraryId))) {
  dir.create(file.path(kallisto_bus_results, libraryId))
}

## verify if library exist
if (file.exists(file.path(fastqDir, speciesId, libraryId))) {
  already_processed_file <- file.path(kallisto_bus_results, libraryId, "Done_kallisto_bus.txt");
  ## verify if kallisto_bus was already executed for the library
  if (file.exists(already_processed_file)){
    message("Kallisto was already executed for this library ",libraryId,"\n")
  } else {
    ## collect info about whitelist
    protocol <- unique(as.character(scRNASeqInfo$protocol[scRNASeqInfo$libraryId == libraryId]))
    whiteLInfo <- sub(pattern = "10X Genomics ", replacement = "", x = protocol)

    message("The whitelist used is:", whiteLInfo)

    ## verify if exist FASTQ (with or without recursive folder) or SRR folder with fastq.gz files for the library
    fastqLibDir <- file.path(fastqDir, speciesId, libraryId, "FASTQ")

    ## create directory for bus_output for each library
    busOutput <- file.path(kallisto_bus_results, libraryId)
    if (!dir.exists(busOutput)){
      dir.create(busOutput, recursive=TRUE)
    }
    detectFastqPath <- file.path(fastqDir, speciesId, libraryId)
    readBarcodes <- list.files(path=detectFastqPath, pattern = "*_R1.fastq.gz$", recursive = TRUE,
      full.names = TRUE, include.dirs = FALSE)
    readSeq <- list.files(path = detectFastqPath, pattern = "*_R2.fastq.gz$", recursive = TRUE,
      full.names = TRUE, include.dirs = FALSE)
    print(readBarcodes)
    print(readSeq)
    if (is.null(readBarcodes) || is.null(readSeq)) {
      stop("no fastq.gz files found for R1 and/or R2 at ", detectFastqPath)
    }
    ## collect all fastq.gz files
    filesKallisto <- rbind(readBarcodes, readSeq)
    filesKallisto <- toString(filesKallisto)
    filesKallisto <- gsub(",", " " ,filesKallisto)
    message("Files to pass to Kallisto: ")
    message(filesKallisto)
    
    # select index depending on cell compartment used (cell or single nucléus)
    transcriptomeIndexFile <- transcriptomeIndexFiles[grep(pattern = "\\.transcriptome_ref_intergenic.idx", x = transcriptomeIndexFiles)]
    if (unique(as.character(scRNASeqInfo$RNAseqTags[scRNASeqInfo$libraryId == libraryId])) == "Sn-scRNA-seq") {
      transcriptomeIndexFile <- transcriptomeIndexFiles[grep(pattern = "single_nucleus_transcriptome.idx$",
        x = transcriptomeIndexFiles)]
    }
    if (is.null(transcriptomeIndexFile)) {
      stop("no transcriptome index file found. please check that the index exists and that it is not compressed")
    }
    message("Will use transcriptome index ", transcriptomeIndexFile)
    # --unstranded: count a read whatever its orientation compared to the transcript. The transcriptome is generated
    # with gtf_to_fasta (TopHat), which does not reverse complement the transcripts of the minus strand: they are
    # stored as the + strand of the genome. Without a strand option, kallisto >= 0.48 uses --fr-stranded for the 10x
    # technologies (only reads with the same orientation as the transcript are kept), and so discards most reads of
    # the genes on the minus strand
    # TODO Bgee 17: --unstranded was chosen for the corrective release 16.1 because it does not require rebuilding the
    # indexes. Potential limitations to test:
    #  - a read of genes overlapping on opposite strands matches both genes. bustools count --em (EM: algorithm sharing
    #    such ambiguous UMIs between genes) shares them only between genes having an unambiguous UMI in the same
    #    cell, otherwise the UMI is discarded. Compare the counts of these genes with a stranded run;
    #  - reads antisense to a gene are counted for this gene.
    # Possible modifications:
    #  - reverse complement the transcripts of the minus strand generated by gtf_to_fasta (the strand is the last
    #    character of the 2nd field of the header), in RNA_Seq/1Run/slurm_index_creation.pl and, for the nascent
    #    transcripts, in slurm_single_nucleus_index.pl, or replace gtf_to_fasta by gffread. Then use --fr-stranded for
    #    3' libraries and --rf-stranded for 5' libraries (in 10X 5', read 2 is antisense to the transcript);
    #  - decide the orientation of the intergenic regions: prepare_GTF.R gives them the strand of their gene, so in
    #    stranded mode the downstream regions would count the reads extending past the 3' end of their gene.
    message("kallisto bus -i ",file.path(gtfDir, transcriptomeIndexFile), " -o ", paste0(busOutput), " -x ", paste0("10x", whiteLInfo), " --unstranded -t ", paste0(number_threads), " ", paste0(filesKallisto))
    #RUN Kallisto bus
    system(sprintf('kallisto bus -i %s -o %s -x %s --unstranded -t %s %s', file.path(gtfDir, transcriptomeIndexFile), paste0(busOutput), paste0("10x", whiteLInfo), number_threads, paste0(filesKallisto)), intern = TRUE)

    ## control kallisto was run properly by checking presence of the run_info.json file
    if (file.exists(file.path(kallisto_bus_results, libraryId, "run_info.json"))) {
      file.create(already_processed_file)
    } else {
      stop("error while running kallisto")
    }
  }
} else {
  message("Library not present in the folder ", file.path(fastqDir, libraryId), " to run Kallisto bus!")
}
