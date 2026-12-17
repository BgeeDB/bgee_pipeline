## SFonsecaCosta, October 2020
## Alessandro Brandulas Cammarata, February 2026

## This script is used make the calls of present and absent genes per library/cell-type
## population using pValue theoretical.
## This means: sum the UMI that belongs to the same cell-type population, normalize CPM and then
## call present and absent genes based on the pValue_theoretical cut-off.

## NOTE: Since Bgee 15.1 do not filter anymore library/cell population that have more than 50 cells
## per library/cell-type pop and pass the bimodality test.

## Starting from Bgee 15.2 this script process one library. It is an other script that manages all libraries
## by creating jobs on a slurm cluster. Each job correspond to one library

## Usage:
## R CMD BATCH --no-save --no-restore '--args experimentId="expID" libraryId="libraryId" speciesId="speciesId" speciesName="speciesName" celltypeFolder="celltypeFolder" pValueCutoff="pValueCutoff" callsOutputFolder="callsOutputFolder"' calls_one_library.R calls_one_library.Rout
## experimentId             --> ID of the experiment
## libraryId                --> ID of the library
## speciesId                --> NCBI taxon ID of the species (e.g 9606)
## speciesName              --> species name (e.g Homo sapiens)
## barcodeAnnotationFolder  --> folder containing the barcode to celltype annotation files
## celltypeFolder           --> Folder containing celltype quantification for that library
## pValueCutoff             --> desired pValue cutoff to call present genes
## callsOutputFolder        --> Folder where we should save the results

## libraries used
library(Biostrings)
library(dplyr)
library(stringr)
library(ggplot2)
library(gridExtra)
library(ggExtra)

## reading arguments
cmd_args = commandArgs(TRUE);
print(cmd_args)
if( length(cmd_args) == 0 ){
  stop("no arguments provided\n")
} else {
  for( i in 1:length(cmd_args) ){
    eval(parse(text=cmd_args[i]))
  }
}

## checking if all necessary arguments were passed....
command_arg <- c("experimentId", "libraryId", "speciesId", "speciesName", "barcodeAnnotationFolder",
  "celltypeFolder", "pValueCutoff", "callsOutputFolder")
for (c_arg in command_arg) {
  if (!exists(c_arg)) {
    stop(paste(c_arg,"command line argument not provided\n"))
  }
}

speciesName <- gsub(pattern = "_", replacement = " ", x = speciesName)
##########################################################################################################################################################

## Sum the UMI of all barcodes and then compute the CPM normalization
sumUMICellPop <- function(rawCountFile) {
  cellPop <- read.table(rawCountFile, header = TRUE, sep = "\t")
  # sum counts for all barcodes.
  ## it is possible to have only one barcode per celltype. It is then not possible to
  ## use the function rowSums.
  ## In that case the sumUMI should be the value of the number of UMI for the only
  ## available column.
  ##TODO find a most elegant way to detect number of barcode per celltype
  ##     maybe check the file barcode to UMI and count from that file.
  if (ncol(cellPop) == 6) {
    cellPop$sumUMI <- cellPop[ ,2]
  } else {
    numeric_barcodes <- as.data.frame(lapply(cellPop[ ,2:(length(cellPop)-4)], as.numeric))
    cellPop$sumUMI <- rowSums(numeric_barcodes)
  }
  if (sum(cellPop$sumUMI) == 0) {
    stop("No UMI counts found for library ", libraryId, " for raw count file ", rawCountFile, ". No calls will be generated for that library.")
  }
  cellPop$CPM <- cellPop$sumUMI / sum(cellPop$sumUMI) * 1e6
  ## export cell pop info table
  cellPop <- data.frame(cellPop$gene_id, cellPop$sumUMI, cellPop$CPM, cellPop$type,
                        cellPop$biotype)
  colnames(cellPop) <- c("gene_id", "sumUMI", "CPM", "type", "biotype")
  #intergenic have an associated type defined as NA. Update it to be "intergenic"
  cellPop <- cellPop %>%  mutate(type = if_else(is.na(type), "intergenic", type))
  # reorder per genic and then intergenic
  #XXX Is it really necessary? No side effect during insertion?
  cellPopGenic <- data.frame(dplyr::filter(cellPop, type == "genic"))
  cellPopGenic <- cellPopGenic[order(cellPopGenic$gene_id),]
  cellPopRefIntergenic <- data.frame(dplyr::filter(cellPop, type == "intergenic"))
  cellPopRefIntergenic <- cellPopRefIntergenic[order(cellPopRefIntergenic$gene_id),]
  cellPopFinal <- rbind(cellPopGenic, cellPopRefIntergenic)
  return(cellPopFinal)
}

## function to calculate pValue from the theoretical data
theoretical_pValue <- function(counts){
  ## select intergenic regions
  selected_intergenic <- dplyr::filter(counts, type == "intergenic")
  if(nrow(selected_intergenic) == 0) {
    stop("No intergenic regions found. No calls will be generated for this library.")
  }
  ## select intergenic values with CPM > 0 (because we will use log2 scale)
  selectedRefIntergenic <- dplyr::filter(counts, CPM > 0 & type == "intergenic")
  ## select genic and ref. intergenic region from the library with CPM > 0. The intergenic regions get a pValue
  ## only to compute the percentage of intergenic regions called present (see cutoff_info). Without it,
  ## all intergenic regions are absent and this percentage is always 0
  selected_count <- dplyr::filter(counts, CPM > 0)
  if(sum(selected_count$type == "genic") == 0) {
    stop("No genic regions with CPM values > 0. No calls will be generated for this library. How can one or several cell(s) be associated to a celltype with no reads mapped to the transcriptome????")
  }
  ## calculate the ratio of reference intergenic that receive reads
  ratio_intergenic_overzero <- sum(selected_intergenic$CPM > 0) / nrow(selected_intergenic)
  # Edge-case: If no intergenic regions receive reads, all genes with at least 1 count have pValue 0
  if (nrow(selectedRefIntergenic) == 0) {
    warning("No intergenic regions with CPM values > 0; setting pValue = 0 and zScore = NA for expressed genes")
    selected_count$zScore <- NA
    selected_count$pValue <- 0
    #manage pValues and zScore for genic regions with CPM > 0
    regions <- merge(counts, selected_count[, c("gene_id", "zScore", "pValue")], 
                                by = "gene_id", all.x=TRUE)
    # manage pValues and zScore for all regions with CPM = 0
    regions$pValue[is.na(regions$pValue)] <- 1
    return(list(regions = regions, meanRefIntergenic = NA, sdRefIntergenic = NA))
  }
  # Remove outlier intergenic regions
  Q1 <- quantile(log2(selectedRefIntergenic$CPM), 0.25)
  Q3 <- quantile(log2(selectedRefIntergenic$CPM), 0.75)
  IQR <- Q3 - Q1
  selectedRefIntergenic <- selectedRefIntergenic[log2(selectedRefIntergenic$CPM) >= (Q1 - 1.5 * IQR) & log2(selectedRefIntergenic$CPM) <= (Q3 + 1.5 * IQR),]
  
  # Edge-case: All intergenic regions were removed as outliers. Should never happen... just in case
  if (nrow(selectedRefIntergenic) == 0) {
    warning("All intergenic regions were filtered as outliers; setting pValue = 0 and zScore = NA for expressed genes")
    selected_count$zScore <- NA
    selected_count$pValue <- 0
    #manage pValues and zScore for genic regions with CPM > 0
    regions <- merge(counts, selected_count[, c("gene_id", "zScore", "pValue")], 
                                by = "gene_id", all.x=TRUE)
    # manage pValues and zScore for all regions with CPM = 0
    regions$pValue[is.na(regions$pValue)] <- 1
    return(list(regions = regions, meanRefIntergenic = NA, sdRefIntergenic = NA))
  }
  
  # Calculate intergenic regions mean and standard deviation
  intergenic_mean <- mean(log2(selectedRefIntergenic$CPM))
  intergenic_sd <- sd(log2(selectedRefIntergenic$CPM))
  
  # Edge-case: All intergenic regions have the same value (most likely 1 count)
  if (is.na(intergenic_sd) || intergenic_sd == 0) {
    intergenic_value <- unique(selectedRefIntergenic$CPM)
    warning(paste0("All intergenic regions have the same CPM value (", intergenic_value, "); assigning heuristic p-values"))
    selected_count$zScore <- NA
    selected_count$pValue <- ifelse(
      selected_count$CPM > intergenic_value, 0,
      ifelse(selected_count$CPM == intergenic_value, ratio_intergenic_overzero, 1)
    )
  } else {
    ## calculate z-score for each gene_id using the reference intergenic 
    selected_count$zScore <- (log2(selected_count$CPM) - intergenic_mean) / intergenic_sd
    ## calculate p-values for each gene_id
    selected_count$pValue <- ratio_intergenic_overzero * pnorm(selected_count$zScore, lower.tail = FALSE)
  }
  
  # Merge genes CPM values with zScores and pValues
  regions <- merge(counts, selected_count[, c("gene_id", "zScore", "pValue")], 
                   by = "gene_id", all.x=TRUE)
  regions$pValue[is.na(regions$pValue)] <- 1
  
  return(list(regions = regions, meanRefIntergenic = 2^(intergenic_mean), sdRefIntergenic = 2^(intergenic_sd)))
}

cutoff_info <- function(library_id, cellTypeId, cellTypeFreeTextAnnotation, counts, pValueCutoff,
    meanRefIntergenic, sdRefIntergenic){
  ## collect stats using pValue_cutoff
  genic_region_present <- nrow(dplyr::filter(counts, type == "genic" & calls_pValue == "present"))
  proportion_genic_present <- (nrow(dplyr::filter(counts, type == "genic" &
    calls_pValue == "present"))/nrow(dplyr::filter(counts, type == "genic")))*100
  coding_region_present  <- nrow(dplyr::filter(counts, biotype == "protein_coding" &
    calls_pValue == "present"))
  proportion_coding_present <- (nrow(dplyr::filter(counts, biotype == "protein_coding" &
    calls_pValue == "present"))/nrow(dplyr::filter(counts, biotype == "protein_coding")))*100
  intergenic_region_present <- nrow(dplyr::filter(counts, type == "intergenic" &
    calls_pValue == "present"))
  proportion_intergenic_present <- (nrow(dplyr::filter(counts, type == "intergenic" &
    calls_pValue == "present"))/nrow(dplyr::filter(counts, type == "intergenic")))*100
  
  ## Handle edge case where no genic regions are present
  present_genic_cpm <- counts$CPM[counts$type == "genic" & counts$calls_pValue == "present"]
  CPM_Threshold <- ifelse(length(present_genic_cpm) > 0, min(present_genic_cpm), Inf)
  ## Export cutoff_info_file
  collectInfo <- c(library_id, cellTypeId, cellTypeFreeTextAnnotation, CPM_Threshold, sum(counts$type == "genic"),
    genic_region_present,proportion_genic_present, sum(counts$biotype %in% "protein_coding"),
    coding_region_present,proportion_coding_present, sum(counts$type %in% "intergenic"),
    intergenic_region_present,proportion_intergenic_present, pValueCutoff,
    meanRefIntergenic, sdRefIntergenic)
  names(collectInfo) <- c("libraryId", "cellTypeId", "cellTypeFreeTextAnnotation", "CPM_Threshold", "Genic",
                          "Genic_region_present","Proportion_genic_present",
                          "Protein_coding","Coding_region_present","Proportion_coding_present",
                          "Intergenic","Intergenic_region_present","Proportion_intergenic_present",
                          "pValue_cutoff", "meanRefIntergenic", "sdRefIntergenic")
  return(collectInfo)
}


## export the plot
plotData <- function(libraryId, internalClusterId, cellTypeId, cellTypeFreeTextAnnotation, counts,
    CPM_threshold){
  ## export distribution
  dens <- density(log2(counts$CPM+1e-6), na.rm=T)
  dens_genic <- density(log2(counts$CPM[counts$type == "genic"]+1e-6), na.rm=T)
  dens_genic$y <- dens_genic$y * nrow(dplyr::filter(counts, type == "genic")) / length(counts$CPM)
  dens_coding <- density(log2(counts$CPM[counts$biotype == "protein_coding"]+1e-6), na.rm=T)
  dens_coding$y <- dens_coding$y * nrow(dplyr::filter(counts, biotype == "protein_coding")) /
    length(counts$CPM)
  refIntergenic <- dplyr::filter(counts, type == "intergenic")
  dens_Refintergenic <- density(log2(refIntergenic$CPM+1e-6), na.rm=T)
  dens_Refintergenic$y <- dens_Refintergenic$y * nrow(refIntergenic) / length(counts$CPM)
  pdf(file.path(libraryOutputFolder, paste0("Distribution_", libraryId, "_",internalClusterId,
                                            ".pdf")), width=10, height=6) 
  par(mfrow=c(1,2))
  plot(dens, lwd=2, main=paste0(libraryId), xlab="Log2(CPM)")
  mtext(paste0(cellTypeId," and ", cellTypeFreeTextAnnotation))
  lines(dens_genic,col="red", lwd=2)
  lines(dens_coding,col="indianred", lwd=2)
  lines(dens_Refintergenic,col="cyan", lwd=2)
  abline(v=CPM_threshold, col="gray", lty=2, lwd=2)
  legend("topright", legend = c("All", "Genic" ,"PC", "RefInt", "cutoff"),
         col=c("black", "red", "indianred", "cyan", "gray"),lty=c(1,1,1,1,2),
         lwd=2, bty = "n")
  
  ## export frequency of pValue for all genic region
  genicRegion <- as.numeric(counts$pValue[counts$type == "genic"])
  hist(na.omit(genicRegion), main=paste0(libraryId), xlab="pValue", xlim=c(0,1))
  mtext(paste0("Genic region_",cellTypeId,"_", cellTypeFreeTextAnnotation))
  abline(v=pValueCutoff, col="red", lwd=2)
  dev.off()
}

stop_quietly <- function() {
  opt <- options(show.error.messages = FALSE)
  on.exit(options(opt))
  stop()
}

##################### Main part of the script ##########################

libraryOutputFolder <- file.path(callsOutputFolder, libraryId)
libStatsFile <- file.path(libraryOutputFolder, paste0(libraryId,"_stats.tsv"))

if (file.exists(libStatsFile)) {
  message("calls directory for library ", libraryId, " already processed.")
  stop_quietly()
}

## collect all cell population files that belongs to the library
rawCountFiles <- list.files(path = file.path(celltypeFolder, libraryId), pattern = "^Raw_Counts_", full.names = TRUE)
if (length(rawCountFiles) > 0 ) {
  if (!dir.exists(libraryOutputFolder)) {
    dir.create(libraryOutputFolder, recursive = TRUE)
  }
} else {
  message("no celltype raw count file for library ", libraryId, ". No calls will be generated for that library")
  stop_quietly()
}

# load barcode annotation file to be able to retrieve the cell-type ID and the free-text cell-type annotation
#TODO: celltype ID and freetext annotation should be provided somewhere else (e.g in a file created during the cell-type quantification step)
barcodeAnnotations <- read.table(file.path(barcodeAnnotationFolder, paste0("scRNASeq_barcode_", experimentId, ".tsv")),
  header = TRUE, sep = "\t", quote = "\"")
collectSamplesStats <- c()

for (rawCountFile in rawCountFiles) {
  internalClusterId <- str_remove(basename(rawCountFile), "Raw_Counts_")
  internalClusterId <- str_remove(internalClusterId, ".tsv")
  cellTypeId <- unique(as.character(barcodeAnnotations$cellTypeId[barcodeAnnotations$library == libraryId &
    barcodeAnnotations$internal_cluster_id == internalClusterId]))
  cellTypeFreeTextAnnotation <- unique(as.character(barcodeAnnotations$cell_type[barcodeAnnotations$library == libraryId &
    barcodeAnnotations$internal_cluster_id == internalClusterId]))
  if (length(cellTypeFreeTextAnnotation) != 1 || length(cellTypeId) != 1) {
    stop("More than one celltype ID or free-text celltype annotation for the internal cluster ID ", internalClusterId)
  }
  
  message("Process internal cluster ID ", internalClusterId, " with celltype ID ", cellTypeId,
    " and celltype free-text annotation ", cellTypeFreeTextAnnotation)
  ## collect the sumUMI + normalization for the target cellPop
  cellPop_normalized <- sumUMICellPop(rawCountFile = rawCountFile)

  ## calculate pValue of presence/absence of expression
  calculatePvalues <- theoretical_pValue(counts = cellPop_normalized)
  allData <- calculatePvalues$regions
  allData$calls_pValue <- ifelse(allData$pValue <=
    as.numeric(pValueCutoff), "present", "absent" )
  #TODO Actually, why bother reordering??
  #What a creepy reordering.
  #genicRegion <- dplyr::filter(allData, type=="genic")
  #genicRegion <- genicRegion[order(genicRegion$gene_id),]
  #finalData <- rbind(genicRegion, dplyr::filter(allData, type == "intergenic"))
  #finalData$cellTypeName <- cellName
  finalData <- allData[order(allData$type, allData$gene_id), ]
  finalData$cellTypeId <- cellTypeId
  finalData$cellTypeFreeText <- cellTypeFreeTextAnnotation
  
  ## collect just genic region and re-calculate CPM
  finalData_genic <- dplyr::filter(finalData, type == "genic")
  # already checked that sumUMI is not 0, but just in case the code above is updated...
  if (sum(finalData_genic$sumUMI) == 0) {
    stop("No UMI counts found for genic regions for library ", libraryId, " for raw count file ", rawCountFile, ". No calls will be generated for that library.")
  }
  finalData_genic$CPM <- finalData_genic$sumUMI / sum(finalData_genic$sumUMI) * 1e6
  
  ## Export cutoff information file + new files with calls
  cutoff_info_file <- cutoff_info(libraryId, cellTypeId = cellTypeId,
    cellTypeFreeTextAnnotation = cellTypeFreeTextAnnotation, counts = finalData,
    pValueCutoff = as.numeric(pValueCutoff), meanRefIntergenic = calculatePvalues$meanRefIntergenic,
    sdRefIntergenic = calculatePvalues$sdRefIntergenic)
  CPM_threshold <- log2(as.numeric(cutoff_info_file["CPM_Threshold"]))
  
  ## export data
  ## for some libraries it is not possible to create the plot. Use a try/catch to be able
  ## to generate the plot for all possible libraries
  ##TODO: check why it is not possible to generate the plot
  tryCatch(
    expr = {
      plotData(libraryId = libraryId, internalClusterId = internalClusterId, cellTypeId = cellTypeId,
        cellTypeFreeTextAnnotation = cellTypeFreeTextAnnotation, counts = finalData,
        CPM_threshold = CPM_threshold)
      },
      error = function(e) {
        warning("did not manage to create plot for library ", libraryId)
      }
  )
  
  write.table(finalData,file = file.path(libraryOutputFolder, paste0("Calls_cellPop_",libraryId,
    "_",internalClusterId,"_genic+intergenic.tsv")),quote=FALSE, sep = "\t", col.names=TRUE,
    row.names=FALSE)
  write.table(finalData_genic,file = file.path(libraryOutputFolder, paste0("Calls_cellPop_",
    libraryId, "_",internalClusterId,"_genic.tsv")),quote=FALSE, sep = "\t", col.names=TRUE,
    row.names=FALSE)
  write.table(t(t(cutoff_info_file)),file = file.path(libraryOutputFolder,
    paste0("cutoff_info_file_",libraryId, "_",internalClusterId,".tsv")),quote=FALSE, sep = "\t",
  col.names=FALSE, row.names=TRUE)
  
  ## add this to big data frame with all samples information
  this_sample <- as.data.frame(t(cutoff_info_file), stringsAsFactors=F)
  this_sample$species  <- speciesId
  this_sample$organism <- speciesName
  collectSamplesStats <- rbind(collectSamplesStats, this_sample)
}

## export info stats of all libraries/cell-population
if (length(collectSamplesStats) > 0) {
  colnames(collectSamplesStats) <- c("libraryId","cellTypeId","cellTypeFreeTextAnnotation","CPM_Threshold","Genic","Genic_region_present",
    "Proportion_genic_present","Protein_coding","Coding_region_present","Proportion_coding_present","Intergenic",
    "Intergenic_region_present","Proportion_intergenic_present",
    "pValue_cutoff","meanRefIntergenic","sdRefIntergenic","species","organism")
  
  write.table(collectSamplesStats, file = libStatsFile, col.names = TRUE, row.names = FALSE,
    quote = TRUE, sep = "\t")
} else {
  stop("No sample statistics collected for library ", libraryId)
}

