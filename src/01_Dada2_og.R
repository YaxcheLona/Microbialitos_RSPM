library(Rcpp)
library(dada2)
library(ggplot2)
library(gridExtra)

## 01_Preparing_files

#Load trim fastq files and list fastq_path content
fastq_path <- "data/"
list.files(fastq_path)


#Sort file names
Fs <- sort(list.files(fastq_path, pattern="R1_001.fastq"))
Rs <- sort(list.files(fastq_path, pattern="R2_001.fastq"))

# Extract sample names
sampleNames <- sapply(strsplit(Fs, "_L001"), `[`, 1)
sampleNames

plotQualityProfile(Fs[1:2])

plotQualityProfile(Rs[1:2])

# Add complete path to remove ambiguities errors
Fs <- file.path(fastq_path, Fs)
Rs <- file.path(fastq_path, Rs)

## 02_Check_quality

# Quality check plot with only the first fastq file
QC_F1_15 <- plotQualityProfile(Fs[1:15], aggregate = TRUE)
QC_R1_15 <- plotQualityProfile(Rs[1:15], aggregate = TRUE)
QCsFR1_15 <- grid.arrange(QC_F1_15, QC_R1_15, nrow = 1)

#save in png format
ggsave("results/plots/01.QualityProfile_1-15.png", QCsFR1_15, width = 7, height = 3)

## 03_Quality_control

#create directory for clean reads
filt_path <- file.path("results/03.dada2" , "01.filter_reads") 
if(!file_test("-d", filt_path)) 
  dir.create(filt_path)
filtFs <- file.path(filt_path, paste0(sampleNames, "_F_filt.fastq.gz"))
filtRs <- file.path(filt_path, paste0(sampleNames, "_R_filt.fastq.gz"))

# Filter versions

# V1 
out1 <- filterAndTrim(Fs, filtFs, Rs, filtRs,
                      truncLen=c(270,210),
                      maxN=0, maxEE=c(5,5), truncQ=2, rm.phix=TRUE,
                      compress=TRUE, multithread=TRUE) 
head(out1)

#Convert out1 into a frame
v1 <- as.data.frame(out1)

#Percentage function
calculate_percentage <- function(df, group_name) {
  df$percentage <- (df$reads.out / df$reads.in) * 100
  df$version <- group_name
  return(df)
}

#Get percentage
out1_with_percentage <- calculate_percentage(v1, 'v1:240-160')

#write table for out 
write.table(out1_with_percentage, file="results/03.dada2/Dada_clean_reads.tsv", quote=F, sep="\t",col.names=NA) # Table with the totals before and after cleaning

## 04_error_model

#De-replicate sequences
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)

#Generate Error model IMPORTANT
errF <- learnErrors(derepFs, multithread=TRUE, verbose = TRUE)
errR <- learnErrors(derepRs, multithread=TRUE, verbose=TRUE)

## 05_Get_ASV

## ASV´s inference
dadaFs <- dada(derepFs, err=errF, multithread=TRUE, pool = "pseudo", verbose=TRUE)
dadaRs <- dada(derepRs, err=errR, multithread=TRUE, pool = "pseudo", verbose = TRUE)

# Merge pairs
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, minOverlap = 8, verbose=TRUE)

# Create ASVs table 
seqtabAll <- makeSequenceTable(mergers)
table(nchar(getSequences(seqtabAll)))

# Remove chimeras
seqtab_nochim <- removeBimeraDenovo(seqtabAll, method="consensus", multithread=TRUE, verbose=TRUE)

dim(seqtab_nochim)
sum(seqtab_nochim)/sum(seqtabAll)

# create a new table with each ASV number and its representative sequence
PE.table_tsv_output <- seqtab_nochim
PE.table_tsv_output[PE.table_tsv_output==1]=0 # Don't consider those values that have a single observation per sample, make them 0 (sample singletons)
PE.table_tsv_output <- PE.table_tsv_output[,colSums(PE.table_tsv_output)>1] # filter singleton ASVs across the table

# Export sequences as in fasta format
uniquesToFasta(PE.table_tsv_output, fout="results/03.dada2/ASVs.fasta", ids=paste("ASV_",1:ncol(PE.table_tsv_output), sep=""))
nochim=PE.table_tsv_output
write.table(cbind("ASVs"=1:nrow(t(PE.table_tsv_output)),"rep_seq"=rownames(t(PE.table_tsv_output))), file="results/03.dada2/ASV_to_seqs-nochim.tsv", quote=F, sep="\t",row.names=FALSE)

# replace the rep_seq with an incremental ASV number
PE.table_tsv_output <- t(PE.table_tsv_output)
rownames(PE.table_tsv_output) <- paste0("ASV_",1:nrow(PE.table_tsv_output))

# and print the output ASV table
write.table(PE.table_tsv_output, file="results/03.dada2/ASV_to_seqs-nochim.tsv", quote=F, sep="\t",col.names=NA)

# evaluate the total table dimensions
dim(nochim)

table(nchar(getSequences(nochim))) 

###Track reads lost per step ###

# By using this, we can create a function to automate this for all samples in a set:
getN <- function(x) sum(getUniques(x)) # Where getUniques gets non-repeated sequences from a dada2 object or merger object (joined reads)
track <- cbind(out1, sapply(derepFs, getN), sapply(dadaFs, getN), sapply(dadaRs, getN), rowSums(seqtabAll), rowSums(nochim))
colnames(track) <- c("Raw", "Qual_filter", "Derep", "ASVs R1", "ASVs R2", "Merged", "nonchim")
rownames(track) <- sampleNames
write.table(track, "results/03.dada2/Seqs_lost_in_ASVs_processing.tsv", col.names=NA, sep="\t")
  