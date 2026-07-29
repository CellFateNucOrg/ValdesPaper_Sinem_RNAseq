rm(list = ls())

library(GenomicRanges)
library(rtracklayer)
library(dplyr)
library(BSgenome.Celegans.UCSC.ce11)

options(width=1e4)

serverPath="/Volumes/meister.data"
#serverPath="X:"

workDir=paste0(serverPath,"/jsemple/20260309_RNAseq_1297_1313_1373")

N2=T

samplesheet<-read.csv(paste0(workDir,"/samplesheet",ifelse(N2,"_N2",""),".csv"), header=T, stringsAsFactors = F)

## gtf
genomeVer<-"WS298"
gtf<-import(paste0(serverPath,"/publicData/genomes/",genomeVer,"/c_elegans.PRJNA13758.",genomeVer,".canonical_geneset.gtf"))
gtf <- gtf[gtf$type == "gene" & gtf$gene_biotype=="protein_coding"]
mcols(gtf)<-mcols(gtf)[c("source","type","gene_id","gene_biotype","gene_name")]
gtf$source<-genomeVer
gtf<-sort(gtf)


## oscillating genes
osc<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Hendriks_2014.tsv"))
rising<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/rising_Hendriks_2014.tsv"))
osc1<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Meeuse_2020.tsv"))
osc2<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Latorre_2015.tsv"))

oscillating<-unique(c(osc1$wormbaseID,osc2$wormbaseID))

## params for filtering -----
pc<-T
noOsc<-T
noRise<-F
outliers<-NULL #<-c("W1297_1","N2_L3.0","N2_L3.1","N2_1","N2_2") #c("W1297_1","WN2_3") # list of outlier samples or NULL

suffix<-paste0(ifelse(pc,"_pc",""),
               ifelse(noOsc,"_noOsc",""),
               ifelse(noRise,"_noRise",""),
               ifelse(N2,"_N2",""),
               ifelse(is.null(outliers),"","_noOutliers"))

## gene_counts filtering ------
cnts<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_counts.tsv"))
dim(cnts)
if(N2){
  cnts1<-read.delim(paste0(serverPath,"/jsemple/20220119_RNAseq_N2_Bolaji/star_salmon/salmon.merged.gene_counts.tsv"))
  cnts<-left_join(cnts,cnts1)
  cnts1<-read.delim(paste0(serverPath,"/publicData/rnaseq/modEncode/N2_L3/star_salmon/salmon.merged.gene_counts.tsv"))
  cnts<-left_join(cnts,cnts1)
}
cnts<-cnts[,c(T,T,colnames(cnts)[-c(1,2)] %in% samplesheet$sample)]


genelength<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_lengths.tsv"))
if(N2){
  genelength1<-read.delim(paste0(serverPath,"/jsemple/20220119_RNAseq_N2_Bolaji/star_salmon/salmon.merged.gene_lengths.tsv"))
  genelength<-left_join(genelength,genelength1)
  genelength1<-read.delim(paste0(serverPath,"/publicData/rnaseq/modEncode/N2_L3/star_salmon/salmon.merged.gene_lengths.tsv"))
  genelength<-left_join(genelength,genelength1)
}
genelength<-genelength[,c(T,T,colnames(genelength)[-c(1,2)] %in% samplesheet$sample)]


genetpm<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_tpm.tsv"))
if(N2){
  genetpm1<-read.delim(paste0(serverPath,"/jsemple/20220119_RNAseq_N2_Bolaji/star_salmon/salmon.merged.gene_tpm.tsv"))
  genetpm<-left_join(genetpm,genetpm1)
  genetpm1<-read.delim(paste0(serverPath,"/publicData/rnaseq/modEncode/N2_L3/star_salmon/salmon.merged.gene_tpm.tsv"))
  genetpm<-left_join(genetpm,genetpm1)
  write.table(genetpm,paste0(workDir,"/star_salmon/salmon.merged.gene_tpm",ifelse(N2,"_N2",""),".tsv"),sep="\t",row.names=F,quote=F)
}


if(pc){
  cnts<-cnts[cnts$gene_id %in% gtf$gene_id,]
  genelength<-genelength[genelength$gene_id %in% gtf$gene_id,]
}
dim(cnts)

if(noOsc){
  cnts<-cnts[!(cnts$gene_id %in% oscillating),]
  genelength<-genelength[!(genelength$gene_id %in% oscillating),]
}
dim(cnts)

if(noRise){
  cnts<-cnts[!(cnts$gene_id %in% rising$wormbaseID),]
  genelength<-genelength[!(genelength$gene_id %in% rising$wormbaseID),]
}
dim(cnts)
dim(genelength)

if(!is.null(outliers)){
  idx<-colnames(cnts) %in% outliers
  cnts<-cnts[,!idx]
  idx<-colnames(genelength) %in% outliers
  genelength<-genelength[,!idx]
  idx<-samplesheet$sample %in% outliers
  samplesheet<-samplesheet[!idx,]
  write.table(samplesheet, paste0(workDir,"/samplesheet",ifelse(N2,"_N2",""),"_noOutliers.csv"), row.names=F, quote=F,
              sep=",")
}
dim(cnts)
dim(genelength)

write.table(cnts,paste0(workDir,"/star_salmon/salmon.merged.gene_counts",suffix,".tsv"),sep="\t",row.names=F,quote=F)

write.table(cnts,paste0(workDir,"/star_salmon/salmon.merged.gene_lengths",suffix,".tsv"),sep="\t",row.names=F,quote=F)


