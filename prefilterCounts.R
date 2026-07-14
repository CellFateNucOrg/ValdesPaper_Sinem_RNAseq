library(GenomicRanges)
library(rtracklayer)
library(dplyr)
library(BSgenome.Celegans.UCSC.ce11)

options(width=1e4)

serverPath="/Volumes/meister.data"
#serverPath="X:"

workDir=paste0(serverPath,"/jsemple/20260309_RNAseq_1297_1313_1373")



## gtf
genomeVer<-"WS298"
gtf<-import(paste0(serverPath,"/publicData/genomes/",genomeVer,"/c_elegans.PRJNA13758.",genomeVer,".canonical_geneset.gtf"))
gtf <- gtf[gtf$type == "gene" & gtf$gene_biotype=="protein_coding"]
mcols(gtf)<-mcols(gtf)[c("source","type","gene_id","gene_biotype","gene_name")]
gtf$source<-genomeVer
gtf<-sort(gtf)


## remove oscillating
osc<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Hendriks_2014.tsv"))
rising<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/rising_Hendriks_2014.tsv"))
osc1<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Meeuse_2020.tsv"))
osc2<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Latorre_2015.tsv"))

oscillating<-unique(c(osc$wormbaseID,osc1$wormbaseID,osc2$wormbaseID))

## params for filtering -----
pc<-T
noOsc<-T
noRise<-F

suffix<-paste0(ifelse(pc,"_pc",""),ifelse(noOsc,"_noOsc",""),ifelse(noRise,"_noRise",""))

## gene_counts filtering ------
cnts<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_counts.tsv"))
dim(cnts)
genelength<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_lengths.tsv"))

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

write.table(cnts,paste0(workDir,"/star_salmon/salmon.merged.gene_counts",suffix,".tsv"),sep="\t",row.names=F,quote=F)

write.table(cnts,paste0(workDir,"/star_salmon/salmon.merged.gene_lengths",suffix,".tsv"),sep="\t",row.names=F,quote=F)
