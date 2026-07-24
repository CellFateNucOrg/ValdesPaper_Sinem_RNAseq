rm(list = ls())

library(RAPToR)
library(wormRef)
library(rtracklayer)
library(DESeq2)
library(splines)
library(GenomicRanges)
library(ggplot2)
library(dplyr)
library(BSgenome.Celegans.UCSC.ce11)
library(ggpubr)
library(plotly)
library(ggrepel)
library(rstatix)
library(PCAtools)


theme_set(
  theme_classic()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.title.y=ggtext::element_markdown(size=9),
          axis.title.x=ggtext::element_markdown(size=9),
          title=ggtext::element_markdown(size=9)
    )
)

serverPath="/Volumes/meister.data"
#serverPath="Z:/MeisterLab"
workDir=paste0(serverPath,"/jsemple/20260309_RNAseq_1297_1313_1373")
minAbund=5
minSamples=3
runNum=10
lfcShrink=T
pc=T
prior=c(33,10) # either mean and range of prior or NULL
moreN2=T
toRemove=c("W1297_1","N2_L3.0","N2_L3.1","N2_1","N2_2") #c("W1297_1","WN2_3") # vector of sample names to exclude or NULL


runName=paste0("/_",runNum,"_raptorAge",
               ifelse(is.null(prior),"","Prior"),
               "_star_canonical_minAbund",minAbund,
               "_minSamples",minSamples,
               ifelse(pc,"_pc",""),
               ifelse(lfcShrink,"_lfcShrink","_noShrink"),
               ifelse(moreN2,"_moreN2",""),
               ifelse(!is.null(toRemove),"_noOutliers",""))

prefix=""
genomeVer<-"WS298"

setwd(workDir)

source(paste0(workDir,"/raptor_functions.R"))
col.palette1 <- c('grey20', 'firebrick', 'royalblue', 'forestgreen')
#mapMethod="salmon"
#prefix=paste0(mapMethod,"_raptor_age_deseq2_pc_nomito_lfcShrink_")

contrasts<-read.csv(paste0(workDir,"/contrasts.csv"),sep=",",header=T)

counts<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_counts",ifelse(moreN2,"_moreN2",""),".tsv"))
tpm<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_tpm",ifelse(moreN2,"_moreN2",""),".tsv"))


gtf<-import(paste0(serverPath,"/publicData/genomes/",genomeVer,"/c_elegans.PRJNA13758.",genomeVer,".canonical_geneset.gtf"))
gtf <- gtf[gtf$type == "gene"]
mcols(gtf)<-mcols(gtf)[c("source","type","gene_id","gene_biotype","gene_name")]
gtf$source<-genomeVer
gtf<-sort(gtf)

if(pc){
  gtf<-gtf[gtf$gene_biotype=="protein_coding"]
  counts<-counts[counts$gene_id %in% gtf$gene_id,]
  tpm<-tpm[tpm$gene_id %in% gtf$gene_id,]
}

samplesheet<-read.csv(paste0(workDir,"/samplesheet",ifelse(moreN2,"_moreN2",""),".csv"), header=T, stringsAsFactors = F)

samplesheet<-samplesheet[!(samplesheet$sample %in% toRemove),]
head(samplesheet)

idx<-which(colnames(counts) %in% samplesheet$sample)
counts<-counts[,c(1,2,idx)]
tpm<-tpm[,c(1,2,idx)]


dir.create(paste0(workDir,runName,"/plots"), recursive=T, showWarnings = FALSE)
# use same directory structure as for nf-core pipelines
dir.create(paste0(workDir,runName,"/tables/differential/rnaseq"), recursive=T, showWarnings = FALSE)



# load reference
#list_refs(datapkg="wormRef")
ref <- prepare_refdata("Cel_larval", "wormRef", 600)


# create list object with rnaseq data
rnaseqData=list()

# get counts and tpm
counts<-counts[rowSums(counts[, c(-1,-2)]>minAbund)>minSamples,]
rnaseqData$count<-round(counts[, c(-1,-2)],0)
row.names(rnaseqData$count)<-counts$gene_id
colnames(rnaseqData$count)<-gsub("^X","",colnames(rnaseqData$count))

tpm<-tpm[tpm$gene_id %in% row.names(rnaseqData$count),]
rnaseqData$tpm<- tpm[, c(-1,-2)]
row.names(rnaseqData$tpm)<-tpm$gene_id
colnames(rnaseqData$tpm)<-gsub("^X","",colnames(rnaseqData$tpm))

# get phenotype data  (metadata) for samples
pdatOrder<-match(colnames(rnaseqData$tpm),samplesheet$sample)
rnaseqData$pdat<-samplesheet[pdatOrder,]

str(rnaseqData$pdat)
rnaseqData$pdat$group<-factor(rnaseqData$pdat$group,levels=c("WN2","W1297","W1313","W1373"))
#rnaseqData$pdat$strain<-factor(rnaseqData$pdat$strain)
rnaseqData$pdat$replicate<-factor(rnaseqData$pdat$replicate)

summary(rnaseqData$pdat)

# estimate ages
if(is.null(prior)){
  ageEstimate <- ae(rnaseqData$tpm, ref)
} else {
  ageEstimate <- ae(rnaseqData$tpm, ref,prior=prior[1],prior.params=prior[2])
}

print(ageEstimate)
par(mfrow=c(1,1))

# plot ages
pdf(paste0(workDir,runName,"/plots/",prefix,"ages.pdf"),width=9,height=6)
#plot(ageEstimate,group=rnaseqData$pdat$strain, main="Ages of samples by strain",
#     xlab="Age (h)", cex=0.5, col=col.palette1[rnaseqData$pdat$replicate])
plot(ageEstimate,group=rnaseqData$pdat$group,main="Ages of samples by group",
     xlab="Age (h)", cex=0.5, col=col.palette1[rnaseqData$pdat$replicate])
plot(ageEstimate,group=rnaseqData$pdat$replicate, main="Ages of samples by replicate",
     xlab="Age (h)", cex=0.5, col=col.palette1[rnaseqData$pdat$group])
dev.off()

# plot full correlation
pdf(paste0(workDir,runName,"/plots/",prefix,"_full_age_correlations.pdf"),width=9,height=6)
par(mfrow=c(2,3))
plot_cor(ageEstimate,subset=1:6)
plot_cor(ageEstimate,subset=7:length(unique(samplesheet$sample)))
#plot_cor(ageEstimate,subset=13:17)
dev.off()
par(mfrow=c(1,1))


## look at contribution development has to expression
rnaseqData_rc <- ref_compare(
  X = log1p(rnaseqData$tpm), # sample data, log(TPM+1)
  ref = ref, # ref object
  ae_obj = ageEstimate, # ae object
  group = rnaseqData$pdat$group # factor defining compared groups (wt/mut)
)

print(rnaseqData_rc)
plotList=list()
c=1
for(c in 1:nrow(contrasts)){
  rnaseqData_lfc<-get_logFC(rnaseqData_rc,l=contrasts$target[c],l0=contrasts$reference[c],
                    verbose=T)

  plotList[[contrasts$id[c]]]<-gg_logFC(rnaseqData_lfc, main = contrasts$id[c],
               xlab = contrasts$id[c], ylab = "Developmental log2FC")
}

p<-ggarrange(plotlist=plotList,ncol=3)
ggsave(paste0(workDir,runName,"/plots/",prefix,"_development_lfc.pdf"),p,height=10, width=29, units="cm")


## add Z normalised ages to metadata as age covariate
idx<-match(rnaseqData$pdat$sample,row.names(ageEstimate$age.estimates))
rnaseqData$pdat$age<-ageEstimate$age.estimates[idx,1]
rnaseqData$pdat$ageZnorm<- (rnaseqData$pdat$age-mean(rnaseqData$pdat$age))/sd(rnaseqData$pdat$age)

# make sure at least one sample has > 5 reads
#rnaseqData$count <- rnaseqData$count[apply(rnaseqData$count, 1, max)>5, ]

# use age instead of batch
dd0 <- DESeqDataSetFromMatrix(countData = rnaseqData$count,
                              colData = rnaseqData$pdat,
                              design = ~ageZnorm+group)
dd0<-DESeq(dd0)


for(c in 1:nrow(contrasts)){
  res <- results(dd0,contrast=c("group",contrasts$target[c],contrasts$reference[c]),alpha=0.05)
  if(lfcShrink){
    res <- lfcShrink(dd0,contrast=c("group",contrasts$target[c],contrasts$reference[c]),alpha=0.05,type="ashr")
  }
  summary(res)
  write.table(res, file=paste0(workDir,runName,"/tables/differential/rnaseq/",prefix,contrasts$id[c],"_study.deseq2.results.tsv"), sep="\t", quote=F)
}





vsd <- vst(dd0, blind=FALSE)
minipdat<-rnaseqData$pdat[,c("sample","ageZnorm","group")]
rownames(minipdat)<-minipdat$sample
vsdpca<-pca(assay(vsd),metadata=minipdat)
p1<-biplot(vsdpca,colby="group")
p1a<-screeplot(vsdpca)
p2<-biplot(vsdpca,x="PC3",y="PC4",colby="group")
p3<-biplot(vsdpca,x="PC5",y="PC6",colby="group")

p<-ggarrange(p1,p1a,p2,p3,nrow=2,ncol=2)
p
ggsave(paste0(workDir,runName,"/plots/",prefix,"_PCA.pdf"),p,height=25, width=25, units="cm")




file.copy(from=paste0(workDir,"/raptor_deseq2.R"),
          to=paste0(workDir,runName,"/raptor_deseq2.R"),
          overwrite=TRUE)

print(runName)
