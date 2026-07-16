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
runNum=13
lfcShrink=F
pc=T

runName=paste0("/_",runNum,"_raptorSplinePrior_star_canonical_minAbund",minAbund,"_minSamples",minSamples,ifelse(pc,"_pc",""),ifelse(lfcShrink,"_lfcShrink","_noShrink"))

print(runName)

source(paste0(workDir,"/raptor_functions.R"))
col.palette1 <- c('grey20', 'firebrick', 'royalblue', 'forestgreen')


prefix=""
genomeVer<-"WS298"

dir.create(paste0(workDir,runName,"/plots"), recursive=T, showWarnings = FALSE)
dir.create(paste0(workDir,runName,"/tables/differential/rnaseq"), recursive=T, showWarnings = FALSE)

contrasts<-read.csv(paste0(workDir,"/contrasts.csv"),sep=",",header=T)

counts<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_counts.tsv"))
tpm<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_tpm.tsv"))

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

samplesheet<-read.csv(paste0(workDir,"/samplesheet.csv"), header=T, stringsAsFactors = T)

idx<-which(colnames(counts) %in% samplesheet$sample)
counts<-counts[,c(1,2,idx)]
tpm<-tpm[,c(1,2,idx)]

if(lfcShrink==TRUE){
  ylimits=c(-0.5,0.5)
} else {
  ylimits=c(-2,2)
}


# load reference
#list_refs(datapkg="wormRef")
ref <- RAPToR::prepare_refdata("Cel_larval", "wormRef", 600)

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
pdatOrder<-match(colnames(X),samplesheet$sample)
rnaseqData$pdat<-samplesheet[pdatOrder,]

str(rnaseqData$pdat)
rnaseqData$pdat$group<-factor(rnaseqData$pdat$group,levels=c("WN2","W1297","W1313","W1373"))
#rnaseqData$pdat$strain<-factor(rnaseqData$pdat$strain)
rnaseqData$pdat$replicate<-factor(rnaseqData$pdat$replicate)

summary(rnaseqData$pdat)

# estimate ages
#ageEstimate <- ae(rnaseqData$tpm, ref)
ageEstimate <- ae(rnaseqData$tpm, ref,prior=33,prior.params=10)

print(ageEstimate)
par(mfrow=c(1,1))

# plot ages
pdf(paste0(workDir,runName,"/plots/",prefix,"ages.pdf"),width=9,height=6)
plot(ageEstimate,group=rnaseqData$pdat$strain, main="Ages of samples by strain",
     xlab="Age (h)", cex=0.5, col=col.palette1[rnaseqData$pdat$replicate])
plot(ageEstimate,group=rnaseqData$pdat$group,main="Ages of samples by group",
     xlab="Age (h)", cex=0.5, col=col.palette1[rnaseqData$pdat$replicate])
plot(ageEstimate,group=rnaseqData$pdat$replicate, main="Ages of samples by replicate",
     xlab="Age (h)", cex=0.5, col=col.palette1[rnaseqData$pdat$group])
dev.off()

# plot full correlation
pdf(paste0(workDir,runName,"/plots/",prefix,"_full_age_correlations.pdf"),width=9,height=6)
par(mfrow=c(2,3))
plot_cor(ageEstimate,subset=1:6)
plot_cor(ageEstimate,subset=7:12)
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



## extract age range in data
ageRange<-range(ageEstimate$age.estimates[,1] + c(-1,1))

## try different degrees of freedom for splines to find optimal
dfs<-2:8
dfs_ssq<-find_df(ref,w=ageRange,dfs=dfs)
plot(dfs, dfs_ssq, type='b', xlab="Degrees of freedom", ylab="SSQ per sample")

# choose manually based on the previous plot
df_opti<-3

# find genes that intersect between ref and our data
g.filt <- RAPToR::format_to_ref(rnaseqData$count, refdata = ref$interpGE)$samp

# get normalised age estimates
idx<-match(rnaseqData$pdat$sample,row.names(ageEstimate$age.estimates))
rnaseqData$pdat$age<-ageEstimate$age.estimates[idx,1]
rnaseqData$pdat$ageZnorm<- (rnaseqData$pdat$age-mean(rnaseqData$pdat$age))/sd(rnaseqData$pdat$age)

# fit splines
DEref.shifts <- run_DESeq2_ref(X = g.filt, # sample counts
                               p = rnaseqData$pdat, # sample pdata
                               ae_values = rnaseqData$pdat$age, # age estimates
                               formula = ~group, # formula (age is added by the function)
                               ref = ref, # ref object
                               ns.df = df_opti, # df for spline fit
                               window.extend = 1) # reference window extension


c=3
for(c in 1:nrow(contrasts)){
  res <- results(DEref.shifts,contrast=c("group",contrasts$target[c],
                                         contrasts$reference[c]),alpha=0.05)
  if(lfcShrink){
    res <- lfcShrink(DEref.shifts,contrast=c("group",contrasts$target[c],
                                             contrasts$reference[c]),alpha=0.05,type="ashr")
  }
  summary(res)
  write.table(res, file=paste0(workDir,runName,"/tables/differential/rnaseq/",prefix,contrasts$id[c],"_study.deseq2.results.tsv"), sep="\t", quote=F)
}

# # Get results table from deseq output, managing NAs
# if(!is.null(coefname)){
#   res <- results(dds, name=coefname,alpha=0.05)
# } else {
#   res <- results(dds, contrast=contrastname, alpha=0.05)
# }
# # manage NAs
# res$padj[is.na(res$padj)] <- 1
# res$log2FoldChange[is.na(res$log2FoldChange)] <- 0
# return(res)
#
#
#
#
#
#
#
#
# ageEstimate
#
# rnaseqData$count <- rnaseqData$count[apply(rnaseqData$count, 1, max)>5, ]
#
# # use age instead of batch
# dd0 <- DESeqDataSetFromMatrix(countData = rnaseqData$count,
#                               colData = rnaseqData$pdat,
#                               design = ~ageZnorm+group)
# dd0<-DESeq(dd0)
#
#
# for(c in 1:nrow(contrasts)){
#   res <- results(dd0,contrast=c("group",contrasts$target[c],contrasts$reference[c]),alpha=0.05)
#   if(lfcShrink){
#   res <- lfcShrink(dd0,contrast=c("group",contrasts$target[c],contrasts$reference[c]),alpha=0.05,type="ashr")
#   }
#   summary(res)
#   write.table(res, file=paste0(workDir,runName,"/tables/differential/",prefix,contrasts$id[c],".deseq2.results.tsv"), sep="\t", quote=F)
# }
#
#
#
#
#
# vsd <- vst(dd0, blind=FALSE)
# p1<-plotPCA(vsd, intgroup=c("group"))
# p2<-plotPCA(vsd, intgroup=c("group"),pcsToUse=3:4)
# p3<-plotPCA(vsd, intgroup=c("group"),pcsToUse=5:6)
# p<-ggarrange(p1,p2,p3,nrow=3)
# ggsave(paste0(workDir,runName,"/plots/",prefix,"_PCA.pdf"),p,height=29, width=19, units="cm")
#

file.copy(from=paste0(workDir,"/raptor_deseq2_spline.R"),
          to=paste0(workDir,runName,"/raptor_deseq2_spline.R"),
          overwrite=TRUE)


devtools::session_info(to_file=paste0(workDir,runName,"/sessionInfo_raptor_deseq2.txt"))

runName
