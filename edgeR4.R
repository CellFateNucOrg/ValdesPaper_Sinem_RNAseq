rm(list = ls())

library(edgeR)
library(rtracklayer)
library(GenomicRanges)
library(ggplot2)
library(dplyr)
library(BSgenome.Celegans.UCSC.ce11)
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
runNum=3
lfcShrink=F
pc=T
noOsc<-T
N2<-F

toRemove=NULL

runName=paste0("/_",runNum,"_edgeR_star_canonical_minAbund",minAbund,"_minSamples",minSamples,ifelse(pc,"_pc",""),ifelse(noOsc,"_noOsc",""),ifelse(lfcShrink,"_lfcShrink","_noShrink"),ifelse(N2,"_N2",""))

prefix=""
genomeVer<-"WS298"

setwd(workDir)

contrasts<-read.csv(paste0(workDir,"/contrasts",ifelse(N2,"_N2",""),".csv"),sep=",",header=T)

counts<-read.delim(paste0(workDir,"/star_salmon/salmon.merged.gene_counts.tsv"))

# gene metadata
gtf<-import(paste0(serverPath,"/publicData/genomes/",genomeVer,"/c_elegans.PRJNA13758.",genomeVer,".canonical_geneset.gtf"))
gtf <- gtf[gtf$type == "gene"]
mcols(gtf)<-mcols(gtf)[c("source","type","gene_id","gene_biotype","gene_name")]
gtf$source<-genomeVer
gtf<-sort(gtf)

## oscillating genes
osc<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Hendriks_2014.tsv"))
osc1<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Meeuse_2020.tsv"))
osc2<-read.delim(paste0(serverPath,"/publicData/various/oscillatingGenes/oscillating_Latorre_2015.tsv"))

#oscillating<-unique(c(osc$wormbaseID,osc1$wormbaseID,osc2$wormbaseID))
oscillating<-unique(c(osc1$wormbaseID,osc2$wormbaseID))

# filter genes
if(pc){
  gtf<-gtf[gtf$gene_biotype=="protein_coding"]
  counts<-counts[counts$gene_id %in% gtf$gene_id,]
}
dim(counts)

if(noOsc){
  counts<-counts[!(counts$gene_id %in% oscillating),]
}
dim(counts)

counts<-counts[rowSums(counts[, c(-1,-2)]>minAbund)>minSamples,]
dim(counts)

samplesheet<-read.csv(paste0(workDir,"/samplesheet",ifelse(N2,"_N2",""),".csv"), header=T, stringsAsFactors = T)
samplesheet<-samplesheet[!(samplesheet$sample %in% toRemove),]
head(samplesheet)

dir.create(paste0(workDir,runName,"/plots"), recursive=T, showWarnings = FALSE)
# use same directory structure as for nf-core pipelines
dir.create(paste0(workDir,runName,"/tables/differential/rnaseq"), recursive=T, showWarnings = FALSE)


cnts<-round(counts[, c(-1,-2)],0)
rownames(cnts)<-counts$gene_id
cnts<-cnts[,colnames(cnts)%in% samplesheet$sample]


pdatOrder<-match(colnames(cnts),samplesheet$sample)
pdat<-samplesheet[na.omit(pdatOrder),]
pdat$group<-factor(pdat$group, levels=unique(samplesheet$group))

##
y <- DGEList(counts=cnts,group=pdat$group)
keep <- filterByExpr(y)
y <- y[keep,,keep.lib.sizes=FALSE]
y <- normLibSizes(y)

### two equivalent ways to get correct contrasts
design <- model.matrix(~replicate+group,data=pdat) # make a standard design vs 1 control level (N2)
C<-limma::makeContrasts(W1313vsW1297=groupW1313,
                         W1373vsW1297=groupW1373, levels=colnames(design))
contrastNames=colnames(C)
fit <- glmQLFit(y,design)
#i=1
for (i in 1:length(contrastNames)){
  qlf <- glmQLFTest(fit,contrast=C[1:nrow(C),contrastNames[i]])
  res<-qlf$table
  # change collumn names and add adjusted pvalues
  colnames(res)<-gsub("logFC","log2FoldChange",colnames(res))
  res$padj<-p.adjust(res$PValue, method="BH")
  write.table(res, file=paste0(workDir,runName,"/tables/differential/rnaseq/",prefix,contrastNames[i],"_study.deseq2.results.tsv"), sep="\t", quote=F)
  #topTags(qlf)
}



#PCA plot
vst<-DESeq2::vst(y$counts)
metadata<-as.matrix(pdat[,colnames(pdat)[c(-2,-3,-4)]])
row.names(metadata)<-pdat$sample
pcaobj<-pca(vst,metadata=metadata)
pdf(file=paste0(workDir,runName,"/plots/",prefix,"pcaPlots.pdf"),
    height=8,width=8)
print(screeplot(pcaobj))
print(biplot(pcaobj,colby="group",title="By group"))
print(biplot(pcaobj,colby="replicate",title="By replicate"))
print(pairsplot(pcaobj,colby="group"))
dev.off()

print(runName)

