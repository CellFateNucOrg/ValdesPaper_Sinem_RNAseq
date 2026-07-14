# Plotting significant gene number and LFC by chromosome, chromosome region (arm/center),
# volcano plots and heatmaps

library(GenomicRanges)
library(rtracklayer)
library(ggplot2)
library(dplyr)
library(BSgenome.Celegans.UCSC.ce11)
library(ggpubr)
library(plotly)
library(ggrepel)
library(rstatix)
library(htmlwidgets)
library(RColorBrewer)
library(ComplexHeatmap)


theme_set(
  theme_classic()+
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.title.y=ggtext::element_markdown(size=9),
          axis.title.x=ggtext::element_markdown(size=9),
          title=ggtext::element_markdown(size=9)
    )
)

options(width=1e4)

serverPath="/Volumes/meister.data"
#serverPath="X:"

workDir=paste0(serverPath,"/jsemple/20260309_RNAseq_1297_1313_1373")
runName="/_7_da_star_canonical_minAbund5_minSamples3_noShrink_pc_noOsc_noRise"

contrasts<-read.csv(paste0(workDir,"/contrasts.csv"),sep=",",header=T)
prefix=""

setwd(workDir)

dir.create(paste0(workDir,runName,"/custom/plots"), showWarnings = FALSE, recursive = TRUE)

res<-readRDS(paste0(workDir,runName,"/custom/rds/.results_annotated.RDS"))
res
#res$seqnames<-paste0("chr",res$seqnames)

res<-res[res$seqnames!="MtDNA",]
res<-res[res$gene_biotype=="protein_coding",]
table(res$seqnames)
table(res$gene_biotype)


## Up down by chromosome  -----
lfcVal=0
padjVal=0.05


dir.create(paste0(workDir, runName, "/custom/plots/"), showWarnings = FALSE, recursive = TRUE)

res<-res[!is.na(res$padj),]

#res<-res[res$padj<padjVal & abs(res$log2FoldChange)>lfcVal,]
obsCounts<-data.frame(res) %>% group_by(group,seqnames) %>%
  summarise(count = n())
wilcoxt<-data.frame(res) %>% group_by(group) %>% wilcox_test(log2FoldChange~seqnames,ref.group="all") %>%
  adjust_pvalue(method="fdr") %>% p_format(new.col=T,accuracy=1e-32)
ylimits<-c(-2,2)
p<-ggplot(res,aes(x=seqnames,y=log2FoldChange,fill=seqnames)) +
  #geom_violin(width=0.9)+
  geom_boxplot(outlier.shape=NA,notch=T) +
  facet_wrap(~group, scales="free") +
  coord_cartesian(ylim=ylimits) +
  geom_hline(yintercept=0,linetype="dashed",color="grey40") +
  scale_fill_brewer(palette="Blues")+
  geom_text(data=obsCounts,aes(label=count,y=ylimits[1]*0.95),color="blue",angle=0,size=3) +
  stat_pvalue_manual(data=wilcoxt,label="p.adj.signif",y.position=ylimits[2]*0.95,
                     remove.bracket = T,angle=0,hide.ns=T) +
  ggtitle(paste0("Log2FoldChange for all genes"))+
  theme(legend.position = "none")
p
ggsave(filename = paste0(workDir, runName, "/custom/plots/lfcByChr.pdf"),
       plot = p, width = 11, height = 8, dpi = 300,bg="white")


## barplot -----
res$upVdown<-NA
res$upVdown[res$log2FoldChange>lfcVal & res$padj<padjVal]<-"up"
res$upVdown[res$log2FoldChange<lfcVal & res$padj<padjVal]<-"down"
ss<-res[!is.na(res$upVdown),]
ss$upVdown<-factor(ss$upVdown, levels=c("up","down"))

obsCounts<-data.frame(ss) %>% group_by(group,seqnames,upVdown) %>%
  summarize(count = n())
obsCounts$y<-ifelse(obsCounts$upVdown=="up",0.95,0.05)
p<-ggplot(ss,aes(x=seqnames,fill=upVdown)) +
  geom_bar(position="fill") +
  facet_wrap(~group) +
  geom_hline(yintercept=0.5,linetype="dashed",color="black") +
  geom_text(data=obsCounts,aes(label=count,y=y),color="black",angle=0, size=3) +
  ggtitle(paste0("Fraction of up/down significant genes (padj<",padjVal," |LFC|>",lfcVal,")"))+
  scale_fill_brewer(palette = "Accent")
p
ggsave(filename = paste0(workDir, runName, "/custom/plots/countsByChr.pdf"),
       plot = p, width = 11, height = 8, dpi = 300,bg="white")




