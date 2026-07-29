# Plotting significant gene number and LFC by chromosome, chromosome region (arm/center),
# volcano plots and heatmaps
rm(list = ls())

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
library(EnhancedVolcano)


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
runName="/_1_da_star_canonical_minAbund5_minSamples3_noShrink_pc_noOsc"
prefix=""

lfcShrink=grepl("_lfcShrink",runName)
N2=grepl("_N2",runName)

setwd(workDir)
dir.create(paste0(workDir,runName,"/custom/plots"), showWarnings = FALSE, recursive = TRUE)

contrasts<-read.csv(paste0(workDir,"/contrasts",
                           ifelse(N2,"_N2",""),".csv"),sep=",",header=T)

res<-readRDS(paste0(workDir,runName,"/custom/rds/.results_annotated.RDS"))
table(res$group)
#res$seqnames<-paste0("chr",res$seqnames)

res<-res[res$seqnames!="MtDNA",]
res<-res[res$gene_biotype=="protein_coding",]
table(res$seqnames,res$group)
table(res$gene_biotype,res$group)


lfcVal=0
padjVal=0.05

res$upVdown<-"ns"
res$upVdown[res$log2FoldChange>lfcVal & res$padj<padjVal]<-"up"
res$upVdown[res$log2FoldChange<lfcVal & res$padj<padjVal]<-"down"
res$upVdown<-factor(res$upVdown, levels=c("ns","up","down"))
table(res$upVdown,res$group)


res$XvA<-"Autosomal"
res$XvA[res$seqnames=="X"]<-"ChrX"
res$XvA<-factor(res$XvA)
table(res$XvA,res$group)

res<-res[!is.na(res$padj),]

superscript_num <- function(n) {
  # map of normal characters to unicode superscript equivalents
  superscript_map <- c(
    "0" = "\u2070", "1" = "\u00B9", "2" = "\u00B2", "3" = "\u00B3",
    "4" = "\u2074", "5" = "\u2075", "6" = "\u2076", "7" = "\u2077",
    "8" = "\u2078", "9" = "\u2079", "-" = "\u207B"
  )
  chars <- strsplit(as.character(n), "")[[1]]
  paste0(superscript_map[chars], collapse = "")
}


format_scipval <- function(p, digits = 1) {
  exponent <- floor(log10(p))
  mantissa <- round(p / 10^exponent, digits)
  paste0(mantissa, " x 10e", exponent)
}

ylimits=c(-0.8,0.8)


ss<-res[res$group=="W1373vsW1297",]
## lfc by chromosome type  -----
obsCounts<-data.frame(ss) %>% group_by(XvA) %>%
  summarise(count = n())
wilcoxt<-data.frame(ss) %>%
  wilcox_test(log2FoldChange~XvA,ref.group="Autosomal") %>%
  adjust_pvalue(method="fdr") %>% p_format(new.col=T,accuracy=1e-32) |>
  mutate(scipval = format_scipval(p.adj))
wilcoxt


p1<-ggplot(ss,aes(x=XvA,y=log2FoldChange)) +
  #geom_violin(width=0.9)+
  geom_boxplot(outlier.shape=NA,notch=T,fill="grey90") +
  coord_cartesian(ylim=ylimits) +
  geom_hline(yintercept=0,linetype="dashed",color="grey40") +
  geom_text(data=obsCounts,aes(label=count,y=ylimits[1]*0.95),color="blue",angle=0,size=2) +
  stat_pvalue_manual(data=wilcoxt,label="scipval",y.position=ylimits[2]*0.95,
                     remove.bracket = F,tip.length=0.001,angle=0,hide.ns=T) +
  #ggtitle(paste0("Log2FoldChange for all genes"))+
  ylab("Log<sub>2</sub>FC") +
  theme(legend.position = "none", axis.title.x=element_blank())
p1
ggsave(filename = paste0(workDir, runName, "/custom/plots/W1373vsW1297_lfcByChrType.pdf"),
       plot = p1, width = 2, height = 4, dpi = 300,bg="white")

# ylimits=c(-2,2)
# p2<-ggplot(ss,aes(x=XvA,y=log2FoldChange)) +
#   geom_violin(width=0.9,fill="grey90")+
#   geom_boxplot(outlier.shape=NA,notch=T,fill="white",width=0.4) +
#   coord_cartesian(ylim=ylimits) +
#   geom_hline(yintercept=0,linetype="dashed",color="grey40") +
#   geom_text(data=obsCounts,aes(label=count,y=ylimits[1]*0.95),color="blue",angle=0,size=2) +
#   stat_pvalue_manual(data=wilcoxt,label="scipval",y.position=ylimits[2]*0.95,
#                      remove.bracket = F,tip.length=0.001,angle=0,hide.ns=T) +
#   #ggtitle(paste0("Log2FoldChange for all genes"))+
#   ylab("Log<sub>2</sub>FC") +
#   theme(legend.position = "none", axis.title.x=element_blank())
# p2
# ggsave(filename = paste0(workDir, runName, "/custom/plots/W1373vsW1297_lfcByChrType_violin.pdf"),
#        plot = p1, width = 2, height = 4, dpi = 300,bg="white")
