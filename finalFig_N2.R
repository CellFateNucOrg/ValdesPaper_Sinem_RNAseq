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

options(width=1e4)

serverPath="/Volumes/meister.data"
#serverPath="X:"

workDir=paste0(serverPath,"/sinem/sequencing/20260309_RNAseq_1297_1313_1373")
runName="/_5_da_star_canonical_minAbund10_minSamples8_noShrink_pc_noOsc_N2"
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
res$group<-factor(res$group,levels=c("W1297vN2_2022","W1297vN2_2025","W1297vN2_modEnc","W1297vsN2"),
       labels=c("N2_2022","N2_2025","N2_modEnc","All_N2"))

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


format_scipval <- function(p, digits = 1) {
  exponent <- floor(log10(p))
  mantissa <- round(p / 10^exponent, digits)
  paste0(mantissa, " x 10e", exponent)
}

ylimits=c(-2,2)


## lfc by chromosome type  -----
obsCounts<-data.frame(res) |> group_by(group,XvA) |>
  summarise(count = n())
obsCounts
wilcoxt<-data.frame(res) |> group_by(group) |>
  wilcox_test(log2FoldChange~XvA,ref.group="Autosomal") |>
  adjust_pvalue(method="fdr") |> p_format(new.col=T,accuracy=1e-32) |>
  mutate(scipval = format_scipval(p.adj))
wilcoxt


p1<-ggplot(res,aes(x=XvA,y=log2FoldChange,fill=group)) +
  #geom_violin(width=0.9)+
  geom_boxplot(outlier.shape=NA,notch=T) +
  facet_wrap(~group, scales="free") +
  coord_cartesian(ylim=ylimits) +
  geom_hline(yintercept=0,linetype="dashed",color="grey40") +
  geom_text(data=obsCounts,aes(label=count,y=ylimits[1]*0.95),color="blue",angle=0,size=3) +
  stat_pvalue_manual(data=wilcoxt,label="scipval",y.position=ylimits[2]*0.90,
                     remove.bracket = F,tip.length=0.001,angle=0,hide.ns=T,size=3) +
  scale_fill_manual(values=c("lightblue","pink","lightgreen","grey90"))+
  #ggtitle(paste0("Log2FoldChange for all genes"))+
  ylab("Log<sub>2</sub>( PMW1297 / N2 )") +
  theme(legend.position = "none", axis.title.x=element_blank())
p1
ggsave(filename = paste0(workDir, runName, "/custom/plots/W1297vsN2_lfcByChrType.pdf"),
       plot = p1, width = 3, height = 5, dpi = 300,bg="white")


## pca -----
samplesheet<-read.csv(paste0(workDir,"/samplesheet",ifelse(N2,"_N2",""),".csv"), header=T, stringsAsFactors = F)
pdat<-samplesheet[,-c(2:4)]
pdat$lane<-NULL
pdat<-pdat[!duplicated(pdat),]
rownames(pdat)<-pdat$sample
pdat$batch<-gsub("W1297","PMW1297",pdat$batch)
vsd<-read.delim(paste0(workDir,runName,"/tables/processed_abundance/rnaseq/all.vst.tsv"))

vsdpca<-pca(vsd[,-1],metadata=pdat)
p2<-biplot(vsdpca,colby="batch",colLegendTitle = NULL,
           colkey=c(N2_2022="lightblue",N2_2025="pink",
                    N2_modEnc="lightgreen",PMW1297="purple"),
           legendPosition = "bottom",legendLabSize=8,
           legendTitleSize=10,legendIconSize=3,
           axisLabSize = 10)
p2<-p2 + theme(panel.grid.major = element_blank(),
               panel.grid.minor = element_blank(),
               legend.margin = margin(0, 0, 0, 0),      # margin around the whole legend box
               legend.box.margin = margin(-10, -10, -10, -10),  # pulls legend closer to plot
               legend.spacing = unit(0, "pt"),           # spacing between multiple legends
               legend.key.spacing = unit(3, "pt"),        # spacing between legend keys (ggplot2 3.5+)
               #plot.margin = margin(5, 5, 10, 5),   # trims outer plot margins
               plot.title = element_blank(),        # in case biplot() set an empty title
               plot.subtitle = element_blank(),
               plot.caption = element_blank()
)
p2

ggsave(filename = paste0(workDir, runName, "/custom/plots/W1297vsN2_pca.pdf"),
       plot = p2, width = 6, height = 6, dpi = 300,bg="white")


p3<-ggpubr::ggarrange(p2,p1,nrow=1,widths=c(0.65,0.45),labels=c("A. ","B. "))
ggsave(filename = paste0(workDir, runName, "/custom/plots/W1297vsN2_pca_boxplot.pdf"),
       plot = p3, width = 7, height = 4, dpi = 300,bg="white")

write.csv(vsdpca$rotated, paste0(workDir, runName, "/custom/txt/W1297vsN2_pca_rotations.csv"))
