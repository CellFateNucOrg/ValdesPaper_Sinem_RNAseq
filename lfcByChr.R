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


if(lfcShrink==TRUE){
  ylimits=c(-0.5,0.5)
} else {
  ylimits=c(-1,1)
}

## lfc by chromosome  -----
obsCounts<-data.frame(res) %>% group_by(group,seqnames) %>%
  summarise(count = n())
wilcoxt<-data.frame(res) %>% group_by(group) %>% wilcox_test(log2FoldChange~seqnames,ref.group="all") %>%
  adjust_pvalue(method="fdr") %>% p_format(new.col=T,accuracy=1e-32)

p1<-ggplot(res,aes(x=seqnames,y=log2FoldChange)) +
  #geom_violin(width=0.9)+
  geom_boxplot(outlier.shape=NA,notch=T,fill="grey90") +
  facet_wrap(~group, scales="free") +
  coord_cartesian(ylim=ylimits) +
  geom_hline(yintercept=0,linetype="dashed",color="grey40") +
  geom_text(data=obsCounts,aes(label=count,y=ylimits[1]*0.95),color="blue",angle=0,size=3) +
  stat_pvalue_manual(data=wilcoxt,label="p.adj.signif",y.position=ylimits[2]*0.95,
                     remove.bracket = T,angle=0,hide.ns=T) +
  ggtitle(paste0("Log2FoldChange for all genes"))+
  theme(legend.position = "none")
p1
ggsave(filename = paste0(workDir, runName, "/custom/plots/lfcByChr.pdf"),
       plot = p1, width = 11, height = 8, dpi = 300,bg="white")



## lfc by chromosome type  -----
obsCounts<-data.frame(res) %>% group_by(group,XvA) %>%
  summarise(count = n())
wilcoxt<-data.frame(res) %>% group_by(group) %>%
  wilcox_test(log2FoldChange~XvA,ref.group="Autosomal") %>%
  adjust_pvalue(method="fdr") %>% p_format(new.col=T,accuracy=1e-32)

p2<-ggplot(res,aes(x=XvA,y=log2FoldChange)) +
  #geom_violin(width=0.9)+
  geom_boxplot(outlier.shape=NA,notch=T,fill="grey90") +
  facet_wrap(~group, scales="free") +
  coord_cartesian(ylim=ylimits) +
  geom_hline(yintercept=0,linetype="dashed",color="grey40") +
  geom_text(data=obsCounts,aes(label=count,y=ylimits[1]*0.95),color="blue",angle=0,size=3) +
  stat_pvalue_manual(data=wilcoxt,label="p.adj.format",y.position=ylimits[2]*0.95,
                     remove.bracket = F,tip.length=0.001,angle=0,hide.ns=T) +
  ggtitle(paste0("Log2FoldChange for all genes"))+
  theme(legend.position = "none")
p2
ggsave(filename = paste0(workDir, runName, "/custom/plots/lfcByChrType.pdf"),
       plot = p2, width = 11, height = 8, dpi = 300,bg="white")



## barplot -----
ss<-res[res$upVdown!="ns",]
ss$upVdown<-factor(ss$upVdown, levels=c("up","down"))

obsCounts<-data.frame(ss) %>% group_by(group,seqnames,upVdown) %>%
  summarize(count = n())
obsCounts$y<-ifelse(obsCounts$upVdown=="up",0.95,0.05)
p3<-ggplot(ss,aes(x=seqnames,fill=upVdown)) +
  geom_bar(position="fill") +
  facet_wrap(~group) +
  geom_hline(yintercept=0.5,linetype="dashed",color="black") +
  geom_text(data=obsCounts,aes(label=count,y=y),color="black",angle=0, size=3) +
  ggtitle(paste0("Fraction of up/down significant genes (padj<",padjVal," |LFC|>",lfcVal,")"))+
  scale_fill_brewer(palette = "Accent")+
  theme(legend.position = "bottom")
p3
ggsave(filename = paste0(workDir, runName, "/custom/plots/countsByChr.pdf"),
       plot = p3, width = 11, height = 8, dpi = 300,bg="white")



#' Enhanced volcano plot highlighting X chr genes
#'
#' @param resLFC results object from DESeq2
#' @param lfcVal  threshold Log2 fold change for significance (default=0.5)
#' @param padj threshold adjust p value for significance (default=0.05)
#' @param addLegend Should legend be added (default: F)
#' @return Volcano plot object
#' @export
plotVolcanoXvA<-function(resLFC,lfcVal=0.5,padj=0.05, addLegend=F){
  resLFC<-resLFC[!is.na(resLFC$padj),]
  resByChr<-resLFC[order(resLFC$seqnames),]
  # create custom key-value pairs for 'low', 'chrX', 'autosome' expression by fold-change
  # set the base colour as 'black'
  keyvals <- rep('grey60', nrow(resByChr))
  # set the base name/label as 'NS'
  names(keyvals) <- rep('NS', nrow(resByChr))

  keyvals[which(resByChr$seqnames=="X")] <- 'red2'
  names(keyvals)[which(resByChr$seqnames=="X")] <- "chrX Sig. LFC>0.5"
  nonSigXchr<-which(resByChr$seqnames=="X" & (resByChr$padj>0.05 | abs(resByChr$log2FoldChange)<=0.5))
  keyvals[nonSigXchr]<-"#c3909b"
  names(keyvals)[nonSigXchr]<-"NS Xchr"

  # modify keyvals for variables with fold change < -2.5
  keyvals[which(resByChr$seqnames!="X")] <- 'royalblue'
  names(keyvals)[which(resByChr$seqnames!="X")] <-"Autosomal Sig. LFC>0.5"
  nonSigAchr<-which(resByChr$seqnames!="X" & (resByChr$padj>0.05 | abs(resByChr$log2FoldChange)<=0.5))
  keyvals[nonSigAchr]<-"#6b8ba4"
  names(keyvals)[nonSigAchr]<-"NS Autosomal"

  sigUpA<-sum(resByChr$padj<padjVal & resByChr$log2FoldChange>lfcVal & resByChr$seqnames!="X",na.rm=T)
  sigDownA<-sum(resByChr$padj<padjVal & resByChr$log2FoldChange< -lfcVal & resByChr$seqnames!="X",na.rm=T)
  sigUpX<-sum(resByChr$padj<padjVal & resByChr$log2FoldChange>lfcVal & resByChr$seqnames=="X",na.rm=T)
  sigDownX<-sum(resByChr$padj<padjVal & resByChr$log2FoldChange< -lfcVal & resByChr$seqnames=="X",na.rm=T)
  p<-EnhancedVolcano::EnhancedVolcano(resByChr,
                                      lab=rownames(resByChr),
                                      labSize=0.5,
                                      labCol="#11111100",
                                      x="log2FoldChange",y="padj",
                                      selectLab=rownames(resByChr)[12366],
                                      xlim=c(-6,6),
                                      ylim=c(0,20),
                                      title= unique(resLFC$group),
                                      titleLabSize = 10,
                                      subtitleLabSize = 8,
                                      subtitle=paste0(sum(!is.na(resLFC$padj)), ' tested genes.\nAutosmal: ',sigUpA, ' up, ',sigDownA,' down.\nChrX: ',sigUpX,' up ',sigDownX,' down.'),
                                      caption =NULL,
                                      captionLabSize = 0,
                                      pCutoff=padjVal,
                                      FCcutoff=lfcVal,
                                      xlab=bquote(~Log[2]~'FC'),
                                      ylab=bquote(~-Log[10]~adjusted~italic(P)),
                                      legendPosition ="bottom",#ifelse(addLegend,"left","right"),
                                      legendLabSize = ifelse(addLegend,8,0),#8,
                                      legendIconSize = ifelse(addLegend,1,0),#3.0,
                                      axisLabSize=8,
                                      colCustom=keyvals,
                                      colAlpha=0.5,
                                      pointSize = 0.5,
                                      gridlines.major = FALSE,
                                      gridlines.minor = FALSE)
  p<-p + theme(legend.box.spacing = unit(-3, "pt"),
            legend.margin = margin(t = 0))
  #plot.margin=margin(b=0)
  return(p)
}


volcanoList<-list()
for(g in levels(res$group)){
  volcanoList[[g]]<-plotVolcanoXvA(res[res$group==g,],lfcVal=0.5,padj=0.05, addLegend=T)
}

p4<-ggpubr::ggarrange(plotlist=volcanoList,nrow=1)
ggsave(filename = paste0(workDir, runName, "/custom/plots/volcanos.pdf"),
       plot = p4, width = 10, height = 5 , dpi = 300,bg="white")


p5<-ggpubr::ggarrange(ggpubr::ggarrange(p1,p3,p2,nrow=1,ncol=3,widths=c(0.7,0.47,0.36)),p4,nrow=2)
ggsave(filename = paste0(workDir, runName, "/custom/plots/combined.pdf"),
       plot = p5, width = 15, height = 10, dpi = 300,bg="white")

