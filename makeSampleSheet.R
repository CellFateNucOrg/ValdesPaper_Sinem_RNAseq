library(GenomicRanges)
library(rtracklayer)
library(BSgenome.Celegans.UCSC.ce11)
library(stringr)
library(dplyr)

workDir<-"/Volumes/meister.data/jsemple/20260309_RNAseq_1297_1313_1373"
setwd(workDir)
dir.create(workDir,showWarnings=F, recursive=T)

# download metadata from ENA PRJEB102446
fqlist<-read.delim(paste0(workDir,"/fastqlist.txt"),header=F)

fqlist$sample<-fqlist$V1 |> str_split_i("/",7)

fqlist$strain<-fqlist$sample |> str_split_i("_",1)
fqlist$replicate<-fqlist$sample |> str_split_i("_",2)
fqlist$lane<-fqlist$V1 |> basename() |> str_split_i("_",5)

idx1=seq(1,nrow(fqlist),2)
if(fqlist$sample[idx1]==fqlist$sample[idx1+1]) {
  ss<-data.frame(sample=fqlist$sample[idx1],
               fastq_1=fqlist$V1[idx1],
               fastq_2=fqlist$V1[idx1+1],
               strandedness="auto",
               group=fqlist$strain[idx1],
               replicate=paste0("rep",fqlist$replicate[idx1]),
               lane=fqlist$lane[idx1])
}


write.csv(ss,paste0(workDir,"/samplesheet.csv"),row.names=F,
           quote=F)


# wPM1297 dpy-27(ubs81[mStayGold]) III;bqSi225[pBN34(unc-119(+) Pemr-1::emr-1::mcherry)] IV;sdc-3(ubs52[C-term Halotag]) V
# wPM1313 dpy-27(ubs81[mStayGold]) III; sdc-3(ubs52[C-term Halotag] ubs90[1503-1524 deletion]) V
# wPM1373 dpy-27(ubs81[mStayGold] ubs105[E454K, K475E, K479E] ubs109[E909A, K913A]) III; bqSi225[pBN34(unc-119(+) Pemr-1::emr-1::mcherry)] IV sdc-3(ubs52[C-term Halotag]) V

contrasts<-data.frame(id=c("W1297vsN2","W1313vsW1297","W1373vsW1297"),
                      variable="group",
                      reference=c("WN2","W1297","W1297"),
                      target=c("W1297","W1313","W1373"),
                      blocking="replicate")

write.table(contrasts,file="./contrasts.csv",sep=",",row.names=F, quote=F)


