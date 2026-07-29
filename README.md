# ValdesPaper_Sinem_RNAseq

Scripts for RNAseq analysis for Valdes et al. manuscript.

Dataset created by Sinem Erkan includes the following 3 strains:

```
PMW1297 dpy-27(ubs81[mStayGold]) III;bqSi225[pBN34(unc-119(+) Pemr-1::emr-1::mcherry)] IV;sdc-3(ubs52[C-term Halotag]) V

PMW1313 (not used in this paper)

PMW1373 dpy-27(ubs81[mStayGold] ubs105[E454K, K475E, K479E] ubs109[E909A, K913A]) III; bqSi225[pBN34(unc-119(+) Pemr-1::emr-1::mcherry)] IV sdc-3(ubs52[C-term Halotag]) V
```

Only PMW1297 and PMW1373 wereused in this paper to determine of DPY-27(EKKEK->KEEAA) mutant has effect on dosage compensation.

In addition, PMW1297 was compared to various N2 datasets to determine if tagging DPY-27 or SDC-3 affects dosage compensation.

As there were no matched N2 samples in this dataset, we used two N2 datasets from our lab grown in similar conditions but for different experiments (two samples labelled **N2_2022** from Bolaji Luethi and three samples labelled **N2_2025** from Melika Azaripour), as well as two N2 L3 samples from **modEncode** (SRX001875 & SRX036881).

## Preparation for nf-core

Sample sheets and contrast tables for the nf_core pipelines were prepared with the **makeSampleSheet.R**

## nf-core RNAseq

**nf_rnaseq_submit.sh** - Reads were aligned to the WS298 version of the C. elegans genome/transcriptome downloaded from Wormbase. The [nf-core/rnaseq](https://nf-co.re/rnaseq/3.26.0/) version 3.26.0 was run with the script 
**nf_rnaseq_submit.sh**

## nf-core differential abundance

**prefilterCounts.R** - Prior to running differential expression analysis, the **prefilterCounts.R** script was used to remove non-protein-coding genes and oscillating genes (union of Meeuse et al. 2020, PMID: 32687264 and Latorre et al. 2015,  PMID: 25737279) from the count matrices. The count matrices were also limited to include only the columns for the specific samples included in the analysis at hand. For the 1373vs1297 contrast, N2 was set to FASLE, and for the 1297vsN2 contrasts, N2 was set to TRUE. 

**nf_differentialabundance.sh** - The [nf-core/differentialabundance](https://nf-co.re/differentialabundance/2.0.0) pipeline version 2.0.0 was then run with the **nf_differentialabundance.sh** script. It creates a unique "runName" based on the parameters used for analysis and puts the results in that folder. To toggle between 1373vs1297 and 1297vsN2 contrasts the N2 parameter was set to false or true, respectively.

**postProcessing.R** - After completion the name of the run folder is pasted into the "runName" parameter and the **postProcessing.R** script was run to combine DESeq2 results into a single file.

**lfcByChr.R** - The runName was pasted into the runName parameter in the **lfcByChr.R** script, which was used to produce some standard box/bar/volcano plots for exploratory analysis.

## Final figures

A final version of the figures was created using the **finalFig.R** or **finalFig_N2.R** scripts.

