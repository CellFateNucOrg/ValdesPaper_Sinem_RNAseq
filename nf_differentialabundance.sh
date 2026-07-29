#!/bin/bash
#SBATCH --time=0-05:00:00
#SBATCH --mem-per-cpu=4G
#SBATCH --ntasks=1


source $CONDA_ACTIVATE env_nf

# percentages
export NXF_JVM_ARGS="-XX:InitialRAMPercentage=25 -XX:MaxRAMPercentage=75"
# nf-core/differentialabundance 2.0.0 uses workflow outputs; pin to a stable
# Nextflow version where this is no longer a preview feature.
export NXF_VER=25.10.4

genomeVer=WS298
genomeDir=/mnt/meister.data/publicData/genomes
gtfFile=${genomeDir}/${genomeVer}/c_elegans.PRJNA13758.${genomeVer}.canonical_geneset.gtf

WORK_DIR=/mnt/meister.data/jsemple/20260309_RNAseq_1297_1313_1373
CONFIG_FILE=/mnt/meister.data/nf-core/unibe_izb.config
#SRR_FILE=${WORK_DIR}/SRR_file.csv
lfcShrink=false
minAbund=5
minSamples=3
ALIGNER="star" # should be one of kallisto, salmon or star
pc=true
noOsc=true
noRise=false
runNum=1
removeOutliers=false
N2=false

# do not change this, this just makes sure the right suffix is added
suffix="noShrink"
$lfcShrink && suffix="lfcShrink"

table_suffix=""
$pc && suffix=${suffix}_pc && table_suffix=${table_suffix}_pc
$noOsc && suffix=${suffix}_noOsc && table_suffix=${table_suffix}_noOsc
$noRise && suffix=${suffix}_noRise && table_suffix=${table_suffix}_noRise
$N2 && suffix=${suffix}_N2 && table_suffix=${table_suffix}_N2
$removeOutliers && suffix=${suffix}_noOutliers && table_suffix=${table_suffix}_noOutliers

case "$ALIGNER" in
    kallisto)
        TABLE_PATH="kallisto/kallisto"
        ;;
    salmon)
        TABLE_PATH="salmon/salmon"
        ;;
    star)
        TABLE_PATH="star_salmon/salmon"
        ;;
    *)
        echo "Error: Unknown aligner '$ALIGNER'" >&2
        exit 1
        ;;
esac

echo "Using aligner: $ALIGNER with $TABLE_PATH"


runName=_${runNum}_da_${ALIGNER}_canonical_minAbund${minAbund}_minSamples${minSamples}_${suffix}


samplesheet=${WORK_DIR}/samplesheet.csv
${N2} && samplesheet=${samplesheet%.csv}_N2.csv
${removeOutliers} && samplesheet=${samplesheet%.csv}_noOutliers.csv
contrasts=${WORK_DIR}/contrasts.csv
${N2} && contrasts=${contrasts%.csv}_N2.csv
matrix=${WORK_DIR}/${TABLE_PATH}.merged.gene_counts${table_suffix}.tsv
txptlength=${WORK_DIR}/${TABLE_PATH}.merged.gene_lengths${table_suffix}.tsv

nextflow run nf-core/differentialabundance -profile rnaseq,singularity --input ${samplesheet} --outdir ${WORK_DIR}/${runName} \
        -r 2.0.0 -c $CONFIG_FILE \
	--gtf $gtfFile   \
	--matrix ${matrix} \
	--transcript_length_matrix ${txptlength} \
	--contrasts ${contrasts} \
	--deseq2_shrink_lfc ${lfcShrink} \
	--filtering_min_abundance ${minAbund} --filtering_min_samples ${minSamples}

cp ${WORK_DIR}/nf_differentialabundance.sh ${WORK_DIR}/${runName}/

echo "runName is: " ${runName}
