#!/bin/bash

### Example command for individual samples
# ../variant_near_novel_splicing_detection.sh -v /PATH_TO_THE_VCFs/SAMPLE_ID.vcf.gz -s SAMPLE_ID -j /PATH_TO_THE_SpliceChaser_OUTPUT/SAMPLE_ID.tsv -d 20 -w 50

# Install SpliceAI commandline before running the pipeline

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
exe=${SCRIPT_DIR}/variant_near_novel_splicing_detection_HG19.sh
vardict_vcf=${SCRIPT_DIR}/../VariantCalling/variants/indiv_vcfs/vardict/filt_vcfs
sj_out_tab_dir=${SCRIPT_DIR}/SpliceChaser
samples=$(basename -a ${sj_out_tab_dir}/*.tsv | sed 's/\.tsv$//')
merge_vardict=${SCRIPT_DIR}/scripts/merge_variant_junction_hg19_Vardict.R
summ_vardict=${SCRIPT_DIR}/scripts/population_summary_SpliceTraceR_Vardict.R

params=" -d 15 "

### loop over all samples again for vardict and process
mkdir -p vardict
cd vardict
for sample in ${samples}
do
	echo "processing variants called with vardict for: ${sample}"
	${exe} -v ${vardict_vcf}/${sample}.vcf.gz -s ${sample} -j ${sj_out_tab_dir}/${sample}.tsv ${params} | tee ${sample}.log
	bcftools sort --output-type z --output ${sample}_overlapping_regions_sorted_filtered.vcf.gz ${sample}_overlapping_regions_sorted_filtered.vcf
	bcftools index ${sample}_overlapping_regions_sorted_filtered.vcf.gz
	echo "vardict/${sample}_overlapping_regions_sorted_filtered.vcf.gz" >> vardict_filtered_vcf.list
done

echo "Done processing samples"

cd ..

cd ./vardict/
echo "SpliceAI scores for Vardict variants"
## SpliceAI scores
for i in $(ls *_sorted.vcf); do id=${i%%.vcf}; echo $id; spliceai -I $i -O ./$id.SpAI.vcf -R ${SCRIPT_DIR}/database/WholeGenomeFasta/genome.fasta -A grch37; done

## Rmoving headers from spliceAI scored vcfs
for i in $(ls *.SpAI.vcf); do id=${i%%.SpAI.vcf}; bcftools view --no-header $i > $id.SpAI_temp_vcf_no_header.tsv; done
mkdir -p output
cd ..

echo "Merging Vardict variants and junctions"
## Merge variants and junctions for Vardict
Rscript --vanilla $merge_vardict

echo "Generating population summary of all samples for Vardict variants"
#Population Summary Vardict
Rscript --vanilla $summ_vardict

echo "All done"
