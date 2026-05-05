#!/bin/bash

################################################################################################################
## Filename: SpliceTraceR_Prep.sh
## Created: December 22, 2025
## Author(s): Muneeza Maqsood
##
## Purpose: 
##      - to preprocess variant calling output files (vcfs)
##	- to pre-process SpliceChaser's individual output files to input into SpliceTraceR
##          
## Instructions:  
##      - Run the script prior to "run.sh"
##
##         
################################################################################################################


############ parameter to set #################################
## specify output parent and tmp directory

if [ ! -d "./../VariantCalling/variants/indiv_vcfs/vardict/filt_vcfs" ] 
then
    mkdir -pv ./../VariantCalling/variants/indiv_vcfs/vardict/filt_vcfs
    echo "created vardict folder in VariantCalling directory"
fi

if [ ! -d "./SpliceChaser" ] 
then
    mkdir -pv ./SpliceChaser
    echo "created SpliceChaser folder "
fi

## pre-determined files and folders
Vardict_Vars=./*vardict.vcf.gz
csv_to_tsv=./scripts/csv_to_tsv_and_Hscroe_filter.R


cd ./../VariantCalling/variants/
 
### converting combined vcf to indiv for VarDict All - Uncomment if only population summary output is available that needs to be converted into individual vcfs for each sample
# for sample in `bcftools query -l $Vardict_Vars`; do     bcftools view -c1 -Oz -s $sample -o ./indiv_vcfs/vardict/$sample.vcf.gz $Vardict_Vars ; done

cd ./indiv_vcfs/vardict/
### unzip vcf
for f in *.vcf.gz; do gunzip $f; done

## Filtering vcf to keep PASS, RARE, Extremely RARE, HIGH, MODERATE variants only

for i in $(ls *.vcf); do awk 'BEGIN{OFS="\t"} /^#/ || ($7 == "PASS" && ($8 == "Rare" || $8 ~ /splice/))' $i > ./filt_vcfs/$i ; done

cd ./filt_vcfs/

## zip and index the vcfs
for i in $(ls *.vcf); do bgzip -c $i > ./$i.gz; done
for i in $(ls *.vcf.gz); do tabix -p vcf $i; done
 
cd ./../../../../../SpliceTraceR/
 
## copy SpliceChaser's indiv outputs to pre-process for SpliceTraceR's input
cp ../SpliceChaser/bams/tmp_bams/output/*.csv ./SpliceChaser
cp ../SpliceChaser/bams/tmp_bams/output/NovelSplices/*_splices.xlsx ./SpliceChaser

echo "converting csv to tsv with H_score filtering and other pre-processing of SpliceChaser's output"
Rscript --vanilla $csv_to_tsv


echo "done"

 


 
