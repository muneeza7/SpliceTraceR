#!/bin/bash

################################################################################################################
## Filename: SpliceTraceR_Prep.sh
## Created: December 22, 2025
## Author(s):  Muneeza Maqsood, John Toubia
##
## Purpose: 
##      - to find splice site variant near an atypical splicing event detcted by SpliceChaser
##          
## Instructions:  
##      - Run the "run.sh" script in "SpliceTraceR" directory
##
##         
################################################################################################################
#######################################################
# Set default options
#####

SJ_depth_cutoff=30
#window_size=10 #Can be hard coded - the default window size is dynamically calculated based on the distance between the two coordinates of atypical splicing junction
vcf_chr=false


#######################################################
# Usage and options
#####
usage="From gzipped vcf and STAR splice junction file, find SNPs near unannotated splice junction.
USAGE: $(basename $0) [-h] -v <vcf.gz input> -s <vcf sample name> -j <SJ.out.tab input> [-d <SJ depth cutoff>] [-w <window size>]

  where:
    -h Help: show this help text
    -v VCF: gzipped vcf input file (full path)
    -s Sample: name of the sample of interest within vcf file
    -j Junctions: STAR sj.out.tab input file (full path)
    -d Depth: depth cutoff of unanotated splice juction (Default: 30)
    -w Window: window size around unanotated splice juction boundaries to search for SNPs (Default: 10)
"

# parse command line options to change default values
while getopts :hv:s:j:d: opt; do
  case "$opt" in
    h) echo "$usage"
       exit
       ;;
    v) VCF=$OPTARG
       ;;
    s) SAMPLE=$OPTARG
       ;;
    j) SJ=$OPTARG
       ;;
    d) SJ_depth_cutoff=$OPTARG
       ;;
#    w) window_size=$OPTARG # remove the comment if using or changing window size
#       ;;
    :)
      echo -e "Option -$OPTARG requires an argument.\n" >&2
      echo "$usage" >&2
      exit 1
      ;;
    ?) printf "Illegal option: '-%s'\n\n" "$OPTARG" >&2
       echo "$usage" >&2
       exit 1
       ;;
  esac
done

#######################################################

echo ""
echo "Using VCF input file: $VCF"
echo "Using SJ input file: $SJ"
echo "Subsetting vcf to sample: $SAMPLE"
echo "SJ depth cutoff set to: $SJ_depth_cutoff"
#echo -e "Search space around SNP set to: $window_size \n" # remove the comment if using or changing window size

#######################################################
# Get summary stats
#####
echo "Calculating stats"
# number of SNPs for sample
variant_count=`bcftools view -c 1 -s ${SAMPLE} ${VCF} --force-samples | wc -l`
echo "Number of variants for ${SAMPLE}: ${variant_count}"
# number of unannotated SJs
SJ_count=`awk -v SJdc=${SJ_depth_cutoff} 'BEGIN {OFS = "\t"} $6 == 0 && $6 >= SJdc {print}' ${SJ} | wc -l`
echo -e "Number of unannotated SJs in SJ input File: ${SJ_count} \n"

if [[ ( "$variant_count" -ne "0" ) && ( "$SJ_count" -eq "0" ) ]];then
	echo -e "WARNING: there are no unannotated SJs? Assuming this is a STAR 2-pass SJ file \n" >&2
	STAR_2pass=true
elif [[ ( "$variant_count" -eq "0" ) ]];then # || ( "$SJ_count" -eq "0" )
	echo -e "ERROR: vcf contains no variants. Can't proceed!' \n" >&2
	exit 1
fi

#######################################################
# Now onto the analysis
#####
echo "Starting the analysis"
# check to see if reference in vcf is using 'chr' or not.
CHROM_names=`zcat ${VCF} | grep -v '^#' | cut -f 1 | sort -u`
if [[ ${CHROM_names} == *"chr"* ]] ; then
   vcf_chr=true
fi

# NOT using STAR column 6 as unannotated SJ detection
awk -v SJdc=${SJ_depth_cutoff} 'BEGIN {OFS = "\t"} $7 >= SJdc {print $1, $2-1, $2+1, $1":"$2"-"$3, $7, $14, $6, $13, $5, $4, $15, $11, sqrt(($3-$2)^2)/2}' ${SJ} > vnnsd_ss.bed.temp # SS open loci in bed(ish) format 
awk -v SJdc=${SJ_depth_cutoff} 'BEGIN {OFS = "\t"} $7 >= SJdc {print $1, $3-1, $3+1, $1":"$2"-"$3, $7, $14, $6, $13, $5, $4, $15, $11, sqrt(($3-$2)^2)/2}' ${SJ} >> vnnsd_ss.bed.temp # SS close loci in bed(ish) format
awk 'BEGIN {OFS = "\t"} {gsub("0",".",$6);gsub("1","+",$6);gsub("2","-",$6); print}' vnnsd_ss.bed.temp > vnnsd_ss_filt.bed #vnnsd_ss_proper.bed.temp # 0s to . and 1s to + and 2s to - so now in bed format

# get all variant calls for sample of interest from vcf that overlap SJ boundaries using bcf tools
ors_vcf=${SAMPLE}_overlapping_regions_sorted.vcf
if [ "${vcf_chr}" = false ] ; then
	bcftools view -s ${SAMPLE} --force-samples -R <(awk 'BEGIN {OFS = "\t"} {print $1, $2-$13, $2+$13, $4, $5, $6, $7}' vnnsd_ss_filt.bed | sed 's/chr//') ${VCF} > ${ors_vcf} # -c 1 to remove homozygous
else
	bcftools view -s ${SAMPLE} --force-samples -R <(awk 'BEGIN {OFS = "\t"} {print $1, $2-$13, $2+$13, $4, $5, $6, $7}' vnnsd_ss_filt.bed) ${VCF} > ${ors_vcf}
fi

# Preparing temp files for merging SJ and VCFs
awk 'BEGIN {OFS = "\t"} {print $1, $2-$13, $2+$13, $4, $5, $6, $7, $8, $9, $10, $11, $12, $13}' vnnsd_ss_filt.bed | sed 's/chr//' |  cut -f1,2,3,4,5,6,7,8,9,10,11,12,13 > ${SAMPLE}_temp_bed.tsv
bcftools view --no-header ${SAMPLE}_overlapping_regions_sorted.vcf > ${SAMPLE}_temp_vcf_no_header.tsv

# remove unwanted files
rm vnnsd_ss.bed.temp vnnsd_ss_proper.bed.temp vnnsd_ss_filt.bed


#######################################################
# finish off and advise of completion
#####
overlap_count=`grep -c -v '^#' ${ors_vcf}`
overlap_count_pass_rare=`grep -c -v '^#' ${ors_vcf%.vcf}_filtered.vcf`

echo -e "Finished the analysis \n"
echo "Found: ${overlap_count} SNPs that reside within ${half_ws} nucleotides eitherside of an unannoteted SJ"
echo -e "of which ${overlap_count_pass_rare} pass GATK's FILTER and are annotated as \"Rare\" \n"
echo "${overlap_count} overlapping SNPs written to file: overlapping_regions_sorted.vcf"
echo -e "${overlap_count_pass_rare} overlapping filtered SNPs written to file: overlapping_regions_sorted_filtered.vcf \n"




