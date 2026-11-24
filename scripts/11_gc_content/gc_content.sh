#!/bin/bash
#SBATCH --job-name=gc
#SBATCH --array=1-5
#SBATCH --mem=4G
#SBATCH --time=06:00:00

VCF=/groups/nordborg/projects/genome_organization/manuscript/04_output/pannagram_27_genomes/features/converted_vcf/all_chr_tair10_27g_miss90_invarandsnps.vcf.gz
C=Chr${SLURM_ARRAY_TASK_ID}

ml build-env/2020
ml bcftools/1.9-foss-2018b
# for each site: chromosome, position, REF, ALT, number of called alleles, number of ALT alleles
bcftools +fill-tags $VCF -r $C -Ou -- -t AN,AC \
 | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AN\t%AC\n' \
 | awk '
   length($3)==1 && length($4)==1 && $5>0 {
     ac = ($4==".") ? 0 : $6
     gc = (($3=="G"||$3=="C") * ($5-ac) + ($4=="G"||$4=="C") * ac) / $5
     w  = int($2/100000)
     sum[w] += gc; n[w]++
   }
   END { for (w in sum) print "'$C'", w, sum[w]/n[w] }' \
 > gc_$C.txt
