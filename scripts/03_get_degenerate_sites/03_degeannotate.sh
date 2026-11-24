##Count degeneracy of sites in TAIR10
# Convert gff to gtf 
gffread TAIR10_GFF3_genes.gff -T -o TAIR10_GFF3_genes.gtf
grep -P '^Chr[1-5]\t' TAIR10_GFF3_genes.gtf > TAIR10_GFF3_genes_nuclear.gtf
samtools faidx TAIR10_chr_all.fas Chr1 Chr2 Chr3 Chr4 Chr5 > TAIR10_nuclear.fas
degenotate.py  -a TAIR10_GFF3_genes_nuclear.gtf -g  TAIR10_nuclear.fas -o  /groups/nordborg/projects/genome_organization/manuscript/04_output/degenerate_sites/degenotate_thaliana/

#Extract 4 fold sites
# awk -F'\t' '$5 == 4 {print $1, $3}' degeneracy-all-sites.bed > 4_fold_sites_thaliana.txt

## Count degeneracy of sites in A. lyrata MN47
samtools faidx GCA_944990045.1_MN47_v2_genomic.fna
cut -f1,2 GCA_944990045.1_MN47_v2_genomic.fna.fai | sort -k2,2 -nr 
cut -f1,2 GCA_944990045.1_MN47_v2_genomic.fna.fai | sort -k2,2 -nr | head -n 9  > 8_longest_scaffolds.txt
grep -F -f 8_longest_scaffolds.txt   GCA_944990045.1_MN47_v2_genomic.gtf > 8_longest_scaffolds.gtf
# Run degenotate
degenotate.py  -a 8_longest_scaffolds.gtf -g 8_longest_scaffolds.fas  -o  /groups/nordborg/projects/genome_organization/manuscript/04_output/degenerate_sites/degenotate_lyrata_mn47/

#Extract 4 fold sites
# awk -F'\t' '$5 == 4 {print $1, $3}' degeneracy-all-sites.bed > 4_fold_sites_lyrata.txt

# Extract genes 4 fold and 0 dold in 1-1 orthologous genes
GENES=/groups/nordborg/projects/genome_organization/manuscript/01_data/tair10/1to1_genes_coordinates_thaliana.bed

# 0-fold and 4-fold sites (column 5)

awk '$5==0 {print $1"\t"$2"\t"$3}' degeneracy-all-sites.bed > zero.bed
awk '$5==4 {print $1"\t"$2"\t"$3}' degeneracy-all-sites.bed > four.bed

# keep only sites inside 1:1 genes, one line per site
bedtools intersect -a zero.bed -b $GENES -u | cut -f1-3 | sort -u > zero_1to1.bed
bedtools intersect -a four.bed  -b $GENES -u | cut -f1-3 | sort -u > four_1to1.bed

# pixy sites files: chromosome + 1-based position
awk '{print $1"\t"$3}' zero_1to1.bed > zero_sites.txt
awk '{print $1"\t"$3}' four_1to1.bed > four_sites.txt
