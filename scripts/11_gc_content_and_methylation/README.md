### 11. GC content and methylation analysis

We calculated GC content, DNA methylation levels and the proportion of euchromatin and heterochromatin in 500-kb windows.

**Script:** `scripts/gc_content.sh`

- **Input:**
  - DNA methylation data from [Marie et.al 2023](https://seqout.org/s/GSM5292517)
  - 27 *A. thaliana* VCF files (for GC content)
  - histone states in windows (step 5)
  - gene expression (step 10)
- **Output:** GC content, methylation level and percentage of euchromatin and heterochromatin in 500-kb windows

Visualization and analysis

**Script:** `scripts/10_expression_and_enrichment/expression_and_enrichment_analysis.Rmd`

