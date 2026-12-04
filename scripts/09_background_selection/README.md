### 9. Background selection

We estimated the effect of background selection on nucleotide diversity using the approach of [Murphy et al., 2023](https://elifesciences.org/articles/76065).

**Script:** `scripts/murhys_model/`

- **Input:**
  - nucleotide diversity (π) in *A. thaliana* (step 5)
  - 0-fold and 4-fold degenerate sites (step 3)
  - recombination map (step 7)
- **Output:** expected nucleotide diversity under background selection, using the best-fitting selection parameters

Visualization of Background selection pattern using simple formula [Nordborg 1997](https://pubmed.ncbi.nlm.nih.gov/9258691/) and estimates based on the Murphy's model
**Script:** `scripts/bs_calc_nordborg.Rmd`
