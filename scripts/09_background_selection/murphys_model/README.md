# Background selection analyses using Murphy's model 2022

This directory contains the *Arabidopsis thaliana* background selection analyses from several software tools. You can see it here https://github.com/lisagrigoreva/polymorphism_pattern_athaliana

### 9. Background selection

We estimated the effect of background selection on nucleotide diversity using the approach of [Murphy et al., 2022](https://elifesciences.org/articles/76065) and their code ([sellalab/HumanLinkedSelectionMaps](https://github.com/sellalab/HumanLinkedSelectionMaps)). Because *A. thaliana* is selfing, recombination rates were scaled by 1 − F (F = S/(2 − S), S = 0.99).

**Script:** `scripts/run_annotation_fit.sbatch`

- **Input:**
  - allele counts per site from the 1001 Genomes VCF (`step1/make_frqcount.sh`)
  - 4-fold degenerate sites as neutral sites (step 3)
  - TAIR10 coding sequences as selected sites (step 3)
  - recombination map from Lian et al. 2022 (step 7)
  - mutation rate: uniform (main model) or synonymous divergence to *A. lyrata* (sensitivity analysis)
- **Output:** expected nucleotide diversity under background selection, using the best-fitting selection parameters; deleterious mutation rate in each of 9 selection classes; correlation between observed and predicted diversity

Visualization of Background selection pattern (together with Nordborg model)

**Script:** `scripts/bs_calc_nordborg.Rmd`

#### 9.1 B maps

Expected reduction in neutral diversity (B, between 0 and 1) caused by purifying selection at all selected sites, calculated with McVicker's `calc_bkgd` for 9 selection classes (t = hs, 9 log-spaced values from 10<sup>−5</sup> to 10<sup>−1</sup>; precomputed with u = 7.4 × 10<sup>−9</sup>). Recombination rates are converted from cM/Mb to Morgans/bp and scaled by 1 − F (`RECOMB_RATE_SCALE` = 1.98 × 10<sup>−10</sup>).

**Script:** `step1/run_calc_bkgd_grid9_self99.sbatch` (configs in `step1/cfg_bkgd_grid9_self99/`)

- **Input:**
  - selected sites: TAIR10 CDS (`bsanno/chrN.bsanno.merged.bed`)
  - recombination map in 10-kb bins (`gmap_10kb/chrN.rectab.txt`)
- **Output:** 45 B maps, one per chromosome and selection class (`precalc_bmaps_grid9_self99/`)

Other sets of selected sites (optional), e.g. CDS without 4-fold sites (`cds_no4d`) or CDS + UTRs (`cds_utr`)

**Script:** `scripts/make_targets.py` (annotation), `scripts/make_bmap_configs.py` (configs)

#### 9.2 Model fit

Deleterious mutation rates for the 9 selection classes (U<sub>t</sub>) and a diversity scale (τ) are fitted by maximizing a composite likelihood of identical vs. different allele pairs (Nelder–Mead), genome-wide and for each chromosome. Allele counts are downsampled to 500 copies per site.

**Script:** `scripts/run_annotation_fit.sbatch NAME` (runs `python -m bgs prepare` and `python -m bgs fit`; model code in `bgs/`)

- **Input:**
  - neutral sites: 4-fold degenerate sites (step 3)
  - allele counts (`step1/make_frqcount.sh`)
  - B maps (step 9.1)
  - mutation rate: uniform (`NAME` = `bsanno_flatmu`, made with `scripts/make_flat_mu_config.py`) or synonymous divergence to *A. lyrata* in 6-kb windows (`NAME` = `bsanno`)
- **Output:** `results/annotations/NAME/fit_global.json` and `fit_chrN.json`: U<sub>t</sub> per class and its share of total U, total U, τ and the objective (lower is better)

#### 9.3 Checks

Exact refit, block bootstrap (2-Mb blocks) for confidence intervals, comparison with B maps rotated along the chromosomes, and prediction of chromosomes left out of the fit. Because allele pairs are not independent, these checks, not likelihood differences, are used to assess significance.

**Script:** `scripts/fit_glm.py`

#### 9.4 Observed vs. predicted diversity

Predicted diversity from the fitted parameters, summed into 100-kb windows and compared with observed diversity (π = discordant pairs / all pairs). Correlations exclude centromeres and 1 Mb at each chromosome end.

**Script:** `scripts/plot_mu_corrected.py --name bsanno_flatmu --out results/mu_corrected/bsanno_flatmu`

- **Input:** fitted parameters and segments (step 9.2); observed diversity in *A. thaliana*
- **Output:** predicted diversity in 100-kb windows; r and r<sup>2</sup> between observed and predicted diversity per chromosome

#### Further analyses

- comparison of selected-site annotations: `scripts/compare_annotations.py`
- diversity around lineage-specific substitutions: `scripts/call_thaliana_substitutions.py`, then `scripts/diversity_around_sites.py`
