# G6PD Testing Before Oxidant Drugs in Nigeria: A Genotype-Guided Pharmacogenomic Decision Map

This repository contains the data, analysis code and manuscript for my study of G6PD variants in Nigerian populations and their implications for drug safety.

## What the study does

I used public genome data to answer a simple clinical question: which G6PD variants are present in Nigerian populations, how many people are predicted to be deficient, and which drugs need G6PD testing?

The main data sources are:

- 1000 Genomes Project phase 3: Esan (ESN, 145 X chromosomes) and Yoruba (YRI, 164 X chromosomes) from Nigeria, plus the combined African group (AFR, 1,003 X chromosomes).
- gnomAD v4 African exomes (26,398 X chromosomes) and genomes (30,814 X chromosomes).
- Ensembl variation data for allele counts and linkage disequilibrium.
- ClinVar variant classifications for G6PD coding and splice variants.
- The 2023 Clinical Pharmacogenetics Implementation Consortium (CPIC) guideline for drug-risk groups.
- The 2024 World Health Organization classification of G6PD variants.

## Main findings

- G6PD A- (rs1050828, c.202G>A) was the only deficient variant seen in the two Nigerian 1000 Genomes populations: 23/145 (15.9%) in Esan and 34/164 (20.7%) in Yoruba.
- Across both Nigerian groups, the frequency was 57/309 (18.4%), compared with 78/694 (11.2%) in the other 1000 Genomes African populations (Fisher's exact P = 0.0026).
- The predicted proportion of all people with complete genetic deficiency was 9.2% in Esan and 12.5% in Yoruba.
- The predicted proportion of females carrying at least one deficient allele was 29.2% in Esan, 37.2% in Yoruba and 33.5% across both groups.
- The drug map follows the 2023 CPIC guideline.

## Revision

Variants are now annotated on the MANE Select transcript NM_001042351.3 (ENST00000393562.10). One splice-donor variant, rs1557233915, is upstream of this transcript and retains its annotation on ENST00000369620.6, as noted in the supplementary material. This revision also removes overlapping groups from the primary Fisher exact comparisons, uses each variant's own denominator, and adds confidence intervals for the predicted Nigerian genotype proportions.

## Files

- `manuscript.md`: revised manuscript.
- `supplementary.md`: complete variant catalog and statistical comparisons.
- `data/variant_table.csv`: the 25 G6PD variants analysed, with annotations and allele counts.
- `data/variant_frequencies.csv`: allele frequencies and 95% confidence intervals for each variant.
- `data/population_summary.csv`: population summary statistics.
- `data/comparisons.csv`: Fisher exact comparisons of G6PD A-.
- `data/genotype_projections.csv`: predicted genotype proportions in the Nigerian groups, with confidence intervals.
- `data/sensitivity_analysis.csv`: results when uncertain ClinVar variants are included.
- `scripts/analysis.py`: computes all summary tables from `data/variant_table.csv`.
- `scripts/make_figures.py`: draws the three manuscript figures.

## Reproducing the analysis

From the repository root:

```bash
python3 scripts/analysis.py
python3 scripts/make_figures.py
```

The analysis starts from the allele counts in `data/variant_table.csv`; it does not download the original database records again.

## Notes on interpretation

The genotype proportions assume Hardy-Weinberg equilibrium, a 1:1 sex ratio and random mating. They are population projections from allele counts, not individual diagnoses. The Nigerian sample includes only Esan and Yoruba populations. gnomAD v4 African genomes include 1000 Genomes samples, so the comparison with those genomes is descriptive.

## Citation

Awoyo, E. I. (2026). *G6PD Testing Before Oxidant Drugs in Nigeria: A Genotype-Guided Pharmacogenomic Decision Map*. https://github.com/Ifenuel/g6pd-nigeria-drug-safety
