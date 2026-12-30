# G6PD testing before oxidant drugs in Nigeria: a genotype-guided decision map from Esan and Yoruba populations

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

- G6PD A- (rs1050828, c.202G>A) was the only deficient variant seen in the two Nigerian 1000 Genomes populations.
- Its frequency was 23/145 (15.9%) in Esan and 34/164 (20.7%) in Yoruba. The pooled frequency was 57/309 (18.4%).
- The predicted proportion of all people who are deficient was 9.2% in Esan and 12.5% in Yoruba, about 1 in 11 and 1 in 8. This figure counts deficient males and homozygous deficient females and excludes heterozygous females.
- About 26.7% of Esan and 32.9% of Yoruba females were predicted heterozygous, with a variable phenotype that needs quantitative enzyme testing.
- In gnomAD African populations, other deficient variants were rare and together added about 0.45% to 0.67% to the deficient allele frequency.
- The drug map follows CPIC: standard-dose primaquine, tafenoquine, rasburicase, dapsone, methylene blue, pegloticase and toluidine blue are high risk in deficient people; single low-dose primaquine for P. falciparum is low risk and can be used without testing.
- A clinic pathway turns the drug map into a testing flow, and Table 4 gives expected group counts per 100,000 people for planning.

## Files

- `manuscript.md`: full manuscript text.
- `data/variant_table.csv`: every G6PD variant analysed, with allele counts and frequencies.
- `data/population_summary.csv`: allele frequencies, confidence intervals and predicted genotype proportions.
- `data/comparisons.csv`: Fisher exact comparisons between populations.
- `scripts/analysis.py`: allele frequencies, confidence intervals, genotype projections and statistical comparisons from `variant_table.csv`.
- `scripts/make_figures.py`: creates the first three manuscript figures from the CSV tables.
- `scripts/make_decision_figure.py`: creates the clinic pathway figure directly from the CPIC risk groups.
- `requirements.txt`: Python packages needed for the scripts.

## Reproducing the analysis

From the repository root:

```bash
python3 scripts/analysis.py
python3 scripts/make_figures.py
python3 scripts/make_decision_figure.py
```

The scripts require Python 3 with matplotlib and numpy. The figures are written to `figures/`.

## Notes on interpretation

The genotype proportions assume Hardy-Weinberg equilibrium, a 1:1 sex ratio and random mating. They are population projections from allele counts, not individual diagnoses. Heterozygous females have variable G6PD activity because of X-linked mosaicism, so quantitative enzyme testing is needed when a high-risk drug is considered. The 1000 Genomes sample is small and includes only two Nigerian populations, Esan and Yoruba. gnomAD African data include people of African ancestry from several regions.

## Citation

Awoyo, E. I. (2026). *G6PD testing before oxidant drugs in Nigeria: A genotype-guided decision map from Esan and Yoruba populations*. https://github.com/Ifenuel/g6pd-nigeria-drug-safety
