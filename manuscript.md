**G6PD Testing Before Oxidant Drugs in Nigeria: A Genotype-Guided Pharmacogenomic Decision Map**

Emmanuel Ifeoluwa Awoyo

Department of Physiology, Federal University of Technology Akure, Akure, Ondo State, Nigeria

ORCID: [0009-0008-5052-5389](https://orcid.org/0009-0008-5052-5389)

**Abstract**

**Aims:** Translate public G6PD genomic data into a practical, drug-specific testing map for Nigerian clinicians and malaria control programs.

**Materials & methods:** Allele counts were extracted from 1000 Genomes phase 3 Esan (ESN, n = 145 X chromosomes), Yoruba (YRI, n = 164), non-Nigerian African populations (n = 694), and gnomAD v4 African exomes (n = 26,398) and genomes (n = 30,814). ClinVar pathogenic or likely pathogenic variants plus G6PD A- and A were annotated on the MANE Select transcript (NM_001042351.3). Frequencies (Wilson 95% CIs), independent Fisher's exact tests, Hardy-Weinberg genotype projections, and 2023 CPIC drug-risk mappings were computed.

**Results:** G6PD A- (rs1050828, c.202G\>A) was the only deficient allele in ESN (15.9%, 23/145; 95% CI 10.8-22.7%) and YRI (20.7%, 34/164; 15.2-27.6%; pooled 18.4%, 57/309), significantly exceeding non-Nigerian 1000 Genomes Africans (11.2%, 78/694; P = 0.0026). Complete genetic deficiency was predicted in 9.2% of ESN and 12.5% of YRI individuals; 26.7% and 32.9% of females were predicted heterozygous. Non-A- deficient variants added 0.45-0.67% in gnomAD Africans.

**Conclusions:** High-risk oxidant drugs (radical-cure primaquine, tafenoquine, rasburicase, dapsone, methylene blue, pegloticase, toluidine blue) require prior G6PD testing, with quantitative assays in females. Single low-dose primaquine (0.25 mg/kg) for P. falciparum requires no prior test.

**Plain Language Summary**

**What is this article about?** Glucose-6-phosphate dehydrogenase (G6PD) deficiency is an inherited red blood cell condition common in Nigeria. Certain medicines, including antimalarial and cancer-support drugs, can trigger sudden red blood cell breakdown (hemolysis) in people with low G6PD activity. This study turns open genetic data into a clear drug-by-drug testing guide for Nigerian clinics.

**What were the results?** Across two Nigerian reference groups (Esan and Yoruba), a single genetic variant called G6PD A- accounted for all observed deficiency, occurring on 15.9% of Esan and 20.7% of Yoruba X chromosomes. Roughly 1 in 11 Esan and 1 in 8 Yoruba people are predicted to be completely G6PD deficient, and about one-quarter to one-third of women carry one copy with unpredictable enzyme levels. Rare variants found in wider African datasets add less than 0.7% combined.

**What do the results mean?** Clinicians should test G6PD status before giving high-risk drugs such as radical-cure primaquine, tafenoquine, rasburicase, or dapsone, and use quantitative enzyme tests in women. Single low-dose primaquine for Plasmodium falciparum malaria is low risk and does not require prior testing.

**Keywords:** G6PD deficiency; Nigeria; pharmacogenomics; primaquine; tafenoquine; rasburicase; dapsone; CPIC guidelines

**1. Introduction**

Clinicians in Nigerian hospitals face a recurring prescribing question: which patients require glucose-6-phosphate dehydrogenase (G6PD) testing before receiving an oxidant drug, and which therapies can be given safely without waiting for laboratory confirmation? G6PD is the rate-limiting enzyme of the pentose phosphate pathway and the sole source of nicotinamide adenine dinucleotide phosphate (NADPH) in mature erythrocytes. Without sufficient NADPH to maintain reduced glutathione, red blood cells cannot neutralize oxidative stress from oxidant medications or acute infection, leading to acute hemolytic anemia. Because G6PD resides on the X chromosome (Xq28), hemizygous males and homozygous females exhibit full phenotypic expression of a deficient allele, whereas heterozygous females carry mosaic red cell populations resulting from random X-chromosome inactivation and can display enzyme activity ranging from normal to severely deficient \[1,2\].

G6PD deficiency reaches its highest global prevalence across malaria-endemic sub-Saharan Africa and the Arabian Peninsula, where positive selection by Plasmodium falciparum malaria has maintained the G6PD A- allele at high frequency \[3,4\]. In Nigeria, the clinical and public health burden is substantial. A hospital survey of 1,122 Nigerian children using a fluorescent spot test found an overall phenotypic deficiency prevalence of 15.3% (24.1% in males and 6.6% in females), with higher prevalence among Yoruba children (16.9%) than among Igbo, Igede, or Tiv children \[5\]. A subsequent burden model estimated that symptomatic neonatal G6PD deficiency in Nigeria accounts for 54,251 disability-adjusted life years annually \[6\]. Recent studies continue to document high deficiency rates among children presenting with malarial anemia in Jos, northcentral Nigeria \[7\], while a systematic review across ten malaria-endemic sub-Saharan African countries reported prevalence estimates spanning \<1% to 23.9% \[8\].

From a clinical pharmacology perspective, the practical challenge is translating population genetics into prescribing rules across multiple specialties. Primaquine remains central both for radical cure of P. vivax and P. ovale malaria and as a single low-dose gametocytocidal agent for P. falciparum transmission blocking; tafenoquine provides a single-dose alternative for radical cure that requires quantitative G6PD activity \>=70% of normal. Outside malaria, Nigerian tertiary centers use rasburicase in hematologic oncology, dapsone in infectious disease and dermatology, methylene blue in methemoglobinemia, and nitrofurantoin in urinary tract infections. Additional pharmacogene variability in CYP2D6 and CYP3A further modifies antimalarial exposure across populations \[9\]. The 2023 Clinical Pharmacogenetics Implementation Consortium (CPIC) guideline grades oxidant medications into high-, medium-, and low-to-no-risk tiers by G6PD genotype \[1\], and the World Health Organization (WHO) updated its G6PD variant classification in 2024 \[2\].

Broad genomic surveys have mapped G6PD variation across sub-Saharan Africa, including an analysis of 458 African whole genomes and \>11,000 genotyped individuals showing pronounced allele-frequency differences even between ethnic groups within the same country \[10\], alongside African-led H3Africa initiatives highlighting clinically actionable pharmacogene variation \[11,12\]. Yet Nigeria, a nation exceeding 200 million people across diverse ethnic populations, is represented in the 1000 Genomes Project by only two southern groups: Esan (ESN) and Yoruba (YRI) \[13\]. Meanwhile, a small hospital survey of 64 malaria-positive patients in Awka, southeast Nigeria, reported zero G6PD A- carriers \[14\], illustrating how small single-center samples can diverge sharply from reference genomic expectations. What remains missing for clinicians in Lagos, Ibadan, Benin, or Akure is a transparent, Nigeria-focused pharmacogenomic decision map that links exact public allele counts and confidence intervals to the 2023 CPIC drug-risk tiers.

This study therefore analyzed open Nigerian and wider African genomic reference datasets using canonical clinical transcript annotation to determine which G6PD deficient variants are present, what genotype proportions they predict with propagated uncertainty bounds, and how those numbers map onto oxidant drug testing decisions in Nigeria.

**2. Materials & methods**

**2.1 Data sources and ethical considerations**

Population allele counts and frequencies across the G6PD locus on chromosome X (GRCh38: X:154,517,825-154,547,584) were retrieved programmatically via the Ensembl REST variation API (Ensembl 2025 release) \[15\]. Five reference cohorts were analyzed: 1000 Genomes Project phase 3 Esan in Nigeria (ESN, Edo State; 145 X chromosomes from 99 individuals), Yoruba in Ibadan, Nigeria (YRI, Oyo State; 164 X chromosomes from 108 individuals), the combined 1000 Genomes African superpopulation (AFR; 1,003 X chromosomes, from which the independent non-Nigerian 1000G AFR subset of 694 X chromosomes was derived), gnomAD v4 African/African American exomes (n = 26,398 X chromosomes at rs1050828), and gnomAD v4 African/African American genomes (n = 30,814 X chromosomes at rs1050828) \[13,16,17\]. Population and ethnic labels follow the original 1000 Genomes and gnomAD definitions and are essential to this analysis because G6PD allele frequencies vary substantially among West African ethnic groups \[5,10\]. Because all analyses used exclusively open, de-identified summary allele counts with no individual-level or clinical participant data, institutional review board approval was not required; the study was conducted in accordance with the ethical principles of the Declaration of Helsinki.

**2.2 Variant selection, MANE Select annotation, and classification**

ClinVar variant records within the G6PD genomic interval were queried through Ensembl and filtered to coding or splice-site variants whose clinical significance included pathogenic or likely pathogenic \[18\]. Two canonical African alleles with mixed ClinVar entries were explicitly retained: the deficient G6PD A- variant (rs1050828, c.202G\>A) and the non-deficient G6PD A background variant (rs1050829, c.376A\>G). All variants with at least one alternate allele in any of the five cohorts (n = 25 variants) were annotated using the Ensembl Variant Effect Predictor (VEP) against the clinical MANE Select and CPIC reference transcript NM_001042351.3 (ENST00000393562.10, encoding the canonical 515-amino-acid G6PD protein). Using this clinical transcript avoids a systematic +138 bp (+46 amino acid) coordinate shift downstream of exon 8 that occurs on the longer alternative Ensembl transcript ENST00000369620.6 (561 amino acids), ensuring exact alignment with CPIC and WHO G6PD nomenclature (for example, identifying rs76723693 as canonical G6PD A-968 / Betica-Selma, c.968T\>C, p.Leu323Pro, rather than c.1106T\>C, p.Leu369Pro).

Variants were assigned to three categories. Deficient alleles carried pathogenic or likely pathogenic ClinVar classifications established to reduce G6PD enzyme activity (including rs1050828). G6PD A (rs1050829, c.376A\>G, p.Asn126Asp) was classified separately as non-deficient because c.376A\>G alone preserves near-normal enzyme activity. Five variants with conflicting or uncertain ClinVar entries (predominantly uncertain significance alongside likely benign or likely pathogenic submissions) were classified as uncertain and excluded from the primary deficient total, then evaluated in a sensitivity analysis. Pairwise linkage disequilibrium (D' and r^2) between rs1050828 and rs1050829 in ESN and YRI was retrieved directly from the Ensembl REST LD endpoint.

**2.3 Statistical analysis and Hardy-Weinberg genotype projections**

For every variant, allele frequencies were computed using that variant's own exact X-chromosome denominator to avoid missingness distortion across sites. Two-sided 95% confidence intervals (CIs) for allele frequencies were computed using the Wilson score method. For variants observed with zero alternate alleles in Nigerian cohorts (0/145 in ESN, 0/164 in YRI, and 0/309 pooled), exact two-sided Clopper-Pearson upper 95% confidence bounds (1 - 0.025^(1/n)) were calculated to quantify the maximum allele frequency compatible with zero observations. Combined deficient allele frequency (q) in gnomAD was calculated by summing variant-specific allele frequencies across all deficient alleles; this assumes mutual exclusivity across rare deficient variants, which is standard for rare alleles and established for c.202G\>A versus c.968T\>C on the c.376A\>G haplotype background.

Population comparisons of G6PD A- frequency used two-sided Fisher's exact tests on strictly independent counts: ESN versus YRI, ESN versus non-ESN 1000G AFR (n = 858), YRI versus non-YRI 1000G AFR (n = 839), pooled Nigerian (ESN + YRI, n = 309) versus non-Nigerian 1000G AFR (n = 694), and Nigerian cohorts versus gnomAD v4 African exomes (n = 26,398). Because gnomAD v4 African genomes incorporate 1000 Genomes phase 3 high-coverage samples, genome comparisons are reported descriptively rather than treated as strictly independent tests.

To translate X-linked allele frequency q into predicted population genotype proportions, Hardy-Weinberg equilibrium and a 1:1 sex ratio were assumed: hemizygous deficient males = q, homozygous deficient females = q^2, heterozygous females = 2q(1 - q), females carrying at least one deficient allele = q^2 + 2q(1 - q), and overall complete genetic deficiency = (q + q^2) / 2. To reflect sampling uncertainty, the lower and upper Wilson 95% CI bounds of q were propagated monotonically through each genotype formula (noting that 2q(1 - q) is strictly increasing for q \< 0.5).

**2.4 Clinical drug-risk mapping**

Drug-risk tiers, doses, and genotype-guided prescribing recommendations were mapped directly from the 2023 CPIC guideline for medication use in G6PD deficiency \[1\]. High-risk drugs are contraindicated or avoided in predicted deficient genotypes; medium-risk drugs require caution and clinical monitoring for hemolysis; low-to-no-risk drugs can be prescribed at standard doses regardless of G6PD status. Primaquine was stratified explicitly by dose and malaria species because clinical risk differs fundamentally between 14-day radical cure (0.25-0.5 mg/kg/day, high risk), 8-week weekly regimens (0.75 mg/kg or 45 mg weekly, medium risk), and single low-dose gametocytocidal therapy for P. falciparum (0.25 mg/kg, low-to-no risk).

**3. Results**

**3.1 G6PD variant spectrum in Nigerian and wider African cohorts**

Across the five reference cohorts, 25 coding or splice variants met the ClinVar selection criteria and carried at least one alternate allele (complete catalog in Supplementary Table S1). Table 1 summarizes the 11 most frequent variants using canonical MANE Select (NM_001042351.3) coordinates. In both Nigerian 1000 Genomes cohorts, G6PD A- (rs1050828, c.202G\>A, p.Val68Met) was the sole deficient allele detected: 23/145 X chromosomes in ESN (15.86%, 95% CI 10.8-22.7%) and 34/164 in YRI (20.73%, 95% CI 15.2-27.6%), yielding a pooled Nigerian frequency of 57/309 (18.45%, 95% CI 14.5-23.1%; Figure 1). The difference between ESN and YRI was not statistically significant (Fisher's exact P = 0.305).

The non-deficient G6PD A background allele (rs1050829, c.376A\>G, p.Asn126Asp) occurred on 51/145 X chromosomes in ESN (35.17%) and 62/164 in YRI (37.80%). Strong linkage disequilibrium between rs1050828 and rs1050829 in both ESN (D' = 0.999991, r^2 = 0.295) and YRI (D' = 0.999995, r^2 = 0.423) confirmed that c.202G\>A resides almost exclusively in cis on the c.376A\>G background.

Pooled Nigerian cohorts exhibited a significantly higher G6PD A- frequency than the independent non-Nigerian 1000 Genomes African subset (57/309 \[18.45%\] vs. 78/694 \[11.24%\]; Fisher's exact P = 0.0026; Supplementary Table S2). Individually, YRI significantly exceeded both non-YRI 1000G AFR (20.73% vs. 12.04% \[101/839\]; P = 0.0055) and gnomAD v4 African exomes (13.10% \[3,458/26,398\]; P = 0.0072), whereas ESN did not differ significantly from non-ESN 1000G AFR (15.86% vs. 13.05% \[112/858\]; P = 0.358) or gnomAD v4 African exomes (P = 0.323). Pooled Nigerian frequency also exceeded gnomAD v4 African exomes (18.45% vs. 13.10%; P = 0.0084). In gnomAD v4 African genomes (which overlap 1000 Genomes phase 3), G6PD A- frequency was 11.57% (3,566/30,814; 95% CI 11.2-11.9%), and G6PD A frequency using its variant-specific denominator was 31.31% (9,597/30,652).

No non-A- deficient G6PD variant was observed in ESN (0/145; exact two-sided Clopper-Pearson 95% upper bound 2.51%), YRI (0/164; upper bound 2.22%), or the pooled Nigerian sample (0/309; upper bound 1.19%). In contrast, wider African cohorts carried multiple low-frequency deficient alleles (Table 1 and Figure 2). The most frequent was West African G6PD A-968 / Betica-Selma (rs76723693, c.968T\>C, p.Leu323Pro), present at 10/1,003 (1.00%) in 1000G AFR, 70/26,401 (0.27%) in gnomAD African exomes, and 142/31,208 (0.46%) in genomes, followed by G6PD Santamaria (rs5030872, c.542A\>T, p.Asp181Val; 0.09% exomes, 0.12% genomes), G6PD Union (rs398123546, c.1360C\>T, p.Arg454Cys; 0.02% exomes, 0.04% genomes), and G6PD Mediterranean (rs5030868, c.563C\>T, p.Ser188Phe; 0.03% exomes, 0.01% genomes). Collectively, all 18 non-A- deficient variants added only +0.45% to the deficient allele frequency in gnomAD African exomes (combined q = 13.55% vs. 13.10% for A- alone) and +0.67% in genomes (combined q = 12.24% vs. 11.57%). In sensitivity analysis, adding the five uncertain/conflicting ClinVar variants, led by rs34193178 (c.1048G\>C, p.Asp350His; 0.35% exomes, 0.36% genomes), would add +0.38% in both gnomAD datasets (13.93% exomes, 12.62% genomes) and 0% in ESN and YRI.

![Figure 1](figures/Figure1_G6PD_A_minus_frequencies.png)

*Figure 1. Allele frequency of G6PD A- (rs1050828, c.202G\>A) across Nigerian 1000 Genomes cohorts (YRI, ESN, and pooled Nigerian) and wider African reference cohorts (non-Nigerian 1000 Genomes AFR, gnomAD v4 African exomes, and gnomAD v4 African genomes). Horizontal bars denote Wilson 95% confidence intervals.*

**Table 1. Primary G6PD variants detected in Nigerian 1000 Genomes cohorts and gnomAD v4 African cohorts (MANE Select transcript NM_001042351.3).**

| **rsID**    | **MANE Select HGVS (NM_001042351.3)** | **Allele / Class**               | **ESN (n = 145)** | **YRI (n = 164)** | **gnomAD AFR exomes** | **gnomAD AFR genomes** |
|-------------|---------------------------------------|----------------------------------|-------------------|-------------------|-----------------------|------------------------|
| rs1050828   | c.202G\>A (p.Val68Met)                | G6PD A- (Deficient)              | 15.86% (23)       | 20.73% (34)       | 13.10% (3,458/26,398) | 11.57% (3,566/30,814)  |
| rs1050829   | c.376A\>G (p.Asn126Asp)               | G6PD A (Non-deficient)           | 35.17% (51)       | 37.80% (62)       | 32.55% (8,593/26,401) | 31.31% (9,597/30,652)  |
| rs76723693  | c.968T\>C (p.Leu323Pro)               | A-968 / Betica-Selma (Deficient) | 0% (0)            | 0% (0)            | 0.27% (70/26,401)     | 0.46% (142/31,208)     |
| rs5030872   | c.542A\>T (p.Asp181Val)               | Santamaria (Deficient)           | 0% (0)            | 0% (0)            | 0.09% (23/26,402)     | 0.12% (38/30,751)      |
| rs5030868   | c.563C\>T (p.Ser188Phe)               | Mediterranean (Deficient)        | 0% (0)            | 0% (0)            | 0.03% (8/26,401)      | 0.01% (4/30,815)       |
| rs398123546 | c.1360C\>T (p.Arg454Cys)              | Union (Deficient)                | 0% (0)            | 0% (0)            | 0.02% (6/26,393)      | 0.04% (11/31,171)      |
| rs137852318 | c.844G\>C (p.Asp282His)               | Seattle (Deficient)              | 0% (0)            | 0% (0)            | 0.01% (2/26,402)      | 0.01% (3/31,124)       |
| rs782674059 | c.187G\>A (p.Glu63Lys)                | Deficient                        | 0% (0)            | 0% (0)            | 0.01% (2/26,396)      | 0.01% (2/30,907)       |
| rs138687036 | c.241C\>T (p.Arg81Cys)                | Deficient                        | 0% (0)            | 0% (0)            | 0% (0/26,387)         | 0.01% (2/30,951)       |
| rs34193178  | c.1048G\>C (p.Asp350His)              | Uncertain\*                      | 0% (0)            | 0% (0)            | 0.35% (93/26,403)     | 0.36% (111/31,043)     |
| rs781948754 | c.697G\>A (p.Val233Ile)               | Uncertain\*                      | 0% (0)            | 0% (0)            | 0.02% (4/26,402)      | 0.02% (5/30,842)       |

*Note: Values are variant-specific alternate allele frequencies with alternate allele counts (and denominators for gnomAD) in parentheses. \*Uncertain or conflicting ClinVar entries excluded from the primary deficient total. Fourteen additional ultra-rare variants (11 deficient, 3 uncertain) with 1-2 copies in gnomAD Africans are listed in Supplementary Table S1.*

![Figure 2](figures/Figure2_rare_G6PD_variants_gnomAD.png)

*Figure 2. Allele frequencies (log scale) of the ten most frequent non-A- G6PD variants in gnomAD v4 African exomes (open circles) and genomes (filled squares), annotated on the clinical MANE Select transcript (NM_001042351.3). Asterisks denote variants with uncertain or conflicting ClinVar classifications excluded from the primary deficient total.*

**3.2 Predicted G6PD genotype proportions in Nigerian populations**

Under Hardy-Weinberg equilibrium and a 1:1 sex ratio, Nigerian allele counts translate into substantial clinical exposure (Table 2 and Figure 3). In ESN (q = 15.86%), 15.9% of males (95% CI 10.8-22.7%) and 2.5% of females (1.2-5.1%) are predicted to have complete genetic deficiency, yielding 9.2% (6.0-13.9%) of all individuals, or roughly 1 in 11 people. In YRI (q = 20.73%), predicted complete deficiency reaches 20.7% of males (15.2-27.6%), 4.3% of females (2.3-7.6%), and 12.5% (8.8-17.6%) of all individuals, or roughly 1 in 8 people. In the pooled Nigerian sample (q = 18.45%), complete genetic deficiency is predicted in 10.9% (8.3-14.3%) of all individuals.

Equally important for prescribing safety is the large female carrier fraction. Heterozygous females account for 26.7% (19.3-35.1%) of ESN females, 32.9% (25.8-39.9%) of YRI females, and 30.1% (24.8-35.6%) pooled. Combining homozygous and heterozygous genotypes, 29.2% (20.4-40.2%) of ESN females and 37.2% (28.1-47.5%) of YRI females carry at least one G6PD A- allele and therefore cannot be cleared for high-risk oxidant drugs by qualitative screening alone.

![Figure 3](figures/Figure3_predicted_genotype_proportions.png)

*Figure 3. Hardy-Weinberg predicted G6PD genotype proportions in Esan (ESN, grey circles) and Yoruba (YRI, black squares) cohorts with propagated 95% confidence intervals. Heterozygous females display mosaic enzyme activity and require quantitative G6PD testing before high-risk oxidant drugs.*

**Table 2. Hardy-Weinberg predicted G6PD genotype proportions and propagated 95% confidence intervals in Nigerian 1000 Genomes populations.**

| **Population**            | **Deficient allele freq q (95% CI)** | **Deficient males, q (95% CI)** | **Homozygous females, q^2 (95% CI)** | **Heterozygous females, 2q(1-q) (95% CI)** | **Females with \>=1 deficient allele (95% CI)** | **All complete deficient, (q+q^2)/2 (95% CI)** |
|---------------------------|--------------------------------------|---------------------------------|--------------------------------------|--------------------------------------------|-------------------------------------------------|------------------------------------------------|
| Esan (ESN, n = 145)       | 15.9% (10.8-22.7%)                   | 15.9% (10.8-22.7%)              | 2.5% (1.2-5.1%)                      | 26.7% (19.3-35.1%)                         | 29.2% (20.4-40.2%)                              | 9.2% (6.0-13.9%)                               |
| Yoruba (YRI, n = 164)     | 20.7% (15.2-27.6%)                   | 20.7% (15.2-27.6%)              | 4.3% (2.3-7.6%)                      | 32.9% (25.8-39.9%)                         | 37.2% (28.1-47.5%)                              | 12.5% (8.8-17.6%)                              |
| Pooled Nigerian (n = 309) | 18.4% (14.5-23.1%)                   | 18.4% (14.5-23.1%)              | 3.4% (2.1-5.4%)                      | 30.1% (24.8-35.6%)                         | 33.5% (26.9-40.9%)                              | 10.9% (8.3-14.3%)                              |

*Note: Projections assume Hardy-Weinberg equilibrium, a 1:1 sex ratio, and G6PD A- as the sole observed deficient allele in ESN and YRI. Confidence intervals propagate the Wilson 95% CI of q monotonically through each genotype expression.*

**3.3 Genotype-guided oxidant drug testing map for Nigeria**

Table 3 integrates these genotype projections with the 2023 CPIC drug-risk classification \[1\]. Seven drug categories carry high hemolytic risk and should be avoided in individuals with predicted G6PD deficiency: standard radical-cure primaquine (0.25-0.5 mg/kg/day for 14 days for P. vivax or P. ovale), tafenoquine (which requires quantitative G6PD activity \>=70% of normal), rasburicase, dapsone, methylene blue, pegloticase, and toluidine blue. Given a predicted complete deficiency prevalence of roughly 1 in 11 Esan and 1 in 8 Yoruba patients, plus roughly one-third of women carrying at least one deficient allele, unscreened prescribing of these high-risk agents in Nigerian hospitals carries a high probability of preventable acute hemolysis. Medium-risk agents (nitrofurantoin and weekly primaquine 0.75 mg/kg or 45 mg once weekly for 8 weeks) should be used with caution and hematologic monitoring, with quantitative testing when clinically indicated. Conversely, single low-dose primaquine (0.25 mg/kg) for P. falciparum transmission blocking falls into the CPIC low-to-no-risk tier alongside chloroquine, hydroxychloroquine, quinine, and sulfamethoxazole, supporting deployment without mandatory prior G6PD testing when dose and indication follow guidelines.

**Table 3. Genotype-guided G6PD oxidant drug-risk map and clinical testing actions for Nigeria (adapted from the 2023 CPIC guideline \[1\]).**

| **CPIC Risk Tier** | **Drugs and Doses**                                                                                                                                          | **Predicted Deficient Genotype**                           | **Heterozygous Females**                                                           | **Nigerian Clinical Testing Action**                                                   |
|--------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------|------------------------------------------------------------|------------------------------------------------------------------------------------|----------------------------------------------------------------------------------------|
| High risk          | Dapsone; methylene blue; pegloticase; primaquine 0.25-0.5 mg/kg/day for 14 days (P. vivax / P. ovale radical cure); rasburicase; tafenoquine; toluidine blue | Avoid; select alternative therapy                          | Measure quantitative G6PD activity before use (tafenoquine requires \>=70% normal) | Mandatory prior G6PD testing if status is unknown; use quantitative testing in females |
| Medium risk        | Nitrofurantoin; primaquine 0.75 mg/kg or 45 mg once weekly for 8 weeks                                                                                       | Use with caution; monitor closely for hemolysis and anemia | Measure quantitative activity if clinically indicated                              | Counsel patient and monitor hemoglobin; test before therapy where available            |
| Low-to-no risk     | Single low-dose primaquine 0.25 mg/kg (P. falciparum transmission blocking); chloroquine; hydroxychloroquine; quinine; sulfamethoxazole                      | Use at standard dose                                       | Use at standard dose                                                               | No prior G6PD testing required before single low-dose primaquine for P. falciparum     |

*Note: Drug tiers and dosing rules follow Gammal et al. (2023) \[1\]. Genotype-predicted risk does not substitute for quantitative enzyme testing when phenotypic activity is uncertain, particularly in heterozygous females.*

**4. Discussion**

This study converts open reference genomic data into a quantitative, drug-specific G6PD testing map tailored to Nigerian clinical practice. Three findings anchor the map. First, G6PD A- (rs1050828, c.202G\>A) was the only deficient variant observed in Esan and Yoruba populations, at frequencies (15.9% and 20.7%, pooled 18.4%) significantly higher than in non-Nigerian 1000 Genomes African cohorts (11.2%; P = 0.0026) and gnomAD v4 African exomes (13.1%; P = 0.0084). Second, these allele frequencies predict complete genetic deficiency in roughly 1 in 11 Esan (9.2%) and 1 in 8 Yoruba (12.5%) individuals, while 29.2% to 37.2% of women carry at least one deficient allele and require quantitative enzyme testing before high-risk drugs. Third, rare non-A- deficient variants across wider African datasets collectively add only 0.45% to 0.67% to the deficient allele pool, demonstrating that clinical testing policy in Nigeria is dominated by G6PD A-.

These genomic projections align closely with clinical phenotypic data from Nigeria. Williams et al. \[5\] documented phenotypic G6PD deficiency in 24.1% of Nigerian males, 6.6% of females, and 15.3% of children overall (16.9% in Yoruba children) using a fluorescent spot test. The present genotype-predicted male prevalence (15.9-20.7%, 95% CIs reaching 22.7-27.6%) overlaps that clinical estimate and reproduces the higher burden in Yoruba individuals. The modestly higher all-person phenotypic prevalence in Williams et al. (15.3% vs. 9.2-12.5% complete genetic deficiency here) is biologically expected: fluorescent spot tests classify a subset of heterozygous females with skewed X-inactivation (\<30% enzyme activity) as phenotypically deficient, whereas Hardy-Weinberg complete deficiency counts only hemizygous males and homozygous females. These results also extend the continental genomic survey of da Rocha et al. \[10\] by supplying exact Nigerian counts, propagated genotype confidence intervals, independent statistical comparisons, and direct 2023 CPIC drug-level actions.

The contrast with a recent hospital report from Awka, Anambra State, which detected zero G6PD A- carriers among 64 P. falciparum-positive patients \[14\], merits careful interpretation. Finding 0/64 in southeast Nigeria diverges sharply from both the 15.9-20.7% allele frequency in Esan and Yoruba and prior Nigerian hospital surveys \[5,7\]. Possible explanations include ethnic variation between Igbo and southwest/south-south Nigerian populations, small sample size, clinical selection of malaria-positive patients (because G6PD A- may confer partial protection against severe P. falciparum malaria \[4\]), or genotyping assay limitations. Rather than contradicting high Nigerian G6PD burden, that discrepancy underscores the urgent need for multi-ethnic Nigerian genomic and enzymatic surveys spanning northern, eastern, and central states, building on African-led frameworks such as H3Africa \[11,12\].

Although G6PD A- dominates Nigerian deficiency, rare African variants remain relevant to molecular diagnostics. In gnomAD v4 African cohorts, canonical West African G6PD A-968 / Betica-Selma (rs76723693, c.968T\>C, p.Leu323Pro) reached 0.27-0.46% (and 1.00% across 1000 Genomes AFR), alongside G6PD Santamaria (c.542A\>T), G6PD Union (c.1360C\>T), and G6PD Mediterranean (c.563C\>T). Because observing zero copies in 309 Nigerian X chromosomes only excludes allele frequencies above 1.19% at 95% confidence, Nigerian molecular laboratories using targeted genotyping panels should include at minimum c.202G\>A, c.968T\>C, c.542A\>T, and c.563C\>T, and rely on quantitative enzyme activity assays whenever genotype and clinical phenotype conflict. The frequency of the uncertain variant rs34193178 (c.1048G\>C, p.Asp350His; ~0.35% in gnomAD Africans) also illustrates that functional biochemical characterization of African G6PD variants remains incomplete.

Translating Table 3 into hospital workflow requires distinguishing qualitative from quantitative testing. Qualitative fluorescent spot tests identify completely deficient males and homozygous females reasonably well, but frequently misclassify heterozygous females with intermediate activity (30-70% of normal) who remain vulnerable to hemolysis from tafenoquine and other high-risk oxidant drugs \[1,19\]. Point-of-care quantitative G6PD biosensors have shown strong diagnostic accuracy in systematic reviews, though supply-chain availability, temperature stability, and staff training remain operational hurdles in Nigerian secondary facilities \[19\]. At the same time, confirming that single low-dose primaquine (0.25 mg/kg) for P. falciparum sits in the CPIC low-to-no-risk tier prevents unnecessary G6PD testing bottlenecks in malaria transmission-blocking campaigns.

Several limitations bound these findings. First, 1000 Genomes includes only two southern Nigerian ethnic groups (ESN and YRI, 309 X chromosomes combined), leaving northern (Hausa, Fulani), eastern (Igbo), and northcentral populations unrepresented in public whole-genome reference panels. Second, gnomAD v4 African cohorts aggregate diverse continental and diaspora African ancestries, and gnomAD genomes overlap 1000 Genomes phase 3 samples, preventing strictly independent genome-level hypothesis testing. Third, no individual-level genotypes or measured enzyme activities were available, so population proportions rely on Hardy-Weinberg equilibrium and a 1:1 sex ratio, and cannot directly quantify the fraction of heterozygous females falling below 30% or 70% enzyme activity thresholds. Fourth, ClinVar pathogenicity assertions evolve as functional evidence accumulates. Fifth, clinical hemolytic risk depends not only on G6PD genotype but also on drug dose, concomitant oxidant exposures, concurrent infection, and baseline hemoglobin. Finally, this study did not perform a health-economic analysis and therefore makes no claims regarding program cost-effectiveness.

**5. Conclusions**

Public reference genomes indicate that G6PD A- (rs1050828, c.202G\>A) accounts for virtually all predicted G6PD deficiency in Esan and Yoruba populations in Nigeria, at frequencies significantly above wider African reference averages. Projected complete genetic deficiency affects roughly 1 in 11 Esan and 1 in 8 Yoruba individuals, while roughly one-third of women carry at least one deficient allele. These estimates support a clear, selective testing policy: mandate prior G6PD testing before high-risk oxidant drugs (radical-cure primaquine, tafenoquine, rasburicase, dapsone, methylene blue, pegloticase, and toluidine blue), deploy quantitative enzyme assays for female patients, and administer single low-dose primaquine (0.25 mg/kg) for P. falciparum without waiting for G6PD testing. Prospective multi-ethnic Nigerian cohorts pairing quantitative enzyme measurements with clinical prescribing outcomes are the essential next step.

**6. Future perspective**

Over the next 5 to 10 years, clinical G6PD pharmacogenomics in Nigeria is likely to shift from sporadic hospital-based qualitative screening toward integrated point-of-care quantitative testing and locally validated pharmacogene panels. Expanding whole-genome sequencing across underrepresented Nigerian ethnic groups in northern, eastern, and central regions will resolve regional heterogeneity in both G6PD A- and rarer African alleles such as A-968 (Betica-Selma) and Santamaria, while biochemical assays will clarify uncertain ClinVar variants such as c.1048G\>C. As quantitative handheld G6PD biosensors become more affordable and stable in tropical climates, embedding genotype- and activity-guided decision support into Nigerian malaria elimination programs and tertiary oncology and infectious-disease clinics will reduce preventable drug-induced hemolysis without delaying low-risk antimalarial therapy.

**Article Highlights**

- **Dominant Nigerian allele:** G6PD A- (rs1050828, c.202G\>A, p.Val68Met) was the sole deficient variant observed in Nigerian 1000 Genomes cohorts (ESN: 15.9% \[23/145\]; YRI: 20.7% \[34/164\]; pooled: 18.4% \[57/309\]).

- **Higher than wider African averages:** Pooled Nigerian G6PD A- frequency significantly exceeded both non-Nigerian 1000 Genomes Africans (11.2% \[78/694\]; P = 0.0026) and gnomAD v4 African exomes (13.1% \[3,458/26,398\]; P = 0.0084).

- **Small rare-variant increment:** Eighteen non-A- deficient variants in gnomAD v4 African cohorts, led by West African G6PD A-968 / Betica-Selma (c.968T\>C, p.Leu323Pro on MANE Select NM_001042351.3) and G6PD Santamaria (c.542A\>T), added only +0.45% (exomes) to +0.67% (genomes).

- **Substantial predicted clinical burden:** Complete genetic deficiency is predicted in 9.2% (6.0-13.9%) of Esan and 12.5% (8.8-17.6%) of Yoruba individuals, while 29.2% to 37.2% of women carry at least one deficient allele.

- **Selective testing policy:** Prior G6PD testing is warranted before CPIC high-risk drugs (radical-cure primaquine, tafenoquine, rasburicase, dapsone, methylene blue, pegloticase, toluidine blue), using quantitative assays in females; single low-dose primaquine (0.25 mg/kg) for P. falciparum does not require prior testing.

**Data & Code Availability**

All variant tables, summary statistics, and reproducible analysis scripts are available at https://github.com/Ifenuel/g6pd-nigeria-drug-safety.

**References**

*Papers of special note have been highlighted as: \* of interest; \*\* of considerable interest.*

**1.** Gammal RS, Pirmohamed M, Somogyi AA, et al. Expanded Clinical Pharmacogenetics Implementation Consortium guideline for medication use in the context of G6PD genotype. Clin Pharmacol Ther. 2023;113(5):973-985. doi:10.1002/cpt.2735 **\[\*\*\]**

*\*\* Primary clinical pharmacogenomic guideline defining G6PD drug-risk tiers and dose-specific primaquine recommendations.*

**2.** Luzzatto L, Bancone G, Dugue PA, et al. New WHO classification of genetic variants causing G6PD deficiency. Bull World Health Organ. 2024;102(8):615-617. doi:10.2471/BLT.23.291224 **\[\*\]**

*\* Updated WHO framework for classifying G6PD variants by median enzyme activity and hemolytic risk.*

**3.** Howes RE, Piel FB, Patil AP, et al. G6PD deficiency prevalence and estimates of affected populations in malaria endemic countries: a geostatistical model-based map. PLoS Med. 2012;9(11):e1001339. doi:10.1371/journal.pmed.1001339

**4.** Liang XY, Chen JT, Ma YB, et al. Evidence of positively selected G6PD A- allele reduces risk of Plasmodium falciparum infection in African population on Bioko Island. Mol Genet Genomic Med. 2020;8(2):e1061. doi:10.1002/mgg3.1061

**5.** Williams O, Gbadero D, Edowhorhu G, et al. Glucose-6-phosphate dehydrogenase deficiency in Nigerian children. PLoS One. 2013;8(7):e68800. doi:10.1371/journal.pone.0068800 **\[\*\*\]**

*\*\* Largest hospital-based phenotypic survey of G6PD deficiency across multiple Nigerian ethnic groups, providing direct clinical benchmarks for these genomic projections.*

**6.** Vidavalur R, Ezeaka VC, Bhutani VK. Estimated disease burden and lost economic productivity due to glucose-6-phosphate dehydrogenase deficiency in Nigerian newborns. Semin Perinatol. 2021;45(1):151360. doi:10.1016/j.semperi.2020.151360

**7.** Okoli CA, Wamu DI, Deffi F, Leshak PD. Evaluation of the impact of malaria and erythrocyte G6PD deficiency on anaemia outcomes among children in Jos Northcentral Nigeria. BMC Res Notes. 2026;19(1):174. doi:10.1186/s13104-026-07658-0

**8.** Taleb M, Brahim AT, Yebouk C, et al. Epidemiology of glucose-6-phosphate dehydrogenase deficiency in 10 malaria-endemic countries in sub-Saharan Africa: a systematic review. Pan Afr Med J. 2025;50:7. doi:10.11604/pamj.2025.50.7.45066

**9.** Benz U, Junnila A, Muller GC, Schlagenhauf P, Rothe C, Schwarz M. CYP3A and CYP2D6 variability in antimalarial pharmacokinetics and pharmacogenetics across populations: a narrative review. Malar J. 2026;25(1):368. doi:10.1186/s12936-026-06181-8

**10.** da Rocha JEB, Othman H, Tiemessen CT, et al. G6PD distribution in sub-Saharan Africa and potential risks of using chloroquine/hydroxychloroquine based treatments for COVID-19. Pharmacogenomics J. 2021;21(6):649-656. doi:10.1038/s41397-021-00242-8 **\[\*\*\]**

*\*\* Foundational continental genomic analysis demonstrating intra-country ethnic heterogeneity in African G6PD variants.*

**11.** Choudhury A, Aron S, Botigue LR, et al. High-depth African genomes inform human migration and health. Nature. 2020;586(7831):741-748. doi:10.1038/s41586-020-2859-7

**12.** Sitabule BR, Othman H, Choudhury A, Twesigomwe D, Hanchard NA. Promoting pharmacogenomics in Africa: perspectives from variation in G6PD and other pharmacogenes. Clin Pharmacol Ther. 2023;113(3):476-479. doi:10.1002/cpt.2816 **\[\*\]**

*\* Key perspective framing G6PD variation within African pharmacogenomic implementation priorities.*

**13.** 1000 Genomes Project Consortium. A global reference for human genetic variation. Nature. 2015;526(7571):68-74. doi:10.1038/nature15393

**14.** Ikegbunam M, Uchechukwu N, Abone H, et al. No G6PD A- (G202A) variant detected among Plasmodium falciparum-positive patients in Awka, Southeast Nigeria: a hospital-based study. MalariaWorld J. 2026;17:4. doi:10.5281/zenodo.18552048

**15.** Dyer SC, Austine-Orimoloye O, Azov AG, et al. Ensembl 2025. Nucleic Acids Res. 2025;53(D1):D948-D957. doi:10.1093/nar/gkae1071

**16.** Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. Nature. 2020;581(7809):434-443. doi:10.1038/s41586-020-2308-7

**17.** Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. Nature. 2024;625(7993):92-100. doi:10.1038/s41586-023-06045-0

**18.** Landrum MJ, Chitipiralla S, Brown GR, et al. ClinVar: improvements to accessing data. Nucleic Acids Res. 2020;48(D1):D835-D844. doi:10.1093/nar/gkz972

**19.** Zailani MAH, Raja Sabudin RZA, Ithnin A, et al. Population screening for glucose-6-phosphate dehydrogenase deficiency using quantitative point-of-care tests: a systematic review. Front Genet. 2023;14:1098828. doi:10.3389/fgene.2023.1098828 **\[\*\]**

*\* Systematic evaluation of quantitative point-of-care G6PD tests needed to safely screen heterozygous females.*
