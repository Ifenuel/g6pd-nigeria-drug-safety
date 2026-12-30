# G6PD testing before oxidant drugs in Nigeria: a genotype-guided decision map from Esan and Yoruba populations

## Abstract

**Objective.** Turn public G6PD genotype data into a practical testing map for Nigerian clinicians and malaria programmes, showing which variants matter, how many people are predicted deficient, and which oxidant drugs need prior testing.

**Design and data.** Prior studies map G6PD across Africa, report Nigerian phenotype prevalence and grade drug risk, but they do not give a single drug-level testing map from Nigerian population genotype counts. I analysed 1000 Genomes phase 3 Esan (ESN, 145 X chromosomes) and Yoruba (YRI, 164 X chromosomes), the combined African group (AFR, 1,003 X chromosomes), and gnomAD v4 African exomes (26,398 X chromosomes) and genomes (30,814 X chromosomes). The Nigerian estimates rest on 309 X chromosomes from two populations, Esan and Yoruba, and do not represent all Nigerian ethnic groups. I selected G6PD coding and splice variants with pathogenic or likely pathogenic ClinVar entries, added the established A and A- alleles, annotated variants with Ensembl VEP, estimated allele frequencies with Wilson 95% confidence intervals, projected genotype proportions under Hardy-Weinberg equilibrium, and mapped the results to the 2023 CPIC drug-risk groups.

**Findings.** G6PD A- (rs1050828, c.202G>A) was the only deficient variant in ESN and YRI. It was present in 23/145 (15.9%, 95% CI 10.8-22.7) and 34/164 (20.7%, 15.2-27.6) X chromosomes, pooled 57/309 (18.4%, 14.5-23.1). The non-deficient A allele was present in 35.2% and 37.8%. The predicted proportion of all people who are deficient, counting deficient males and homozygous deficient females, was 9.2% in Esan and 12.5% in Yoruba, about 1 in 11 and 1 in 8. These figures exclude heterozygous females, who were 26.7% and 32.9% of females and have an uncertain phenotype that needs quantitative testing. In gnomAD African populations, A- was 13.1% in exomes and 11.6% in genomes, and other deficient variants added 0.45-0.67% to the allele frequency.

**Implications.** Standard-dose primaquine for P. vivax, tafenoquine, rasburicase, dapsone, methylene blue, pegloticase and toluidine blue should be preceded by G6PD testing where status is unknown. Single low-dose primaquine for P. falciparum is low risk and does not need testing. Heterozygous females need quantitative enzyme testing before high-risk drugs. These estimates come from two Nigerian populations and need confirmation in larger, multi-ethnic cohorts. This is a decision-support analysis from public data; it does not replace clinical validation or enzyme testing.

**Keywords:** G6PD deficiency, Nigeria, pharmacogenomics, primaquine, tafenoquine, rasburicase, dapsone, drug safety

## Research in context

**Evidence before this study.** A broad map of G6PD variation in sub-Saharan Africa already exists, and Nigerian hospital studies show high deficiency prevalence. The 2023 CPIC guideline grades drug risk by G6PD genotype, but there is no Nigeria-specific, drug-level map that turns genotype counts into testing decisions.

**Added value of this study.** I provide exact A- counts and confidence intervals for the two Nigerian 1000 Genomes populations, projected genotype proportions, and a drug-by-drug testing table for the oxidant drugs used in Nigeria. I also show how little rare deficient variants add to the total in these populations.

**Implications of the available evidence.** About one in eleven Esan and one in eight Yoruba people are predicted deficient. Targeted testing before high-risk drugs, quantitative testing for heterozygous females, and no testing before single low-dose primaquine for P. falciparum is a practical policy mix. The estimates come from small public samples and need confirmation in larger Nigerian cohorts.

## Introduction

The practical question in a Nigerian hospital is simple: which patients should be tested for G6PD before which drug? Glucose-6-phosphate dehydrogenase (G6PD) supplies NADPH to red blood cells and protects them from oxidative damage. Low activity can turn primaquine, rasburicase, dapsone or infection into acute haemolysis. Because the gene is X-linked, deficient males are fully affected, while heterozygous females have two red cell populations and enzyme activity that can range from normal to deficient. The A- allele is common in malaria-endemic Africa and may persist because it lowers the risk of P. falciparum infection (Liang et al., 2020).

G6PD deficiency is common across the malaria belt. A geostatistical model estimated the highest median prevalence in sub-Saharan Africa, with the Arabian Peninsula, and mapped the risk of primaquine-induced haemolysis across endemic countries (Howes et al., 2012). In Nigerian children, a hospital study of 1,122 children found a phenotypic prevalence of 15.3%, with 24.1% in males and 6.6% in females, and a higher prevalence in Yoruba children than in Igbo, Igede or Tiv children (Williams et al., 2013). A later modelling study estimated that symptomatic G6PD deficiency in Nigerian newborns contributes 54,251 disability-adjusted life years and US$309 to US$584 million in lost economic productivity each year (Vidavalur et al., 2021). More recent Nigerian studies still report a high frequency of deficiency among children with malaria anaemia in Jos and call for testing before antimalarial treatment (Okoli et al., 2026), while a systematic review of ten malaria-endemic African countries reported prevalence estimates from below 1% to 23.9% (Taleb et al., 2025).

The clinical problem is now practical. Primaquine is still used for radical cure of P. vivax and P. ovale malaria and as a single low dose to block P. falciparum transmission. Tafenoquine is a longer-acting alternative for radical cure. Rasburicase is used in tumour lysis syndrome, dapsone in leprosy and some skin diseases, and nitrofurantoin in urinary tract infections. Variation in CYP3A and CYP2D6 also changes antimalarial drug exposure across populations (Benz et al., 2026). The 2023 CPIC guideline grades these drugs as high, medium or low-to-no risk in G6PD deficiency and gives genotype-based recommendations (Gammal et al., 2023). The World Health Organization also revised its classification of G6PD variants in 2024 (Luzzatto et al., 2024). Despite these tools, a clinician in Lagos or Akure still lacks a simple Nigerian map that says which G6PD variants matter, how many people carry them, and which drugs need testing.

The broad genetic picture for Africa is known. A study of 458 sub-Saharan African whole genomes plus genotype array data from over 11,000 Africans found substantial G6PD variation, with the A- variant common and with large differences between ethnic groups in the same country (da Rocha et al., 2021). The H3Africa programme has also shown the value of African-led genomics for clinically important variants (Choudhury et al., 2020; Sitabule et al., 2023). Yet Nigeria, which has more than 200 million people and many ethnic groups, is represented in the 1000 Genomes Project by only two populations, Esan and Yoruba. A small hospital study in Awka, southeast Nigeria, examined 64 malaria-positive patients and found no A- variant at all (Ikegbunam et al., 2026), which conflicts with the expected high frequency in the country and shows how local, small samples can mislead.

I therefore asked a focused question: in public genome data from Nigerian and wider African populations, which G6PD variants are actually present, what genotype proportions do they predict, and what does that mean for the drugs a Nigerian clinician uses? I did not set out to repeat the broad African map. I set out to turn existing public data into a drug-specific testing guide for Nigeria, with exact counts and reproducible code.

## Methods

### Data sources

I used the Ensembl REST variation API (release linked to Ensembl 2025, GRCh38) to obtain allele counts and population frequencies for variants in the G6PD gene on chromosome X (X:154,517,825-154,547,584) (Dyer et al., 2025). The populations were 1000 Genomes phase 3 Esan from Edo State, Nigeria (ESN, 145 X chromosomes), Yoruba from Ibadan, Nigeria (YRI, 164 X chromosomes), the combined 1000 Genomes African group (AFR, 1,003 X chromosomes), gnomAD v4 African exomes (26,398 X chromosomes) and gnomAD v4 African genomes (30,814 X chromosomes) (1000 Genomes Project Consortium, 2015; Karczewski et al., 2020; Sun et al., 2024). These data are openly available and de-identified, so no ethics approval was required.

### Variant selection and annotation

I downloaded ClinVar variant records for the G6PD region through Ensembl and kept coding or splice variants whose clinical significance included pathogenic or likely pathogenic (Landrum et al., 2020). I added two established G6PD alleles that are relevant to African populations but have mixed ClinVar entries: the deficient A- allele (rs1050828, c.202G>A) and the non-deficient A allele (rs1050829, c.376A>G). I annotated each variant with Ensembl VEP to obtain the coding and protein changes on the canonical G6PD transcript (ENST00000369620.6). I then kept variants with at least one alternate allele in any of the five populations.

I grouped variants into three classes. Deficient variants had a ClinVar classification of pathogenic or likely pathogenic and are known to reduce G6PD activity. The A allele was classed as non-deficient because c.376A>G alone leaves enzyme activity near normal. Variants with uncertain, conflicting or mixed classifications were kept separately as uncertain and were not counted in the main deficient allele frequency. Linkage disequilibrium between rs1050828 and rs1050829 was obtained from Ensembl for ESN and YRI.

### Allele frequencies and genotype projections

For each population, I calculated the allele frequency of G6PD A- and of all deficient variants combined as the alternate allele count divided by the number of X chromosomes. I calculated 95% confidence intervals using the Wilson method. I compared frequencies between populations with two-sided Fisher exact tests.

To translate allele frequency into people, I assumed Hardy-Weinberg equilibrium and a 1:1 sex ratio. If q is the combined frequency of deficient alleles, the predicted proportion of deficient males is q, the predicted proportion of homozygous deficient females is q squared, and the predicted proportion of heterozygous females is 2q(1-q). Heterozygous females were reported separately because X-linked mosaicism makes their phenotype variable. The overall predicted proportion of affected people was calculated as the average of deficient males and homozygous deficient females.

### Drug-risk mapping

I took the drug-risk groups directly from the 2023 CPIC guideline (Gammal et al., 2023). High-risk drugs should be avoided in people with predicted G6PD deficiency. Medium-risk drugs should be used with caution and monitoring. Low-to-no-risk drugs can be used at standard doses without regard to G6PD status. I kept the drug names and dose categories exactly as the guideline defines them, because primaquine risk depends on the dose and indication. I then stated the testing action that follows for a Nigerian patient with a normal genotype, a predicted deficient genotype, or a heterozygous female genotype. The recommendations describe genotype-predicted risk and do not replace an enzyme activity test when the phenotype is uncertain.

## Results

### What variants are present in Nigerian populations

A total of 25 G6PD variants with pathogenic, likely pathogenic or mixed ClinVar entries had at least one alternate allele in the five populations. Table 1 shows the main variants. In the two Nigerian 1000 Genomes populations, the only deficient variant was G6PD A- (rs1050828, c.202G>A, p.Val68Met). It was present on 23 of 145 X chromosomes in ESN (15.9%, 95% CI 10.8-22.7) and 34 of 164 X chromosomes in YRI (20.7%, 95% CI 15.2-27.6). The pooled frequency was 57/309 (18.4%, 95% CI 14.5-23.1). The difference between ESN and YRI was not statistically significant (Fisher exact P = .305).

The non-deficient G6PD A variant (rs1050829, c.376A>G, p.Asn126Asp) was common in both groups, at 51/145 (35.2%) in ESN and 62/164 (37.8%) in YRI. The two variants were in strong linkage disequilibrium in both populations (D' = 0.999991 in ESN and 0.999995 in YRI; r squared = 0.295 in ESN and 0.423 in YRI), which is consistent with the A- allele carrying c.202G>A on the c.376A>G background. No other deficient G6PD variant was seen in ESN or YRI. In particular, G6PD Mediterranean (rs5030868, c.563C>T), G6PD c.1106T>C (rs76723693) and G6PD c.542A>T (rs5030872) were absent from both Nigerian groups.

![G6PD A- allele frequency](figures/fig1_a_minus_frequency.png)

**Figure 1.** Frequency of the G6PD A- allele (rs1050828, c.202G>A) in Esan (ESN), Yoruba (YRI), the pooled Nigerian sample, the broader 1000 Genomes African group (AFR), and gnomAD v4 African exomes and genomes. Points show allele frequencies and horizontal lines are Wilson 95% confidence intervals. Filled circles mark ESN and YRI, the diamond marks the pooled Nigerian estimate, and open circles mark the wider African samples. Numbers at right show the frequency and count for each group.

In the wider African data, G6PD A- remained the dominant deficient allele, at 135/1,003 (13.5%) in 1000G AFR, 3,458/26,398 (13.1%) in gnomAD African exomes and 3,566/30,814 (11.6%) in gnomAD African genomes. YRI had a higher A- frequency than gnomAD African exomes (20.7% versus 13.1%, Fisher exact P = .007), while ESN did not differ from gnomAD African exomes (15.9% versus 13.1%, P = .323). Several rare pathogenic or likely pathogenic variants appeared in gnomAD African populations but not in ESN or YRI (Table 1 and Figure 2). The most frequent were c.1106T>C (rs76723693, p.Leu369Pro), at 70/26,401 (0.27%) in exomes and 142/31,208 (0.46%) in genomes, and c.542A>T (rs5030872, p.Asp181Val), at 23/26,402 (0.09%) and 38/30,751 (0.12%). G6PD Mediterranean was rare, at 8/26,401 (0.03%) in exomes and 4/30,815 (0.01%) in genomes. One variant with a mixed uncertain and likely pathogenic classification, c.1186G>C (rs34193178, p.Asp396His), was more common, at 0.35% in exomes and 0.36% in genomes, but I did not count it as deficient in the main analysis. Together, all pathogenic or likely pathogenic variants other than A- added only 0.45% to the deficient allele frequency in gnomAD African exomes and 0.67% in genomes. The combined deficient allele frequency was therefore 13.5% in exomes and 12.2% in genomes, compared with 13.1% and 11.6% for A- alone.

Table 1. Main G6PD variants detected in Nigerian 1000 Genomes populations and gnomAD v4 African populations.

| Variant (rsID) | HGVS change | Class | ESN (n = 145) | YRI (n = 164) | gnomAD AFR exomes | gnomAD AFR genomes |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| rs1050828 | c.202G>A (p.Val68Met) | Deficient (A-) | 15.86% (23) | 20.73% (34) | 13.10% (3,458) | 11.57% (3,566) |
| rs1050829 | c.376A>G (p.Asn126Asp) | Non-deficient (A) | 35.17% (51) | 37.80% (62) | 32.55% (8,593) | 31.31% (9,597) |
| rs76723693 | c.1106T>C (p.Leu369Pro) | Deficient | 0 | 0 | 0.27% (70) | 0.46% (142) |
| rs5030872 | c.542A>T (p.Asp181Val) | Deficient | 0 | 0 | 0.09% (23) | 0.12% (38) |
| rs5030868 | c.563C>T (p.Ser188Phe) | Deficient (Mediterranean) | 0 | 0 | 0.03% (8) | 0.01% (4) |
| rs398123546 | c.1498C>T (p.Arg500Cys) | Deficient | 0 | 0 | 0.02% (6) | 0.04% (11) |
| rs137852318 | c.982G>C (p.Asp328His) | Deficient | 0 | 0 | 0.01% (2) | 0.01% (3) |
| rs138687036 | c.241C>T (p.Arg81Cys) | Deficient | 0 | 0 | 0 | 0.01% (2) |
| rs782674059 | c.187G>A (p.Glu63Lys) | Deficient | 0 | 0 | 0.01% (2) | 0.01% (2) |
| rs34193178 | c.1186G>C (p.Asp396His) | Uncertain | 0 | 0 | 0.35% (93) | 0.36% (111) |
| rs781948754 | c.697G>A (p.Val233Ile) | Uncertain | 0 | 0 | 0.02% (4) | 0.02% (5) |

Note. Percentages are alternate allele frequencies; numbers in parentheses are alternate allele counts. ESN and YRI denominators are the 145 and 164 X chromosomes available for rs1050828. gnomAD denominators differ slightly by variant because of genotype missingness; exact counts and denominators for every variant are in `data/variant_table.csv`. Fourteen additional rare variants (eleven pathogenic or likely pathogenic and three with uncertain or mixed classifications) each had one or two copies in gnomAD African populations and are listed in the data file. Deficient means a ClinVar pathogenic or likely pathogenic classification known to reduce G6PD activity. Uncertain means mixed or uncertain ClinVar entries that were not counted in the main deficient frequency.

![Rare G6PD variants in gnomAD African populations](figures/fig3_rare_variants.png)

**Figure 2.** Rare G6PD variants detected in gnomAD v4 African exomes and genomes. Points show allele frequencies on a log scale; circles are exomes and squares are genomes. Variants marked with an asterisk have mixed or uncertain ClinVar classifications and were not counted in the main deficient allele frequency. Only the twelve most frequent non-A- variants are shown. The full list is in the data file.

### What the allele counts predict for people

Applying Hardy-Weinberg proportions to the Nigerian allele counts gave the genotype estimates in Figure 3 and Table 2. In ESN, with q = 0.1586, 15.9% of males were predicted deficient, 2.5% of females were predicted homozygous deficient, and 26.7% of females were predicted heterozygous. In YRI, with q = 0.2073, the corresponding estimates were 20.7% of males, 4.3% of females and 32.9% of females. The predicted proportion of all people who are deficient, counting deficient males and homozygous deficient females, was 9.2% in ESN and 12.5% in YRI, or about 1 in 11 and 1 in 8. In the pooled Nigerian sample (q = 0.1845), the estimates were 18.4% of males, 3.4% of homozygous deficient females, 30.1% of heterozygous females and 10.9% of all people predicted deficient.

![Predicted G6PD phenotypes](figures/fig2_predicted_phenotypes.png)

**Figure 3.** Predicted G6PD genotype proportions in Esan (ESN) and Yoruba (YRI) populations under Hardy-Weinberg equilibrium. Each row compares the predicted percentage in Esan (grey circles) and Yoruba (black squares), and the line joins the two estimates. The rows show deficient males, homozygous deficient females, heterozygous females with variable phenotype, and all people predicted deficient (deficient males plus homozygous deficient females, averaged over a 1:1 sex ratio). Estimates were derived from G6PD A- allele counts because no other deficient variant was observed in ESN or YRI.

Table 2. Predicted G6PD genotype proportions in Nigerian 1000 Genomes populations.

| Group | Deficient allele frequency (95% CI) | Deficient males | Homozygous deficient females | Heterozygous females | All predicted deficient |
| --- | ---: | ---: | ---: | ---: | ---: |
| Esan (ESN) | 15.9% (10.8-22.7) | 15.9% | 2.5% | 26.7% | 9.2% |
| Yoruba (YRI) | 20.7% (15.2-27.6) | 20.7% | 4.3% | 32.9% | 12.5% |
| Pooled Nigerian | 18.4% (14.5-23.1) | 18.4% | 3.4% | 30.1% | 10.9% |

Note. Estimates assume Hardy-Weinberg equilibrium, a 1:1 sex ratio and that G6PD A- is the only deficient allele, which was true for ESN and YRI. Heterozygous females have variable enzyme activity because of X-linked mosaicism and need quantitative testing for clinical decisions. The all predicted deficient column counts deficient males and homozygous deficient females and excludes heterozygous females.

### What the map means for drug decisions

Table 3 translates these genotype estimates into drug decisions using the 2023 CPIC guideline. For people with a predicted deficient genotype, high-risk drugs should be avoided. These are dapsone, methylene blue, pegloticase, primaquine at standard or higher radical-cure doses (0.25-0.5 mg/kg daily for 14 days), rasburicase, tafenoquine and toluidine blue. Nitrofurantoin and medium-dose primaquine (0.75 mg/kg or 45 mg once weekly for 8 weeks) carry medium risk and need caution with monitoring. Single low-dose primaquine (0.25 mg/kg) for P. falciparum gametocytocidal use is in the low-to-no-risk group, as are chloroquine, hydroxychloroquine, quinine and sulfamethoxazole.

Table 3. Clinically important G6PD drug-risk groups and testing action for Nigerian patients.

| Risk group | Drugs and doses | Action in predicted deficient genotype | Action in heterozygous females | Nigerian testing implication |
| --- | --- | --- | --- | --- |
| High risk | Dapsone, methylene blue, pegloticase, primaquine 0.25-0.5 mg/kg daily for 14 days, rasburicase, tafenoquine, toluidine blue | Avoid | Measure quantitative G6PD activity before use | Test before high-risk drug use if status is unknown |
| Medium risk | Nitrofurantoin, primaquine 0.75 mg/kg or 45 mg once weekly for 8 weeks | Use with caution and monitor for anaemia | Measure quantitative activity if clinically needed | Counsel and monitor; test if available |
| Low-to-no risk | Single low-dose primaquine 0.25 mg/kg for P. falciparum, chloroquine, hydroxychloroquine, quinine, sulfamethoxazole | Use at standard dose | Use at standard dose | No G6PD test needed before single low-dose primaquine for P. falciparum |

Note. Risk groups and doses follow the 2023 CPIC guideline (Gammal et al., 2023). They describe genotype-predicted risk in people with G6PD deficiency. Heterozygous females have variable enzyme activity and require quantitative testing for decisions about high-risk drugs. Single low-dose primaquine is used for P. falciparum transmission blocking; standard-dose primaquine for P. vivax or P. ovale radical cure is high risk.

Because the predicted prevalence of deficiency is high, about 1 in 11 Esan and 1 in 8 Yoruba people, a Nigerian hospital that uses high-risk drugs without testing will expose a substantial number of patients to avoidable haemolysis. At the same time, the low-risk placement of single low-dose primaquine means that malaria programmes can use this transmission-blocking dose without waiting for G6PD testing, provided the dose and indication match the guideline. The genotype map therefore supports selective testing: test before high-risk drugs, use quantitative testing for heterozygous females, and do not let G6PD status block single low-dose primaquine for P. falciparum.

### A clinic pathway for testing

Figure 4 turns Table 3 into a simple clinic pathway. The first step is to identify the oxidant drug and dose. Low-to-no-risk drugs, such as single low-dose primaquine for P. falciparum at 0.25 mg/kg, do not need a G6PD test. Medium-risk drugs, such as nitrofurantoin, need caution and monitoring for anaemia. High-risk drugs, such as standard-dose primaquine for P. vivax, tafenoquine, rasburicase or dapsone, need G6PD status before treatment. If status is unknown, test first. A normal result supports standard use. A predicted deficient genotype means avoid the high-risk drug and choose an alternative. A heterozygous female result is uncertain, so quantitative enzyme testing is needed before a high-risk drug.

![Clinical decision pathway for G6PD testing before oxidant drugs](figures/fig4_decision_pathway.png)

**Figure 4.** Clinical decision pathway for G6PD testing before oxidant drugs in Nigeria. The pathway follows the 2023 CPIC risk groups in Table 3. Low-to-no-risk drugs include single low-dose primaquine 0.25 mg/kg for P. falciparum, chloroquine, hydroxychloroquine, quinine and sulfamethoxazole. Medium-risk drugs include nitrofurantoin and primaquine 0.75 mg/kg or 45 mg once weekly for 8 weeks. High-risk drugs include standard-dose primaquine 0.25-0.5 mg/kg daily for 14 days, tafenoquine, rasburicase, dapsone, methylene blue, pegloticase and toluidine blue. The pathway is a triage aid and does not replace quantitative enzyme testing when the result will change treatment.

Table 4. Expected number of people in each G6PD group per 100,000 in Esan and Yoruba populations.

| Group | Deficient males | Homozygous deficient females | Heterozygous females | All predicted deficient |
| --- | ---: | ---: | ---: | ---: |
| Esan (ESN) | 15,862 | 2,516 | 26,692 | 9,189 |
| Yoruba (YRI) | 20,732 | 4,298 | 32,867 | 12,515 |
| Pooled Nigerian | 18,447 | 3,403 | 30,088 | 10,925 |

Note. Values are rounded from the proportions in Table 2 and assume a population of 100,000 with a 1:1 sex ratio. They are planning estimates, not observed counts. The all predicted deficient column counts deficient males and homozygous deficient females and excludes heterozygous females.

## Discussion

### What this paper changes

This paper does not report a new variant or a new biological mechanism. It answers a decision question: in Nigerian populations, who is likely to be G6PD deficient, and which drugs should trigger a test? The answer is narrow enough to use. G6PD A- was the only deficient variant detected in Esan and Yoruba, about one in eleven Esan and one in eight Yoruba people were predicted deficient, and roughly a quarter to a third of females were predicted heterozygous. The drug map follows directly from those numbers.

These estimates agree with the clinical literature. Williams et al. (2013) found a phenotypic deficiency prevalence of 24.1% in Nigerian males and 6.6% in females, with 16.9% in Yoruba children, using a fluorescent spot test. My predicted male frequencies of 15.9-20.7% are in the same range, and the higher value in Yoruba than in Esan matches the higher prevalence reported for Yoruba children. My predicted all-person prevalence of 9.2-12.5% is somewhat lower than the 15.3% in that clinical sample. The difference is expected for several reasons. The fluorescent spot test detects some heterozygous females with low activity, my estimates assume Hardy-Weinberg equilibrium, the 1000 Genomes sample is small (309 X chromosomes in the two Nigerian groups), and the clinical sample included children from several ethnic groups with different prevalence estimates. The estimates should therefore be read as genotype predictions with confidence intervals, not as a new national prevalence survey.

The result also fits the broader African map of da Rocha et al. (2021), which showed that A- is common across sub-Saharan Africa and that allele frequencies differ substantially between ethnic groups within one country. I extend that picture in three ways. I give exact counts for the two Nigerian populations in the 1000 Genomes Project, I show that rare pathogenic variants contribute little to the total in these groups, and I turn the frequencies into drug-specific decisions using the current CPIC guideline. This translation is the practical contribution. A clinician does not need a list of 25 variants to make a decision; the clinician needs to know that A- is the main allele in Nigeria, that about one in ten people are predicted deficient, and that testing should be targeted to high-risk drugs.

Rare variants still matter. In gnomAD African populations, variants such as c.1106T>C (p.Leu369Pro), c.542A>T (p.Asp181Val), G6PD Mediterranean (c.563C>T) and c.1498C>T (p.Arg500Cys) were each below 0.5% but together added about 0.45-0.67% to the deficient allele frequency. A testing strategy that only looks for A- would miss these alleles. In ESN and YRI none were observed, but the sample is too small to exclude them at low frequency. Clinical laboratories that use targeted genotyping should include the common African deficient variants and, where the phenotype is discordant, use enzyme activity testing or sequencing. The uncertain variant c.1186G>C (p.Asp396His) was more common at about 0.35%, but its mixed classification means it cannot yet be counted as deficient. This is a reminder that ClinVar classifications are not final and that functional data are needed for many G6PD variants.

The Nigerian hospital study from Awka reported no A- variant among 64 malaria-positive patients (Ikegbunam et al., 2026). My results predict that about 16-21% of X chromosomes in Yoruba and Esan carry A-, so finding none in 64 patients from Anambra is surprising. Possible explanations include a small sample, ethnic differences between Igbo and Yoruba or Esan populations, and selection of malaria-positive patients. It is also possible that the assay or sample handling affected detection. The finding should not be generalised to Nigeria as a whole, and it strengthens the case for larger, community-based genomic surveys across Nigerian ethnic groups. The H3Africa experience shows that African-led sequencing can fill such gaps (Choudhury et al., 2020; Sitabule et al., 2023), but Nigerian ethnic groups remain under-represented in global reference panels.

The drug recommendations need careful reading. CPIC classifies single low-dose primaquine at 0.25 mg/kg as low-to-no risk and gives a strong recommendation that it can be used without regard to G6PD phenotype. Standard-dose primaquine for P. vivax or P. ovale radical cure and tafenoquine are high risk, and tafenoquine requires a quantitative G6PD activity of at least 70% of normal. Rasburicase and dapsone are also high risk. Heterozygous females require quantitative testing before high-risk drugs because their enzyme activity can be normal or deficient. Quantitative point-of-care tests are available, but their performance and access in Nigeria need attention (Zailani et al., 2023). The map in Table 3 is therefore a triage tool for clinicians and malaria programmes, not a replacement for enzyme testing when the result will change treatment.

### Limits and next steps

The main limits are sample size and scope. The 1000 Genomes data include only Esan and Yoruba populations, with 145 and 164 X chromosomes, and gnomAD African data pool people from several regions. I had no individual-level genotypes or enzyme activity, so the genotype proportions rest on Hardy-Weinberg assumptions; a 1:1 sex ratio and random mating are reasonable for population projections but may not hold in every community. ClinVar classifications change over time, and some G6PD variants have conflicting entries. Drug risk also depends on dose, indication, infection, other oxidant drugs and individual factors. Finally, I did not measure enzyme activity, so the predicted phenotypes are not clinical diagnoses.

The analysis is traceable and reproducible: every count comes from open data, the code is public, and the map can be rerun when reference releases update. The next step is not more modelling from the same small sample. It is a Nigerian cohort with quantitative G6PD testing and a wider set of ethnic groups, so that predicted deficiency can be checked against measured enzyme activity and linked to clinical outcomes. Until then, the map is a triage tool for decisions about testing, not a substitute for it.

In conclusion, public genomic data place most predicted G6PD deficiency in Esan and Yoruba on a single allele, G6PD A-, and predict that about one in eleven Esan and one in eight Yoruba people are deficient. That is enough to support a simple testing policy: test before high-risk oxidant drugs, quantify activity in heterozygous females, and use single low-dose primaquine for P. falciparum without G6PD testing. Whether this map improves clinical outcomes is the next question, and it needs prospective Nigerian data.

## Declarations

**Ethics approval and consent to participate.** This study used publicly available, de-identified summary data from the 1000 Genomes Project, gnomAD, ClinVar and Ensembl. No individual-level data were accessed and no ethics approval was required.

**Consent for publication.** Not applicable.

**Availability of data and materials.** All data and analysis scripts are available in the public GitHub repository: https://github.com/Ifenuel/g6pd-nigeria-drug-safety. The four figures can be regenerated with `scripts/make_figures.py` and `scripts/make_decision_figure.py`.

**Code availability.** Analysis and figure scripts are in the same repository under `scripts/`.

**Competing interests.** The author declares no competing interests.

**Funding.** This research received no specific grant from any funding agency in the public, commercial or not-for-profit sectors.

**Authors' contributions.** Emmanuel Ifeoluwa Awoyo conceived the study, extracted and analysed the data, created the figures and tables, and wrote the manuscript. He approved the final version.

**Acknowledgements.** The author thanks the 1000 Genomes Project, the Genome Aggregation Database (gnomAD), ClinVar, Ensembl and the Clinical Pharmacogenetics Implementation Consortium for making their data and guidelines openly available.

## References

1000 Genomes Project Consortium. (2015). A global reference for human genetic variation. *Nature, 526*(7571), 68-74. https://doi.org/10.1038/nature15393

Benz, U., Junnila, A., Müller, G. C., Schlagenhauf, P., Rothe, C., & Schwarz, M. (2026). CYP3A and CYP2D6 variability in antimalarial pharmacokinetics and pharmacogenetics across populations: A narrative review. *Malaria Journal, 25*(1), 368. https://doi.org/10.1186/s12936-026-06181-8

Choudhury, A., Aron, S., Botigué, L. R., Sengupta, D., Botha, G., Bensellak, T., Wells, G., Kumuthini, J., Shriner, D., Fakim, Y. J., Ghoorah, A. W., Dareng, E., Odia, T., Falola, O., Adebiyi, E., Hazelhurst, S., Mazandu, G., Nyangiri, O. A., Mbiyavanga, M., ... Hanchard, N. A. (2020). High-depth African genomes inform human migration and health. *Nature, 586*(7831), 741-748. https://doi.org/10.1038/s41586-020-2859-7

da Rocha, J. E. B., Othman, H., Tiemessen, C. T., Botha, G., Ramsay, M., Masimirembwa, C., Adebamowo, C., Choudhury, A., Brandenburg, J. T., Matshaba, M., Simo, G., Gamo, F. J., & Hazelhurst, S. (2021). G6PD distribution in sub-Saharan Africa and potential risks of using chloroquine/hydroxychloroquine based treatments for COVID-19. *The Pharmacogenomics Journal, 21*(6), 649-656. https://doi.org/10.1038/s41397-021-00242-8

Dyer, S. C., Austine-Orimoloye, O., Azov, A. G., Barba, M., Barnes, I., Barrera-Enriquez, V. P., Becker, A., Bennett, R., Beracochea, M., Berry, A., Bhai, J., Bhurji, S. K., Boddu, S., Branco Lins, P. R., Brooks, L., Ramaraju, S. B., Campbell, L. I., Martinez, M. C., Charkhchi, M., ... Yates, A. D. (2025). Ensembl 2025. *Nucleic Acids Research, 53*(D1), D948-D957. https://doi.org/10.1093/nar/gkae1071

Gammal, R. S., Pirmohamed, M., Somogyi, A. A., Morris, S. A., Formea, C. M., Elchynski, A. L., Oshikoya, K. A., McLeod, H. L., Haidar, C. E., Whirl-Carrillo, M., Klein, T. E., Caudle, K. E., & Relling, M. V. (2023). Expanded Clinical Pharmacogenetics Implementation Consortium guideline for medication use in the context of G6PD genotype. *Clinical Pharmacology & Therapeutics, 113*(5), 973-985. https://doi.org/10.1002/cpt.2735

Howes, R. E., Piel, F. B., Patil, A. P., Nyangiri, O. A., Gething, P. W., Dewi, M., Hogg, M. M., Battle, K. E., Padilla, C. D., Baird, J. K., & Hay, S. I. (2012). G6PD deficiency prevalence and estimates of affected populations in malaria endemic countries: A geostatistical model-based map. *PLoS Medicine, 9*(11), e1001339. https://doi.org/10.1371/journal.pmed.1001339

Ikegbunam, M., Uchechukwu, N., Abone, H., Grace, A. E., Ezeunala, M., Joy, N., Immaculata, N. C., Igwe, J. O., Okeke, O., Nworji, F., & Ihekwereme, P. (2026). No G6PD A- (G202A) variant detected among *Plasmodium falciparum*-positive patients in Awka, Southeast Nigeria: A hospital-based study. *MalariaWorld Journal, 17*, 4. https://doi.org/10.5281/zenodo.18552048

Karczewski, K. J., Francioli, L. C., Tiao, G., Cummings, B. B., Alföldi, J., Wang, Q., Collins, R. L., Laricchia, K. M., Ganna, A., Birnbaum, D. P., Gauthier, L. D., Brand, H., Solomonson, M., Watts, N. A., Rhodes, D., Singer-Berk, M., England, E. M., Seaby, E. G., Kosmicki, J. A., ... MacArthur, D. G. (2020). The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature, 581*(7809), 434-443. https://doi.org/10.1038/s41586-020-2308-7

Landrum, M. J., Chitipiralla, S., Brown, G. R., Chen, C., Gu, B., Hart, J., Hoffman, D., Jang, W., Kaur, K., Liu, C., Lyoshin, V., Maddipatla, Z., Maiti, R., Mitchell, J., O'Leary, N., Riley, G. R., Shi, W., Zhou, G., Schneider, V., ... Kattman, B. L. (2020). ClinVar: Improvements to accessing data. *Nucleic Acids Research, 48*(D1), D835-D844. https://doi.org/10.1093/nar/gkz972

Liang, X. Y., Chen, J. T., Ma, Y. B., Huang, H. Y., Xie, D. D., Monte-Nguba, S. M., Ehapo, C. S., Eyi, U. M., Zheng, Y. Z., Liu, X. Z., Zha, G. C., Lin, L. Y., Chen, W. Z., Zhou, X., & Lin, M. (2020). Evidence of positively selected G6PD A- allele reduces risk of *Plasmodium falciparum* infection in African population on Bioko Island. *Molecular Genetics & Genomic Medicine, 8*(2), e1061. https://doi.org/10.1002/mgg3.1061

Luzzatto, L., Bancone, G., Dugué, P. A., Jiang, W., Minucci, A., Nannelli, C., Pfeffer, D., Prchal, J., Sirdah, M., Sodeinde, O., Vulliamy, T., Wanachiwanawin, W., Cunningham, J., & Bosman, A. (2024). New WHO classification of genetic variants causing G6PD deficiency. *Bulletin of the World Health Organization, 102*(8), 615-617. https://doi.org/10.2471/BLT.23.291224

Okoli, C. A., Wamu, D. I., Deffi, F., & Leshak, P. D. (2026). Evaluation of the impact of malaria and erythrocyte G6PD deficiency on anaemia outcomes among children in Jos Northcentral Nigeria. *BMC Research Notes, 19*(1), 174. https://doi.org/10.1186/s13104-026-07658-0

Sitabule, B. R., Othman, H., Choudhury, A., Twesigomwe, D., & Hanchard, N. A. (2023). Promoting pharmacogenomics in Africa: Perspectives from variation in G6PD and other pharmacogenes. *Clinical Pharmacology & Therapeutics, 113*(3), 476-479. https://doi.org/10.1002/cpt.2816

Sun, K. Y., Bai, X., Chen, S., Bao, S., Zhang, C., Kapoor, M., Backman, J., Joseph, T., Maxwell, E., Mitra, G., Gorovits, A., Mansfield, A., Boutkov, B., Gokhale, S., Habegger, L., Marcketta, A., Locke, A. E., Ganel, L., Hawes, A., ... Balasubramanian, S. (2024). A deep catalogue of protein-coding variation in 983,578 individuals. *Nature, 631*(8021), 583-592. https://doi.org/10.1038/s41586-024-07556-0

Taleb, M., Brahim, A. T., Yebouk, C., Khairy, T., Ishagh, B., Lyoussi, B., & Ghaber, S. M. (2025). Epidemiology of glucose-6-phosphate dehydrogenase deficiency in 10 malaria-endemic countries in sub-Saharan Africa: A systematic review. *The Pan African Medical Journal, 50*, 7. https://doi.org/10.11604/pamj.2025.50.7.45066

Vidavalur, R., Ezeaka, V. C., & Bhutani, V. K. (2021). Estimated disease burden and lost economic productivity due to glucose-6-phosphate dehydrogenase deficiency in Nigerian newborns. *Seminars in Perinatology, 45*(1), 151360. https://doi.org/10.1016/j.semperi.2020.151360

Williams, O., Gbadero, D., Edowhorhu, G., Brearley, A., Slusher, T., & Lund, T. C. (2013). Glucose-6-phosphate dehydrogenase deficiency in Nigerian children. *PLoS ONE, 8*(7), e68800. https://doi.org/10.1371/journal.pone.0068800

Zailani, M. A. H., Raja Sabudin, R. Z. A., Ithnin, A., Alauddin, H., Sulaiman, S. A., Ismail, E., & Othman, A. (2023). Population screening for glucose-6-phosphate dehydrogenase deficiency using quantitative point-of-care tests: A systematic review. *Frontiers in Genetics, 14*, 1098828. https://doi.org/10.3389/fgene.2023.1098828
