"""Compute G6PD allele frequencies and predicted genotype proportions from variant_table.csv."""
import csv, json, math
from collections import OrderedDict

rows = list(csv.DictReader(open('data/variant_table.csv')))
pops = OrderedDict([
    ('ESN', ('ESN_alt_count', 'ESN_total')),
    ('YRI', ('YRI_alt_count', 'YRI_total')),
    ('AFR_1000G', ('AFR1000G_alt_count', 'AFR1000G_total')),
    ('AFR_gnomAD_exome', ('gnomADe_AFR_alt', 'gnomADe_AFR_total')),
    ('AFR_gnomAD_genome', ('gnomADg_AFR_alt', 'gnomADg_AFR_total')),
])
fixed_n = {'ESN': 145, 'YRI': 164}

def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return float('nan'), float('nan')
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0, centre - half), min(1, centre + half)

def fisher(a, b, c, d):
    n = a + b + c + d
    def logcomb(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    def prob(x):
        return math.exp(logcomb(a + c, x) + logcomb(b + d, a + b - x) - logcomb(n, a + b))
    lo = max(0, a + b - (b + d))
    hi = min(a + b, a + c)
    obs = prob(a)
    return min(1.0, sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= obs + 1e-12))

def counts(r, key):
    kcol, ncol = pops[key]
    k = int(r[kcol]) if r[kcol] else 0
    n = int(r[ncol]) if r[ncol] else 0
    if key in fixed_n and n == 0:
        n = fixed_n[key]
    return k, n

summary = []
for short in pops:
    n_all = None
    a_minus = 0
    other_d_freq = 0.0
    a_allele = 0
    a_allele_n = 0
    u_count = 0
    for r in rows:
        k, n = counts(r, short)
        if r['rsid'] == 'rs1050828' and n:
            n_all = n
    for r in rows:
        k, n = counts(r, short)
        if not n:
            continue
        if r['class'] == 'D':
            if r['rsid'] == 'rs1050828':
                a_minus = k
            else:
                other_d_freq += k / n
        elif r['class'] == 'A':
            a_allele = k
            a_allele_n = n
        elif r['class'] == 'U':
            u_count += k
    q = a_minus / n_all
    lo, hi = wilson(a_minus, n_all)
    q_total = q + other_d_freq
    k_eff = q_total * n_all
    lt, ht = wilson(k_eff, n_all)
    other_d = q_total * n_all - a_minus
    male_def = q_total
    fem_hom = q_total ** 2
    fem_het = 2 * q_total * (1 - q_total)
    total_def = (male_def + fem_hom) / 2.0
    summary.append(dict(pop=short, n_alleles=n_all, A_minus_count=a_minus, A_minus_freq=q,
        ci_low=lo, ci_high=hi, other_deficient_count=round(other_d, 1),
        total_deficient_count=round(a_minus + other_d, 1), total_deficient_freq=q_total,
        total_ci_low=lt, total_ci_high=ht, G6PD_A_count=a_allele, G6PD_A_total=a_allele_n, G6PD_A_freq=a_allele / a_allele_n,
        uncertain_count=u_count, predicted_deficient_males=male_def,
        predicted_deficient_females_homozygous=fem_hom,
        predicted_heterozygous_females=fem_het, predicted_all_deficient=total_def))

with open('data/population_summary.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0].keys()))
    w.writeheader()
    w.writerows(summary)

s = {x['pop']: x for x in summary}
groups = {p: (x['A_minus_count'], x['n_alleles']) for p, x in s.items()}

def minus(name, *subs):
    return (groups[name][0] - sum(groups[q][0] for q in subs),
            groups[name][1] - sum(groups[q][1] for q in subs))

groups['non-ESN_1000G_AFR'] = minus('AFR_1000G', 'ESN')
groups['non-YRI_1000G_AFR'] = minus('AFR_1000G', 'YRI')
groups['non-Nigerian_1000G_AFR'] = minus('AFR_1000G', 'ESN', 'YRI')
groups['Pooled_Nigerian'] = (
    groups['ESN'][0] + groups['YRI'][0],
    groups['ESN'][1] + groups['YRI'][1])

pairs = [
    ('ESN', 'YRI'),
    ('ESN', 'non-ESN_1000G_AFR'),
    ('YRI', 'non-YRI_1000G_AFR'),
    ('Pooled_Nigerian', 'non-Nigerian_1000G_AFR'),
    ('ESN', 'AFR_gnomAD_exome'),
    ('YRI', 'AFR_gnomAD_exome'),
    ('Pooled_Nigerian', 'AFR_gnomAD_exome'),
    ('Pooled_Nigerian', 'AFR_gnomAD_genome'),
]
comp = []
for p1, p2 in pairs:
    k1, n1 = groups[p1]
    k2, n2 = groups[p2]
    note = ('Descriptive only (1000 Genomes overlap)' if p2 == 'AFR_gnomAD_genome'
            else 'Independent')
    comp.append(dict(pop1=p1, pop2=p2, count1=k1, n1=n1, count2=k2, n2=n2,
                     fisher_p=fisher(k1, n1-k1, k2, n2-k2), note=note))
with open('data/comparisons.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(comp[0].keys()))
    w.writeheader()
    w.writerows(comp)

for x in summary:
    print(x['pop'], x['A_minus_count'], '/', x['n_alleles'], f"{x['A_minus_freq']:.4f}",
          'total deficient', f"{x['total_deficient_freq']:.4f}",
          'all predicted deficient', f"{x['predicted_all_deficient']:.3f}")
for c in comp:
    print(c['pop1'], 'vs', c['pop2'], 'P =', f"{c['fisher_p']:.4g}")

def save(path, data):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0].keys()))
        w.writeheader()
        w.writerows(data)

frequencies = []
for r in rows:
    for pop in pops:
        k, n = counts(r, pop)
        if not n:
            continue
        lo, hi = wilson(k, n)
        frequencies.append(dict(rsid=r['rsid'], pop=pop, alt_count=k, total=n,
                                frequency=k/n, wilson_low=lo, wilson_high=hi,
                                clopper_pearson_upper_if_zero=(1-0.025**(1/n)) if k == 0 else ''))
save('data/variant_frequencies.csv', frequencies)

projections = []
for pop in ['ESN', 'YRI', 'Pooled_Nigerian']:
    k, n = groups[pop]
    q = k/n
    lo, hi = wilson(k, n)
    funcs = {
        'deficient_males': lambda x: x,
        'homozygous_deficient_females': lambda x: x*x,
        'heterozygous_females': lambda x: 2*x*(1-x),
        'females_with_at_least_one_deficient_allele': lambda x: x*x + 2*x*(1-x),
        'all_completely_deficient': lambda x: (x+x*x)/2,
    }
    for name, fn in funcs.items():
        projections.append(dict(pop=pop, genotype=name, estimate=fn(q),
                                ci_low=fn(lo), ci_high=fn(hi)))
save('data/genotype_projections.csv', projections)

sensitivity = []
for pop in pops:
    extra = 0.0
    for r in rows:
        k, n = counts(r, pop)
        if r['class'] == 'U' and n:
            extra += k/n
    primary = s[pop]['total_deficient_freq']
    sensitivity.append(dict(pop=pop, primary_deficient_frequency=primary,
                            uncertain_variant_frequency=extra,
                            including_uncertain_variants=primary+extra))
save('data/sensitivity_analysis.csv', sensitivity)
