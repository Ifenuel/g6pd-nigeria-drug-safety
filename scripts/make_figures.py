import json, csv, math, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Patch

os.makedirs('figures', exist_ok=True)
font_files=['Tinos-Regular.ttf','Tinos-Bold.ttf','Tinos-Italic.ttf','Tinos-BoldItalic.ttf']
if all(os.path.exists(f'fonts/{f}') for f in font_files):
    for f in font_files:
        fm.fontManager.addfont(f'fonts/{f}')
    FAMILY='Tinos'
else:
    FAMILY='DejaVu Serif'
plt.rcParams.update({
    'font.family':FAMILY,'font.size':11,'axes.labelsize':12,
    'xtick.labelsize':10.5,'ytick.labelsize':10.5,'axes.linewidth':0.9,
    'figure.dpi':300,'savefig.dpi':300,'text.color':'black',
    'axes.labelcolor':'black','xtick.color':'black','ytick.color':'black',
})

summary=list(csv.DictReader(open('data/population_summary.csv')))
s={x['pop']:x for x in summary}

def wilson(k,n,z=1.959963984540054):
    p=k/n; den=1+z*z/n; c=(p+z*z/(2*n))/den
    h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return max(0,c-h), min(1,c+h)

# ---------------- Figure 1: allele frequency -----------------
labels=['Esan\n(ESN)','Yoruba\n(YRI)','Nigerian\npooled','1000G\nAFR','gnomAD\nAFR exome','gnomAD\nAFR genome']
counts=[(23,145),(34,164),(57,309),(135,1003),(3458,26398),(3566,30814)]
freqs=[k/n for k,n in counts]
errs=[[f-wilson(k,n)[0] for f,(k,n) in zip(freqs,counts)],
      [wilson(k,n)[1]-f for f,(k,n) in zip(freqs,counts)]]
fig,ax=plt.subplots(figsize=(5.6,4.0))
colors=['#2f2f2f','#2f2f2f','#777777','#bdbdbd','#e0e0e0','#e0e0e0']
hatches=['','','','','///','...']
for i,(f,e,c,h) in enumerate(zip(freqs,list(zip(*errs)),colors,hatches)):
    ax.bar(i,f,width=0.62,color=c,edgecolor='black',linewidth=0.9,hatch=h,zorder=1)
    ax.errorbar(i,f,yerr=[[e[0]],[e[1]]],fmt='none',ecolor='black',elinewidth=1.0,capsize=4,zorder=3)
    ax.text(i,f+ (e[1])+0.008,f'{f*100:.1f}%',ha='center',va='bottom',fontsize=9.5,color='black')
ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels)
ax.set_ylabel('G6PD A- allele frequency (%)')
ax.set_ylim(0,0.31)
ax.set_yticks([0,0.05,0.10,0.15,0.20,0.25,0.30])
ax.set_yticklabels(['0','5','10','15','20','25','30'])
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='y',linestyle=':',linewidth=0.5,color='#999999',zorder=0)
fig.tight_layout()
fig.savefig('figures/fig1_a_minus_frequency.png',bbox_inches='tight')
plt.close(fig)

# ---------------- Figure 2: predicted phenotypes -----------------
groups=['Males predicted\ndeficient','Females predicted\nhomozygous deficient','Females predicted\nheterozygous (variable)','All predicted\ndeficient']
esn=[float(s['ESN']['predicted_deficient_males']),float(s['ESN']['predicted_deficient_females_homozygous']),float(s['ESN']['predicted_heterozygous_females']),float(s['ESN']['predicted_all_deficient'])]
yri=[float(s['YRI']['predicted_deficient_males']),float(s['YRI']['predicted_deficient_females_homozygous']),float(s['YRI']['predicted_heterozygous_females']),float(s['YRI']['predicted_all_deficient'])]
x=np.arange(len(groups)); w=0.36
fig,ax=plt.subplots(figsize=(6.4,4.0))
ax.bar(x-w/2,[v*100 for v in esn],w,color='#9e9e9e',edgecolor='black',linewidth=0.9,label='Esan (ESN)',zorder=1)
ax.bar(x+w/2,[v*100 for v in yri],w,color='#3a3a3a',edgecolor='black',linewidth=0.9,hatch='///',label='Yoruba (YRI)',zorder=1)
for i,(a,b) in enumerate(zip(esn,yri)):
    ax.text(i-w/2,a*100+0.7,f'{a*100:.1f}',ha='center',va='bottom',fontsize=8.8,color='black')
    ax.text(i+w/2,b*100+0.7,f'{b*100:.1f}',ha='center',va='bottom',fontsize=8.8,color='black')
ax.set_xticks(x); ax.set_xticklabels(groups,fontsize=9.5)
ax.set_ylabel('Proportion of group (%)')
ax.set_ylim(0,40)
ax.legend(frameon=False,loc='upper left',fontsize=9.5)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='y',linestyle=':',linewidth=0.5,color='#999999',zorder=0)
fig.tight_layout()
fig.savefig('figures/fig2_predicted_phenotypes.png',bbox_inches='tight')
plt.close(fig)

# ---------------- Figure 3: rare P/LP variants in gnomAD AFR -----------------
rows=list(csv.DictReader(open('data/variant_table.csv')))
rare=[]
for r in rows:
    if r['rsid'] in ('rs1050828','rs1050829'): continue
    if r['class'] not in ('D','U'): continue
    e_k=int(r['gnomADe_AFR_alt']) if r['gnomADe_AFR_alt'] else 0
    e_n=int(r['gnomADe_AFR_total']) if r['gnomADe_AFR_total'] else 0
    g_k=int(r['gnomADg_AFR_alt']) if r['gnomADg_AFR_alt'] else 0
    g_n=int(r['gnomADg_AFR_total']) if r['gnomADg_AFR_total'] else 0
    if e_n or g_n:
        rare.append((r['rsid'],r['HGVS_c'],r['HGVS_p'],r['class'],
                     (e_k/e_n if e_n else 0),(g_k/g_n if g_n else 0)))
# sort by genome freq descending
rare=sorted(rare,key=lambda x:-max(x[4],x[5]))
# keep top 12
rare=rare[:12]
rare=rare[::-1]
labels=[f"{r[1]}*" if r[3]=='U' else r[1] for r in rare]
y=np.arange(len(rare))
fig,ax=plt.subplots(figsize=(6.2,4.6))
for i,r in enumerate(rare):
    f_e,f_g=r[4],r[5]
    if f_e>0: ax.plot([1e-5,f_e],[i,i],color='#bdbdbd',linewidth=0.8,zorder=1)
    if f_g>0: ax.plot([1e-5,f_g],[i,i],color='#bdbdbd',linewidth=0.8,zorder=1)
    if f_e>0: ax.plot(f_e,i,'o',color='#9e9e9e',markeredgecolor='black',markersize=5,zorder=3)
    if f_g>0: ax.plot(f_g,i,'s',color='black',markersize=5,zorder=3)
ax.set_yticks(y); ax.set_yticklabels(labels,fontsize=9)
ax.set_xscale('log')
ax.set_xlim(3e-6,0.012)
ax.set_xlabel('Allele frequency in gnomAD AFR (log scale)')
ax.set_xticks([1e-5,1e-4,1e-3,1e-2]); ax.set_xticklabels(['0.001%','0.01%','0.1%','1%'])
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='x',linestyle=':',linewidth=0.5,color='#999999',zorder=0)
ax.scatter([],[],marker='o',color='#9e9e9e',edgecolor='black',label='gnomAD AFR exomes')
ax.scatter([],[],marker='s',color='black',label='gnomAD AFR genomes')
ax.legend(frameon=False,loc='lower right',fontsize=9)
fig.tight_layout()
fig.savefig('figures/fig3_rare_variants.png',bbox_inches='tight')
plt.close(fig)
print('figures written')
