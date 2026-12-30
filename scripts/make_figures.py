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

# ---------------- Figure 1: allele frequency forest plot -----------------
labels=['Esan (ESN)','Yoruba (YRI)','Nigerian pooled','1000G AFR','gnomAD AFR exome','gnomAD AFR genome']
counts=[(23,145),(34,164),(57,309),(135,1003),(3458,26398),(3566,30814)]
freqs=[k/n for k,n in counts]
cis=[wilson(k,n) for k,n in counts]
y=np.arange(len(labels))[::-1]
fig,ax=plt.subplots(figsize=(6.6,4.2))
for i,(lab,(k,n),f,(lo,hi),yy) in enumerate(zip(labels,counts,freqs,cis,y)):
    ax.plot([lo],[yy],color='black',marker='o',markersize=8 if i<2 else 6,
            markerfacecolor='black' if i<2 else 'white',markeredgecolor='black',zorder=3)
    if i==2:
        ax.plot([f],[yy],marker='D',color='black',markersize=7,zorder=4)
    ax.plot([lo,hi],[yy,yy],color='black',linewidth=1.1,zorder=2)
    ax.text(0.352,yy,f"{f*100:.1f}%  ({k:,}/{n:,})",ha='right',va='center',fontsize=9.2,color='black')
ax.axvline(57/309,color='#888888',linestyle='--',linewidth=0.8,zorder=1)
ax.set_yticks(y); ax.set_yticklabels(labels,fontsize=10)
ax.set_xlabel('G6PD A- allele frequency (%)')
ax.set_xlim(0,0.36)
ax.set_xticks([0,0.05,0.10,0.15,0.20,0.25,0.30])
ax.set_xticklabels(['0','5','10','15','20','25','30'])
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='x',linestyle=':',linewidth=0.5,color='#999999',zorder=0)
fig.tight_layout()
fig.savefig('figures/fig1_a_minus_frequency.png',bbox_inches='tight')
plt.close(fig)

# ---------------- Figure 2: predicted phenotypes dumbbell -----------------
groups=['Males predicted\ndeficient','Females predicted\nhomozygous deficient','Females predicted\nheterozygous (variable)','All predicted\ndeficient']
esn=[float(s['ESN']['predicted_deficient_males']),float(s['ESN']['predicted_deficient_females_homozygous']),float(s['ESN']['predicted_heterozygous_females']),float(s['ESN']['predicted_all_deficient'])]
yri=[float(s['YRI']['predicted_deficient_males']),float(s['YRI']['predicted_deficient_females_homozygous']),float(s['YRI']['predicted_heterozygous_females']),float(s['YRI']['predicted_all_deficient'])]
y=np.arange(len(groups))[::-1]
fig,ax=plt.subplots(figsize=(6.6,3.8))
for i,(a,b,yy) in enumerate(zip(esn,yri,y)):
    ax.plot([a*100,b*100],[yy,yy],color='#888888',linewidth=1.2,zorder=1)
    ax.plot(a*100,yy,'o',color='#9e9e9e',markeredgecolor='black',markersize=7,zorder=3)
    ax.plot(b*100,yy,'s',color='black',markersize=7,zorder=4)
    ax.text(a*100,yy+0.16,f'{a*100:.1f}',ha='center',va='bottom',fontsize=8.8,color='black')
    ax.text(b*100,yy+0.16,f'{b*100:.1f}',ha='center',va='bottom',fontsize=8.8,color='black')
ax.plot([],[],'o',color='#9e9e9e',markeredgecolor='black',label='Esan (ESN)')
ax.plot([],[],'s',color='black',label='Yoruba (YRI)')
ax.set_yticks(y); ax.set_yticklabels(groups,fontsize=9.5)
ax.set_xlabel('Proportion of group (%)')
ax.set_xlim(0,40)
ax.set_ylim(-0.5,len(groups)-0.2)
ax.legend(frameon=False,loc='upper right',fontsize=9.2)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.grid(axis='x',linestyle=':',linewidth=0.5,color='#999999',zorder=0)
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
