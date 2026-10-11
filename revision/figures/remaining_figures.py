#!/usr/bin/env python3
"""Regenerate remaining descriptive figures from the same audited snapshot."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from revise_figures import load,save,ROOT,COLORS,LABELS,DISPLAY

df=load()
table=df.groupby(['GENE_SYMBOL','LABEL']).size().unstack(fill_value=0).reindex(columns=LABELS)
lo=table.LOF>0; go=table.GOF>0
counts={'LOF only':int((lo&~go).sum()),'GOF only':int((~lo&go).sum()),'LOF and GOF':int((lo&go).sum()),'Neutral only':int((~lo&~go).sum())}
fig,axes=plt.subplots(1,2,figsize=(7.2,3.1),layout='constrained')
a=axes[0]; bars=a.bar(list(counts),list(counts.values()),color=[COLORS['LOF'],COLORS['GOF'],'#8061a0',COLORS['NEUTRAL']],width=.58,edgecolor='black',lw=.4)
for b,n in zip(bars,counts.values()): a.text(b.get_x()+b.get_width()/2,n+max(counts.values())*.02,f'{n:,}',ha='center',va='bottom',fontsize=8)
a.set_xticks(range(4),['LOF\nonly','GOF\nonly','LOF and\nGOF','Neutral\nonly']);a.set(ylabel='Number of genes',ylim=(0,max(counts.values())*1.2));a.set_title('(a) Observed label categories',loc='left',weight='bold',fontsize=9)
a=axes[1];bi=table[lo&go];a.scatter(bi.LOF,bi.GOF,s=18,alpha=.7,c='#8061a0',edgecolors='black',linewidth=.25);a.set(xlabel='LOF variant count',ylabel='GOF variant count');a.set_title(f'(b) Genes with both labels (n={len(bi)})',loc='left',weight='bold',fontsize=9)
pd.Series(counts).to_csv(ROOT/'gene_category_counts.csv',header=['gene_count']);bi.to_csv(ROOT/'bidirectional_gene_counts.csv');save(fig,'fig3_gene_level_patterns')

AA=list('ACDEFGHIKLMNPQRSTVWY');cl={**dict.fromkeys('AVLIMFWP','nonpolar'),**dict.fromkeys('GC','special'),**dict.fromkeys('STYNQ','polar'),**dict.fromkeys('DE','negative'),**dict.fromkeys('KRH','positive')}
df['ref_aa']=[s[int(p)-1] for s,p in zip(df.PROTEIN_REF,df.AA_POSITION)];df['alt_aa']=[s[int(p)-1] for s,p in zip(df.PROTEIN_ALT,df.AA_POSITION)]
assert df.ref_aa.isin(AA).all() and df.alt_aa.isin(AA).all()
mat={};ratios={}
for label in LABELS:
    sub=df[df.LABEL==label];mat[label]=pd.crosstab(sub.ref_aa,sub.alt_aa).reindex(index=AA,columns=AA,fill_value=0).fillna(0)
    mat[label].to_csv(ROOT/f'substitutions_{label}.csv')
normalized={l:m.div(m.sum(axis=1).replace(0,1),axis=0) for l,m in mat.items()}
for l in ['LOF','GOF']:
    r=np.log2((normalized[l]+1e-6)/(normalized['NEUTRAL']+1e-6)); r[(mat[l]+mat['NEUTRAL'])==0]=np.nan;ratios[l]=r
    r.to_csv(ROOT/f'substitution_log2_ratio_{l}.csv')
df['class_change']=df.ref_aa.map(cl)!=df.alt_aa.map(cl)
summary=df.groupby('LABEL').class_change.agg(['count','sum','mean']).reindex(LABELS);summary['percent']=100*summary['mean'];summary.to_csv(ROOT/'physicochemical_summary.csv')
fig=plt.figure(figsize=(7.2,3.1)); gs=fig.add_gridspec(1,4,width_ratios=[1,1,.065,1.02],left=.065,right=.99,bottom=.23,top=.79,wspace=.65)
cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#e5e5e5')
for i,l in enumerate(['LOF','GOF']):
    a=fig.add_subplot(gs[i]);im=a.imshow(ratios[l],cmap=cmap,vmin=-3,vmax=3,aspect='equal');a.set_xticks(range(20),AA,fontsize=5);a.set_yticks(range(20),AA,fontsize=5);a.tick_params(length=2,pad=1.5);a.set_xlabel('Alternate AA',fontsize=8);a.set_ylabel('Reference AA',fontsize=8);a.set_title(f'({chr(97+i)}) {l} / Neutral',weight='bold',loc='left',fontsize=8)
a=fig.add_subplot(gs[2]);cb=fig.colorbar(im,cax=a,extend='both');cb.ax.set_title('log$_2$ ratio',fontsize=7,pad=8);cb.ax.tick_params(labelsize=6,length=2)
a=fig.add_subplot(gs[3]);bars=a.bar(DISPLAY,summary.percent,color=[COLORS[l] for l in LABELS],width=.6,edgecolor='black',lw=.4)
for b,n in zip(bars,summary.percent):a.text(b.get_x()+b.get_width()/2,n+1.2,f'{n:.1f}%',ha='center',va='bottom',fontsize=7)
a.set_ylim(0,100);a.set_ylabel('Class-changing substitutions (%)',fontsize=8);a.tick_params(axis='x',labelsize=7);a.set_title('(c) Physicochemical class',loc='left',weight='bold',fontsize=8)
save(fig,'fig4_aa_substitution')

fig,a=plt.subplots(figsize=(3.5,5.5),layout='constrained'); top=table.assign(total=table.sum(axis=1)).sort_values(['total','GENE_SYMBOL'],ascending=[False,True]).head(30).sort_values('total',ascending=True); left=np.zeros(len(top))
for l,n in zip(LABELS,DISPLAY):a.barh(np.arange(len(top)),top[l],left=left,height=.7,color=COLORS[l],label=n,edgecolor='white',lw=.2);left+=top[l]
a.set_yticks(np.arange(len(top)),top.index,fontsize=6.5,fontstyle='italic');a.set_xlabel('Number of variants');a.legend(frameon=False,loc='lower right',fontsize=7);a.set_title('Top 30 genes by variant count',loc='left',weight='bold',fontsize=9);top.to_csv(ROOT/'top30_gene_counts.csv');save(fig,'fig5_top_genes')
