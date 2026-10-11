#!/usr/bin/env python3
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from revise_figures import ROOT,COLORS,save
models=json.loads((ROOT/'structure_models.json').read_text())
variants=pd.read_csv(ROOT/'structural_variant_mapping.csv')
confidence=pd.read_csv(ROOT/'structural_residue_confidence.csv')
fig=plt.figure(figsize=(7.2,5.8))
gs=fig.add_gridspec(3,3,height_ratios=[.35,2.55,1.45],wspace=.33,hspace=.08,left=.09,right=.99,top=.98,bottom=.25)
summary=[]
for col,(gene,meta) in enumerate(models.items()):
    sub=variants[(variants.gene==gene)&variants.LABEL.isin(['LOF','GOF'])]
    res=confidence[confidence.gene==gene]
    counts=sub.groupby('LABEL').size(); sites=sub.drop_duplicates(['LABEL','AA_POSITION']).groupby('LABEL').size()
    a=fig.add_subplot(gs[0,col]); a.axis('off'); a.text(.5,.8,f'({chr(97+col)}) {gene}',ha='center',va='center',weight='bold',fontsize=10); a.text(.5,.22,f'{meta["accession"]} | {meta["length"]} aa',ha='center',va='center',fontsize=8)
    a=fig.add_subplot(gs[1,col]); a.axis('off'); im=mpimg.imread(ROOT/f'{gene}_confidence.png'); mask=(im[:,:,:3]<.97).any(axis=2); yy,xx=np.where(mask); pad=15; im=im[max(0,yy.min()-pad):yy.max()+pad,max(0,xx.min()-pad):xx.max()+pad]; a.imshow(im)
    a=fig.add_subplot(gs[2,col]); a.plot(res.position,res.plddt,color='#606060',lw=.6,zorder=1)
    a.set(xlim=(0,meta['length']+1),ylim=(0,147),xlabel='Residue position'); a.set_yticks([0,50,100]); a.spines['left'].set_bounds(0,100); a.set_ylabel('pLDDT' if col==0 else '')
    for label,y in [('LOF',115),('GOF',137)]:
        site=sub[sub.LABEL==label].drop_duplicates('AA_POSITION')
        high=site[site.plddt>=70]; low=site[site.plddt<70]
        a.scatter(high.AA_POSITION,[y]*len(high),s=11,c=COLORS[label],linewidths=.5,edgecolors=COLORS[label],zorder=2)
        a.scatter(low.AA_POSITION,[y]*len(low),s=11,facecolors='white',edgecolors=COLORS[label],linewidths=.7,zorder=2)
        a.text(0,y+.7,label,fontsize=6.7,ha='right',va='center',transform=a.get_yaxis_transform(),color=COLORS[label])
        summary.append({'gene':gene,'label':label,'variant_count':len(sub[sub.LABEL==label]),'site_count':len(site),'sites_plddt_below70':len(low),'variants_plddt_below70':int((sub[sub.LABEL==label].plddt<70).sum())})
    a.tick_params(labelsize=7)
    a.text(.5,-.40,f'{counts["LOF"]} LOF variants / {sites["LOF"]} sites\n{counts["GOF"]} GOF variants / {sites["GOF"]} sites',transform=a.transAxes,ha='center',va='top',fontsize=7.5,linespacing=1.4)
pl=[Patch(color=c,label=l) for c,l in [('#0053D6','90–100'),('#65CBF3','70–<90'),('#FFDB13','50–<70'),('#FF7D45','<50')]]
fig.legend(handles=pl,loc='lower left',bbox_to_anchor=(.025,-.008),ncol=4,frameon=False,title='AlphaFold local confidence (pLDDT)',title_fontsize=8,fontsize=7,handlelength=1,columnspacing=.8)
leg=[Line2D([],[],color='#555555',marker='o',ls='',ms=4,label='Site ≥70'),Line2D([],[],color='#555555',markerfacecolor='white',marker='o',ls='',ms=4,label='Site <70')]
fig.legend(handles=leg,loc='lower right',bbox_to_anchor=(1,-.008),frameon=False,ncol=2,fontsize=7,handlelength=1,columnspacing=.8,title='Variant-position tracks',title_fontsize=8)
pd.DataFrame(summary).to_csv(ROOT/'structural_mapping_summary.csv',index=False)
save(fig,'fig_bidirectional_structures')
