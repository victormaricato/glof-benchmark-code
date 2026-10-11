#!/usr/bin/env python3
"""Reproduce revised descriptor figures from the frozen GLOF snapshot."""
from pathlib import Path
import json, hashlib, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.lines import Line2D
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

ROOT=Path(os.environ.get('GLOF_FIG_OUT','revision/output/figures'));ROOT.mkdir(parents=True,exist_ok=True)
DATA=Path(os.environ.get('GLOF_DATA','data/glof_dataset_20260401.tsv.gz'))
PDB_DIR=Path(os.environ.get('GLOF_PDB_DIR','data/structures'))
KNOWN_DATA={'691b28dce7431769415735524967c89df3805a46062ef28125ffe75adc3e51e6':'April 2026 release','6c980fa83f8b6d572f91eefa5dffd7414c2c684c1d2e5de381058089be717d84':'v3.2.0 full table'}
COLORS={'NEUTRAL':'#999999','LOF':'#d87935','GOF':'#258c81'}
LABELS=['NEUTRAL','LOF','GOF']; DISPLAY=['Neutral','LOF','GOF']
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','DejaVu Serif'],'font.size':9,'axes.labelsize':9,'axes.titlesize':10,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':300})

def save(fig,name):
    fig.savefig(ROOT/f'{name}.pdf',bbox_inches='tight',facecolor='white')
    fig.savefig(ROOT/f'{name}.png',bbox_inches='tight',facecolor='white',dpi=220)
    plt.close(fig)

def load():
    df=pd.read_csv(DATA,sep='\t')
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() in KNOWN_DATA
    assert df.PROTEIN_REF.str.endswith('X').all()
    df['protein_length']=df.PROTEIN_REF.str.len()-1
    assert ((df.AA_POSITION>=1)&(df.AA_POSITION<=df.protein_length)).all()
    df['relative_position']=df.AA_POSITION/df.protein_length
    return df

def workflow(df):
    fig,ax=plt.subplots(figsize=(7.2,4.7)); ax.set(xlim=(0,10),ylim=(0,7.3)); ax.axis('off')
    def box(x,y,w,h,title,body,color='white'):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=.1',facecolor=color,edgecolor='#777777',linewidth=.7))
        ax.text(x+w/2,y+h-.25,title,ha='center',va='top',weight='bold',fontsize=9)
        ax.text(x+w/2,y+h/2-.18,body,ha='center',va='center',fontsize=8.3,linespacing=1.4)
    box(.2,5.25,4.45,1.65,'Disease-associated candidates','ClinVar and clinical variant records\nMissense substitutions')
    box(5.35,5.25,4.45,1.65,'Population candidates','gnomAD population variation\nMissense substitutions')
    box(.2,2.95,4.45,1.65,'Expert mechanism annotation','Gene and variant evidence\nLOF or GOF assignment\nUnresolved mechanism excluded','#fcf5eb')
    box(5.35,2.95,4.45,1.65,'Neutral ascertainment','Population and clinical evidence\nOperational comparator class','#f1f1f1')
    for x in [2.425,7.575]:
        ax.annotate('',(x,4.69),(x,5.17),arrowprops={'arrowstyle':'->','lw':.9,'color':'#555555'})
        ax.annotate('',(5,2.42),(x,2.87),arrowprops={'arrowstyle':'->','lw':.9,'color':'#555555'})
    counts=df.LABEL.value_counts()
    box(1.2,.6,7.6,1.7,'Released GLOF snapshot',f'{len(df):,} variants across {df.GENE_SYMBOL.nunique():,} genes\nNeutral: {counts["NEUTRAL"]:,}    LOF: {counts["LOF"]:,}    GOF: {counts["GOF"]:,}')
    ax.text(5,.12,'Reported workflow; historical per-record decisions are not reconstructed.',ha='center',va='bottom',fontsize=7.8,color='#555555')
    save(fig,'fig1_curation')

def overview(df):
    fig,axes=plt.subplots(2,2,figsize=(7.2,5.7),layout='constrained')
    ax=axes[0,0]; counts=df.LABEL.value_counts().reindex(LABELS)
    bars=ax.bar(DISPLAY,counts,color=[COLORS[l] for l in LABELS],edgecolor='black',linewidth=.4,width=.55)
    for b,n in zip(bars,counts):
        ax.text(b.get_x()+b.get_width()/2,n+len(df)*.009,f'{n:,}\n({n/len(df):.1%})',ha='center',va='bottom',fontsize=8)
    ax.set(ylabel='Number of variants',ylim=(0,counts.max()*1.23)); ax.set_title('(a) Label distribution',loc='left',weight='bold')
    ax=axes[0,1]; table=df.groupby(['GENE_SYMBOL','LABEL']).size().unstack(fill_value=0).reindex(columns=LABELS); gene_n=table.sum(axis=1); dominant=table.idxmax(axis=1)
    bins=np.geomspace(1,gene_n.max()+1,30)
    ax.hist([gene_n[dominant==l] for l in LABELS],bins=bins,stacked=True,color=[COLORS[l] for l in LABELS],label=DISPLAY,edgecolor='white',linewidth=.25)
    ax.set(xscale='log',yscale='log',xlabel='Variants per gene',ylabel='Number of genes'); ax.legend(title='Most frequent label',title_fontsize=7.5,frameon=False,fontsize=7)
    ax.set_title('(b) Variants per gene',loc='left',weight='bold')
    ax=axes[1,0]; bp=ax.boxplot([df.loc[df.LABEL==l,'protein_length'] for l in LABELS],tick_labels=DISPLAY,patch_artist=True,widths=.5,showfliers=False,medianprops={'color':'black','linewidth':.9},boxprops={'linewidth':.6},whiskerprops={'linewidth':.6},capprops={'linewidth':.6})
    for b,l in zip(bp['boxes'],LABELS): b.set_facecolor(COLORS[l]); b.set_alpha(.8)
    ax.set_ylabel('Reference sequence length (aa)'); ax.set_title('(c) Sequence length by class',loc='left',weight='bold')
    ax=axes[1,1]; edges=np.linspace(0,1,21); centers=(edges[:-1]+edges[1:])/2; hist=[]
    for i,l in enumerate(LABELS):
        n,_=np.histogram(df.loc[df.LABEL==l,'relative_position'],bins=edges); ax.bar(centers+(i-1)*.014,n,width=.0135,color=COLORS[l],label=DISPLAY[i],linewidth=.2,edgecolor='white')
        hist.extend({'LABEL':l,'bin_left':a,'bin_right':b,'count':int(c)} for a,b,c in zip(edges[:-1],edges[1:],n))
    pd.DataFrame(hist).to_csv(ROOT/'relative_position_bins.csv',index=False)
    ax.set(xlim=(0,1),xlabel='Relative substitution position',ylabel='Number of variants'); ax.set_xticks([0,.25,.5,.75,1],['0%','25%','50%','75%','100%']); ax.legend(frameon=False,fontsize=7,ncol=3,loc='upper center',bbox_to_anchor=(.5,1.01),columnspacing=.6,handlelength=1)
    ax.set_ylim(0,ax.get_ylim()[1]*1.18); ax.set_title('(d) Positions in 5% bins',loc='left',weight='bold')
    save(fig,'fig2_dataset_overview')

def mapping(df):
    parser=PDBParser(QUIET=True); rows=[]; residues=[]; models={}
    for g,accession in [('KCNJ11','Q14654'),('CASR','P41180'),('HBB','P68871')]:
        path=PDB_DIR/f'{g}.pdb'; s=parser.get_structure(g,path); rs=list(s[0]['A']); ref=''.join(seq1(r.resname) for r in rs); sub=df[df.GENE_SYMBOL==g]
        assert (sub.PROTEIN_REF.str.removesuffix('X')==ref).all(),g
        conf={r.id[1]:float(r['CA'].bfactor) for r in rs}
        for r in rs: residues.append({'gene':g,'uniprot':accession,'position':r.id[1],'amino_acid':seq1(r.resname),'plddt':conf[r.id[1]]})
        for v in sub.itertuples():
            pos=int(v.AA_POSITION); assert v.PROTEIN_REF[pos-1]==ref[pos-1]
            rows.append({'gene':g,'uniprot':accession,'VARIANTKEY':v.VARIANTKEY,'LABEL':v.LABEL,'AA_POSITION':pos,'ref_aa':v.PROTEIN_REF[pos-1],'alt_aa':v.PROTEIN_ALT[pos-1],'plddt':conf[pos],'confidence_ge70':conf[pos]>=70,'sequence_match_excluding_terminal_X':True})
        models[g]={'accession':accession,'length':len(ref),'pdb_path':str(path),'pdb_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'sequence_exact_matched_rows':len(sub)}
    pd.DataFrame(rows).to_csv(ROOT/'structural_variant_mapping.csv',index=False)
    pd.DataFrame(residues).to_csv(ROOT/'structural_residue_confidence.csv',index=False)
    (ROOT/'structure_models.json').write_text(json.dumps(models,indent=2))
    return pd.DataFrame(rows),pd.DataFrame(residues),models

if __name__=='__main__':
    data=load(); workflow(data); overview(data); mapping(data)
