"""Deterministic release audit. Source inputs are read-only; no label is changed."""
from pathlib import Path
import hashlib,json,os,random,urllib.request
import pandas as pd
ROOT=Path(os.environ.get('GLOF_OUT','revision/output'));ROOT.mkdir(parents=True,exist_ok=True)
RELEASE=Path(os.environ.get('GLOF_RELEASE','data/glof_dataset_20260401.tsv.gz'))
OLD_RELEASE=Path(os.environ.get('GLOF_OLD_RELEASE','data/training_set_20230316.tsv.gz'))
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
d=pd.read_csv(RELEASE,sep='\t'); report={'source':str(RELEASE),'sha256':sha(RELEASE),'rows':len(d),'columns':list(d),'labels':d.LABEL.value_counts().to_dict(),'genes':d.GENE_SYMBOL.nunique(),'missing':d.isna().sum().to_dict(),'duplicate_rows':int(d.duplicated().sum()),'duplicate_genomic_keys':int(d.VARIANTKEY.duplicated().sum())}
positions=d.AA_POSITION.astype(int)
report['invalid_position']=sum(not 1<=p<=len(r) for p,r in zip(positions,d.PROTEIN_REF))
report['unequal_sequence_length']=sum(len(r)!=len(a) for r,a in zip(d.PROTEIN_REF,d.PROTEIN_ALT))
report['non_single_substitution']=sum(r[:p-1]!=a[:p-1] or r[p: ]!=a[p:] or r[p-1]==a[p-1] for p,r,a in zip(positions,d.PROTEIN_REF,d.PROTEIN_ALT))
d['AA_REF']=[r[p-1] for r,p in zip(d.PROTEIN_REF,positions)]
d['AA_ALT']=[r[p-1] for r,p in zip(d.PROTEIN_ALT,positions)]
d['PROTEIN_SEQUENCE_SHA256']=d.PROTEIN_REF.map(lambda s:hashlib.sha256(s.encode('ascii')).hexdigest())
d['AA_CHANGE']=d.AA_REF+d.AA_POSITION.astype(str)+d.AA_ALT
report['distinct_reference_sequences']=d.PROTEIN_REF.nunique()
report['genes_with_multiple_reference_sequences']=int((d.groupby('GENE_SYMBOL').PROTEIN_SEQUENCE_SHA256.nunique()>1).sum())
report['residue_alphabet']=sorted(set(d.AA_REF)|set(d.AA_ALT))
report['non_snv_genomic_keys']=int((~d.VARIANTKEY.str.match(r'^[^-]+-[0-9]+-[ACGT]-[ACGT]$')).sum())
report['duplicate_protein_keys']=int(d.duplicated(['GENE_SYMBOL','PROTEIN_SEQUENCE_SHA256','AA_CHANGE']).sum())
report['conflicting_protein_key_labels']=int((d.groupby(['GENE_SYMBOL','PROTEIN_SEQUENCE_SHA256','AA_CHANGE']).LABEL.nunique()>1).sum())
sets=d.groupby('GENE_SYMBOL').LABEL.agg(set)
report['gene_label_groups']={'LOF_without_GOF':sum('LOF'in s and 'GOF'not in s for s in sets),'GOF_without_LOF':sum('GOF'in s and 'LOF'not in s for s in sets),'both':sum({'GOF','LOF'}<=s for s in sets),'NEUTRAL_only':sum(s=={'NEUTRAL'} for s in sets)}
# Full sequences remain present: identifiers are sequence hashes, not accession assertions.
d.to_csv(ROOT/'glof_augmented_staged.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
compact=d.drop(columns=['PROTEIN_REF','PROTEIN_ALT'])
compact.to_csv(ROOT/'variant_membership.tsv',sep='\t',index=False)
compact.to_csv(ROOT/'glof_revision_companion.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
d.groupby(['GENE_SYMBOL','LABEL']).size().unstack(fill_value=0).to_csv(ROOT/'gene_label_counts.tsv',sep='\t')
old=pd.read_csv(OLD_RELEASE,sep='\t')
removed=old[~old.VARIANTKEY.isin(d.VARIANTKEY)].copy();removed.drop(columns=['PROTEIN_REF','PROTEIN_ALT']).to_csv(ROOT/'removed_from_20230316.tsv',sep='\t',index=False)
common=old.merge(d[list(old)],on=['VARIANTKEY','GENE_SYMBOL'],suffixes=('_old','_new'),validate='one_to_one')
report['old_release']={'rows':len(old),'sha256':sha(OLD_RELEASE),'removed_rows':len(removed),'removed_labels':removed.LABEL.value_counts().to_dict(),'new_keys':int((~d.VARIANTKEY.isin(old.VARIANTKEY)).sum()),'changed_common_values':{c:int((common[c+'_old']!=common[c+'_new']).sum()) for c in old if c not in ['VARIANTKEY','GENE_SYMBOL']}}
u='https://huggingface.co/datasets/victormaricato/glof/resolve/603256c875d962494ca30153dded1f92972ef928/glof_dataset.parquet'
p=ROOT/'public_hf_603256c.parquet'
if not p.exists():urllib.request.urlretrieve(u,p)
hf=pd.read_parquet(p)
projection=d[list(hf)].copy();projection['PROTEIN_REF']=d.AA_REF;projection['PROTEIN_ALT']=d.AA_ALT
sortcols=['VARIANTKEY','GENE_SYMBOL']
report['public_hf']={'url':u,'sha256':sha(p),'rows':len(hf),'columns':list(hf),'exact_equal_residue_projection':hf.sort_values(sortcols).reset_index(drop=True).equals(projection.sort_values(sortcols).reset_index(drop=True)),'note':'HF PROTEIN_REF/ALT contain single residues; companion TSV contains full sequences including terminal X sentinel.'}
report['unique_genomic_alleles']=d.VARIANTKEY.nunique()
report['terminal_X_sequences']=int(d.PROTEIN_REF.str.endswith('X').sum())
report['internal_X_sequences']=int(d.PROTEIN_REF.str[:-1].str.contains('X').sum())
report['selected_gene_counts']=pd.crosstab(d.GENE_SYMBOL,d.LABEL).loc[['KCNJ11','FGFR3','RET']].to_dict('index')
samples=[]
for label,n in [('GOF',34),('LOF',33),('NEUTRAL',33)]:
 sub=compact[compact.LABEL==label].sort_values('VARIANTKEY');indices=random.Random(20260916).sample(list(sub.index),n); samples.append(sub.loc[indices])
sample=pd.concat(samples).sort_values(['LABEL','VARIANTKEY'])
for c in ['REVIEWER','EVIDENCE_SOURCE','EVIDENCE_EXCERPT','INDEPENDENT_LABEL','ADJUDICATION']:sample[c]=''
sample['AUDIT_STATUS']='NOT_REVIEWED'
sample.to_csv(ROOT/'random100_review_template.tsv',sep='\t',index=False)
report['random100']={'seed':20260916,'GOF':34,'LOF':33,'NEUTRAL':33,'status':'Unreviewed stratified sampling template; not independent expert validation'}
(ROOT/'release_audit.json').write_text(json.dumps(report,indent=2,default=int)+'\n')
print(json.dumps(report,indent=2,default=int),flush=True)
