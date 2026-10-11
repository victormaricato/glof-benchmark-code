"""GLOF v3.2.0 label corrections. Changes LABEL only for the listed VARIANTKEYs; every other byte of each row is preserved."""
from pathlib import Path
import gzip,json,os
ROOT=Path(os.environ.get('GLOF_OUT','revision/output'))
CORRECTIONS={
    '11-17387190-C-G':('KCNJ11','R301P','GOF','LOF'),
    '11-17428371-C-T':('ABCC8','R653Q','NEUTRAL','GOF'),
}
FILES=['glof_augmented_staged.tsv.gz','glof_revision_companion.tsv.gz']

def correct(path):
    lines=gzip.decompress(path.read_bytes()).decode('ascii').split('\n')
    header=lines[0].split('\t'); key,label,gene,change=(header.index(c) for c in ('VARIANTKEY','LABEL','GENE_SYMBOL','AA_CHANGE'))
    seen={}; counts={}
    for i,line in enumerate(lines[1:],1):
        if not line: continue
        f=line.split('\t')
        if f[key] in CORRECTIONS:
            g,c,old,new=CORRECTIONS[f[key]]
            assert (f[gene],f[change],f[label])==(g,c,old),(path.name,f[key],f[gene],f[change],f[label])
            f[label]=new; lines[i]='\t'.join(f); seen[f[key]]=seen.get(f[key],0)+1
        counts[f[label]]=counts.get(f[label],0)+1
    assert seen=={k:1 for k in CORRECTIONS},seen
    path.write_bytes(gzip.compress('\n'.join(lines).encode('ascii'),compresslevel=9,mtime=0))
    return counts

if __name__=='__main__':
    print(json.dumps({f:correct(ROOT/f) for f in FILES},indent=2))
