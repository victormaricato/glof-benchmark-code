"""Extract specific example variants for evidence lookup."""
import pandas as pd
import gzip

DATA_PATH = "data/glof.tsv.gz"

with gzip.open(DATA_PATH, 'rt') as f:
    df = pd.read_csv(f, sep='\t')

# Focus on well-known genes with both LOF and GOF
genes_of_interest = ['KCNJ11', 'FGFR3', 'HBB', 'CASR', 'RET', 'ABCC8', 'FGFR2', 'FBN1', 'BRAF', 'SCN9A', 'GCK', 'STAT1']

for gene in genes_of_interest:
    gene_df = df[df['GENE_SYMBOL'] == gene][['VARIANTKEY', 'LABEL', 'AA_POSITION']].sort_values('AA_POSITION')
    pathogenic = gene_df[gene_df['LABEL'] != 'NEUTRAL']
    print(f"\n{'='*60}")
    print(f"GENE: {gene}")
    print(f"Total variants: {len(gene_df)}, Pathogenic: {len(pathogenic)}")
    print(f"Label distribution: {gene_df['LABEL'].value_counts().to_dict()}")
    print(f"\nPathogenic variants:")
    for _, row in pathogenic.iterrows():
        # Parse variant key: chr-pos-ref-alt
        parts = row['VARIANTKEY'].split('-')
        chrom, pos, ref, alt = parts[0], parts[1], parts[2], parts[3]
        print(f"  chr{chrom}:g.{pos}{ref}>{alt} | AA pos {row['AA_POSITION']} | {row['LABEL']}")

# Also check: how many genes are LOF-only with > 50 LOF variants?
print(f"\n{'='*60}")
print("GENES WITH >50 LOF VARIANTS AND NO GOF (gene-level LOF mechanism):")
gene_stats = df.groupby('GENE_SYMBOL').agg(
    LOF=('LABEL', lambda x: (x == 'LOF').sum()),
    GOF=('LABEL', lambda x: (x == 'GOF').sum()),
    NEUTRAL=('LABEL', lambda x: (x == 'NEUTRAL').sum()),
).reset_index()
lof_heavy = gene_stats[(gene_stats['LOF'] > 50) & (gene_stats['GOF'] == 0)].sort_values('LOF', ascending=False)
for _, row in lof_heavy.iterrows():
    print(f"  {row['GENE_SYMBOL']}: LOF={row['LOF']}, Neutral={row['NEUTRAL']}")

# Genes with > 20 GOF and no LOF
print(f"\nGENES WITH >20 GOF VARIANTS AND NO LOF (gene-level GOF mechanism):")
gof_heavy = gene_stats[(gene_stats['GOF'] > 20) & (gene_stats['LOF'] == 0)].sort_values('GOF', ascending=False)
for _, row in gof_heavy.iterrows():
    print(f"  {row['GENE_SYMBOL']}: GOF={row['GOF']}, Neutral={row['NEUTRAL']}")
