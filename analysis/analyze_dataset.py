"""Analyze GLOF dataset for curation methodology questions."""
import pandas as pd
import gzip

DATA_PATH = "data/glof.tsv.gz"

with gzip.open(DATA_PATH, 'rt') as f:
    df = pd.read_csv(f, sep='\t')

print(f"Total variants: {len(df)}")
print(f"Columns: {list(df.columns)}")
print(f"\nLabel distribution:\n{df['LABEL'].value_counts()}")
print(f"\nUnique genes: {df['GENE_SYMBOL'].nunique()}")

# Q1: Are labels gene-level or variant-level?
# Check if any gene has BOTH LOF and GOF variants (would prove variant-level)
gene_labels = df.groupby('GENE_SYMBOL')['LABEL'].apply(set).reset_index()
gene_labels['has_lof'] = gene_labels['LABEL'].apply(lambda x: 'LOF' in x)
gene_labels['has_gof'] = gene_labels['LABEL'].apply(lambda x: 'GOF' in x)
gene_labels['has_neutral'] = gene_labels['LABEL'].apply(lambda x: 'NEUTRAL' in x)
gene_labels['has_both_lof_gof'] = gene_labels['has_lof'] & gene_labels['has_gof']

print(f"\n--- GENE-LEVEL vs VARIANT-LEVEL ANALYSIS ---")
print(f"Genes with ONLY LOF (+ neutral): {((gene_labels['has_lof']) & ~gene_labels['has_gof']).sum()}")
print(f"Genes with ONLY GOF (+ neutral): {((gene_labels['has_gof']) & ~gene_labels['has_lof']).sum()}")
print(f"Genes with BOTH LOF and GOF: {gene_labels['has_both_lof_gof'].sum()}")
print(f"Genes with ONLY neutral: {(~gene_labels['has_lof'] & ~gene_labels['has_gof']).sum()}")

# Show genes with both LOF and GOF
both = gene_labels[gene_labels['has_both_lof_gof']]['GENE_SYMBOL'].tolist()
print(f"\nGenes with BOTH LOF and GOF variants ({len(both)}):")
for g in sorted(both):
    counts = df[df['GENE_SYMBOL'] == g]['LABEL'].value_counts().to_dict()
    print(f"  {g}: {counts}")

# Show top genes by variant count
print(f"\n--- TOP GENES BY VARIANT COUNT ---")
top_genes = df.groupby('GENE_SYMBOL').agg(
    total=('LABEL', 'count'),
    LOF=('LABEL', lambda x: (x == 'LOF').sum()),
    GOF=('LABEL', lambda x: (x == 'GOF').sum()),
    NEUTRAL=('LABEL', lambda x: (x == 'NEUTRAL').sum()),
).sort_values('total', ascending=False).head(30)
print(top_genes.to_string())

# Check pattern: do LOF-only genes correlate with known LOF mechanism genes?
print(f"\n--- LOF-ONLY GENES (sample) ---")
lof_only_genes = gene_labels[(gene_labels['has_lof']) & ~gene_labels['has_gof']]['GENE_SYMBOL'].tolist()
for g in sorted(lof_only_genes)[:20]:
    counts = df[df['GENE_SYMBOL'] == g]['LABEL'].value_counts().to_dict()
    print(f"  {g}: {counts}")

print(f"\n--- GOF-ONLY GENES (sample) ---")
gof_only_genes = gene_labels[(gene_labels['has_gof']) & ~gene_labels['has_lof']]['GENE_SYMBOL'].tolist()
for g in sorted(gof_only_genes)[:20]:
    counts = df[df['GENE_SYMBOL'] == g]['LABEL'].value_counts().to_dict()
    print(f"  {g}: {counts}")

# Key question: within a single gene, do different variants get different pathogenic labels?
# If gene-level, ALL pathogenic variants in a gene should be same label
print(f"\n--- VARIANT-LEVEL EVIDENCE ---")
print("Checking if pathogenic variants within same gene have different labels...")
pathogenic = df[df['LABEL'] != 'NEUTRAL']
gene_path_labels = pathogenic.groupby('GENE_SYMBOL')['LABEL'].apply(set).reset_index()
mixed = gene_path_labels[gene_path_labels['LABEL'].apply(len) > 1]
print(f"Genes with mixed pathogenic labels (LOF+GOF): {len(mixed)}")
for _, row in mixed.iterrows():
    g = row['GENE_SYMBOL']
    counts = pathogenic[pathogenic['GENE_SYMBOL'] == g]['LABEL'].value_counts().to_dict()
    print(f"  {g}: {counts}")

# Show example variants from mixed-label genes
print(f"\n--- EXAMPLE VARIANTS FROM MIXED-LABEL GENES ---")
for g in mixed['GENE_SYMBOL'].head(5):
    gene_df = df[df['GENE_SYMBOL'] == g][['VARIANTKEY', 'LABEL', 'AA_POSITION']].head(10)
    print(f"\n  {g}:")
    print(gene_df.to_string(index=False))
