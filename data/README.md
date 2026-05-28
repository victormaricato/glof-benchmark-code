# GLOF dataset

The GLOF dataset is publicly released under an open licence.

**Download URL withheld for double-anonymized peer review** — it will be
provided in the de-anonymized version of the manuscript.

Place the downloaded file here as `glof.tsv.gz`. It is a gzip-compressed,
tab-separated table with the following columns:

| Column        | Description                                            |
|---------------|--------------------------------------------------------|
| VARIANTKEY    | `chr-position-ref-alt` (GRCh38)                        |
| LABEL         | `Neutral`, `LOF`, or `GOF`                             |
| ENSG          | Ensembl gene identifier                                |
| GENE_SYMBOL   | HGNC gene symbol                                       |
| AA_POSITION   | amino-acid substitution position (canonical protein)  |
| PROTEIN_REF   | reference amino acid                                   |
| PROTEIN_ALT   | alternate amino acid                                   |
