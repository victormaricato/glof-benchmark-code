# GLOF — analysis and figure-generation code

Code to reproduce the analyses and figures in the manuscript
*"GLOF: A large-scale expert-curated benchmark of loss-of-function and
gain-of-function missense variants."*

This repository is shared for double-anonymized peer review. Author names,
affiliations, and the public dataset URL are withheld here and will be
provided in the de-anonymized version.

## Contents

```
glof-code/
├── figures/
│   ├── generate_figures.py     # Figures 2–5: dataset overview, gene-level
│   │                           #   patterns, AA-substitution analysis, top genes
│   └── fig1_workflow.py        # curation-workflow schematic
├── analysis/
│   ├── analyze_dataset.py      # summary statistics, class/gene distributions,
│   │                           #   radical-substitution chi-square test
│   └── extract_example_variants.py  # pulls the same-position opposite-effect
│                               #   and bidirectional-gene validation examples
├── structures/
│   ├── render_bidirectional.py # renders LOF/GOF positions on AlphaFold
│   │                           #   structures (KCNJ11, CASR, HBB)
│   └── assemble_figure.py      # assembles the structure panel with domain legends
└── data/
    └── README.md               # how to obtain the GLOF dataset
```

## Requirements

```
python >= 3.10
pandas, numpy, matplotlib
```

Install with `pip install -r requirements.txt`.

`structures/render_bidirectional.py` additionally requires PyMOL and downloads
AlphaFold structures by UniProt ID (Q14654, P41180, P68871).

## Reproducing the figures

Run all scripts from the repository root so that the relative `data/glof.tsv.gz`
path resolves:

```bash
# obtain the dataset first (see data/README.md), then:
python analysis/analyze_dataset.py          # prints summary statistics + chi-square
python figures/generate_figures.py          # writes Figures 2–5 to figures/
python structures/render_bidirectional.py   # renders the AlphaFold panels
python structures/assemble_figure.py        # assembles the structure figure
```

## Dataset

The GLOF dataset (112,399 expert-curated missense variants) is released
publicly; see `data/README.md`. The expected file is a tab-separated table
with columns `VARIANTKEY, LABEL, ENSG, GENE_SYMBOL, AA_POSITION, PROTEIN_REF,
PROTEIN_ALT`.
