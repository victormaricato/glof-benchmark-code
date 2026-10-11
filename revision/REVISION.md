# GLOF revision (Scientific Data, 2026)

Scripts that produce the revised data tables (dataset version 3.2.0) and the data-driven figures (Figs 2–6) of the revised manuscript. Run everything from the repository root. Outputs go to `revision/output/` (git-ignored); no data files are stored in this repository.

## Requirements

`pandas`, `numpy`, `matplotlib`, `pyarrow` (Hugging Face parquet), `biopython` (AlphaFold PDB parsing). `render_confidence.py` also needs PyMOL.

## Inputs

| Variable | Default | File |
|---|---|---|
| `GLOF_RELEASE` | `data/glof_dataset_20260401.tsv.gz` | April 2026 release (Kaggle version 3), SHA-256 `691b28dc…3adc51e6` |
| `GLOF_OLD_RELEASE` | `data/training_set_20230316.tsv.gz` | March 2023 release, used only for the release comparison |
| `GLOF_PDB_DIR` | `data/structures` | AlphaFold models `KCNJ11.pdb`, `CASR.pdb`, `HBB.pdb` (UniProt Q14654, P41180, P68871) |

`audit_release.py` also downloads the Hugging Face mirror at revision `603256c875d962494ca30153dded1f92972ef928` to check that it is an exact residue-level projection of the release.

## 1. Full table and companion (pre-correction labels)

```bash
python revision/audit_release.py
```

Writes to `revision/output/`:

- `glof_augmented_staged.tsv.gz`: the release with `AA_REF`, `AA_ALT`, `PROTEIN_SEQUENCE_SHA256` (SHA-256 of the ASCII `PROTEIN_REF` string, terminal `X` included) and `AA_CHANGE` added. Labels unchanged.
- `glof_revision_companion.tsv.gz`: the same table without `PROTEIN_REF`/`PROTEIN_ALT`.
- `release_audit.json` (integrity checks, label and gene counts, release comparison, Hugging Face projection check), `gene_label_counts.tsv`, `removed_from_20230316.tsv`, and `random100_review_template.tsv` (unreviewed stratified worksheet, seed 20260916).

## 2. Version 3.2.0 label corrections

```bash
python revision/apply_v3_2_corrections.py
```

Rewrites both tables in place, changing `LABEL` only for:

| Variant key | Gene | Substitution | Old | New | Evidence |
|---|---|---|---|---|---|
| 11-17387190-C-G | KCNJ11 | R301P | GOF | LOF | PMID 18250167 |
| 11-17428371-C-T | ABCC8 | R653Q | NEUTRAL | GOF | PMID 30861254 |

CASR R990G (PMID 17332735) stays NEUTRAL and is reported as discordant. Expected result: NEUTRAL 83,901, LOF 25,369, GOF 3,129, with SHA-256

```
6c980fa83f8b6d572f91eefa5dffd7414c2c684c1d2e5de381058089be717d84  glof_augmented_staged.tsv.gz
9dfb290c2f101e9f8ff23a4bbe3dd11cb6fdd20033b80a68d63ee1adda9c14f2  glof_revision_companion.tsv.gz
```

## 3. Figures 2–6

```bash
export GLOF_DATA=revision/output/glof_augmented_staged.tsv.gz   # v3.2.0 labels; the default is the April 2026 release
python revision/figures/revise_figures.py        # Fig 2 (curation summary), Fig 3 (overview), structure mapping
python revision/figures/remaining_figures.py     # Fig 4 (gene-level patterns), Fig 6 (substitutions), Fig 7 (top genes)
python revision/figures/render_confidence.py     # PyMOL pLDDT renders for Fig 5 (label-independent)
python revision/figures/assemble_confidence.py   # Fig 5 (structural context)
```

Figures and their source tables are written to `revision/output/figures/` (`GLOF_FIG_OUT`). `revise_figures.py` accepts only the two known inputs: the April 2026 release and the v3.2.0 full table.
