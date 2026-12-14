# Cisplatin-Resistant-Ovarian-Cancer-Drug-Discovery
Finding and prioritizing actionable therapeutic targets for cisplatin-resistant high-grade serous ovarian cancer (HGSOC) patients.

# Cisplatin Resistance Target Discovery Pipeline — 5 Stages

Run these in order, from the same working directory. Each stage reads what
the previous one saved to `Results/`, and writes new files there —
you never need to keep variables in memory between scripts.

```text
pipeline/
├── stage1_primary_deg_discovery.R   # GSE51373 + serous GSE63885 limma DEGs & Fisher meta-analysis
├── stage2_external_validation.py    # validate DEGs in independent cohorts (GSE23554 & GSE30161)
├── stage3_tcga_survival.py          # TCGA-OV clinical survival, KM curves, Cox forest plot
├── stage4_target_prioritization.py  # RCSB PDB & DGIdb scoring to select 1 lead target
├── stage5_binder_design/            # structure-based / BindCraft peptide design on Colab GPU
└── README.md                        # this file
```

# Significance of each step

Stage 1 — Primary DEG discovery (`GSE51373` & Serous-Filtered `GSE63885`):
Before trusting any resistance signal, you need clean clinical patient data free of cell-line artifacts or histological subtype confounding. This stage downloads both GPL570 patient cohorts, filters `GSE63885` strictly to serous tumors, normalizes probe intensities, runs `limma` independently per cohort, and ranks directionally concordant genes via Fisher's combined p-value — giving you a reproducible, patient-derived candidate list.

Stage 2 — Cross-validation in independent GEO cohorts (`GSE23554` & `GSE30161`):
Even two discovery datasets can share false positives from chance or cohort-specific quirks. Checking whether your concordant DEGs move in the exact same direction in independent cisplatin-treated (`GSE23554`) and carboplatin/taxol-treated (`GSE30161`) ovarian cohorts is the fastest filter against non-generalizable noise before testing clinical outcomes.

Stage 3 — TCGA-OV clinical survival validation:
Differential expression in resistant tumors shows association, but an actionable therapeutic target must impact actual patient survival. This stage tests whether high expression of your replicated DEGs predicts worse overall or progression-free survival ($HR > 1$) in TCGA-OV patients, separating true clinical drivers from bystander genes.

Stage 4 — Druggability & structural target prioritization:
After survival validation narrows the list to prognostic drivers, this stage interrogates the RCSB Protein Data Bank (for solved 3D structures) and DGIdb (for chemical/ligand tractability) alongside fold-change and hazard ratios to downsize your candidates to a single lead target for downstream design.

Stage 5 — Lead binder/peptide design (Local CPU + Free Google Colab GPU):
Once the single lead target is locked in, its 3D structure is trimmed to the functional binding interface locally and passed to free Google Colab GPUs (e.g., BindCraft + ColabFold) to design and orthogonally validate selective inhibitors or peptide binders.

## Before you start

1. Install Python dependencies: `pip install -r requirements.txt`
2. Install R / Bioconductor packages required for Stage 1: `GEOquery`, `limma`, `hgu133plus2.db`, `AnnotationDbi`, `dplyr`, `stringr`, `ggplot2`
3. Run each script **one at a time**, in order. Every script saves its outputs cleanly to `Results/` before moving to the next stage.

## Where everything lands

- Tables : `Results/Tables/` (and `Results/Stage1_DEGs/` for primary R outputs)
- All plots: `Results/Figures/`

## requirements.txt
```text
GEOparse
pandas
numpy
scipy
statsmodels
matplotlib
seaborn
lifelines
requests
biopython
```

