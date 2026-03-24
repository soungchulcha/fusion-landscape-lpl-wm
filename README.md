# Fusion Landscape Remodeling in LPL/WM Following Neoantigen Vaccination

AI-assisted bulk RNA-seq analysis reveals fusion landscape remodeling following personalized neoantigen vaccination in lymphoplasmacytic lymphoma/Waldenstrom macroglobulinemia.

![Fusion Heatmap](figures/figure_3i_V6.png)

## Overview

This repository contains the computational pipeline for detecting and characterizing gene fusion events from paired pre- and post-vaccination bulk RNA-seq data in LPL/WM patients. The workflow integrates STAR chimeric alignment, Arriba-based fusion calling, confidence filtering, longitudinal comparison, and publication-quality visualization.

## Key Findings

- **140 total fusion events** detected across 12 RNA-seq samples (6 patients x pre/post)
- **35 high+medium confidence** fusions retained after filtering
- **20 post-treatment only** vs 11 pre-treatment only vs 5 persistent
- Top biologically significant fusions (all post-treatment):
  - **PRKCI-IGKJ4**: IG locus translocation with NF-kB oncogene
  - **BCL2L11-PTMA**: BIM disruption (apoptosis resistance)
  - **SF1-SF3B1**: Splicing factor fusion (SF3B1 mutated in 5-10% WM)
  - **TNRC6B-EP300**: EP300 tumor suppressor disruption
  - **CIITA-SNN**: MHC-II transactivator rearrangement (immune evasion)

## Repository Structure

```
fusion-landscape-lpl-wm/
├── pipeline/
│   ├── run_rnaseq_pipeline.py        # STAR 2-pass alignment + featureCounts
│   ├── run_prepost_integration.py    # WES + RNA-seq integration
│   ├── run_immune_alignment.py       # Immune sample alignment (normal baseline)
│   └── run_fusion_calling.py         # STAR chimeric + Arriba fusion detection
│
├── visualization/
│   ├── run_fusion_diagrams_all.py    # Single two-panel fusion diagrams (V4 style)
│   ├── run_fusion_all_v5.py          # Two-panel V7 style diagrams
│   └── run_all_patients_v5.py        # Per-patient A4 landscape fusion sheets
│
├── figures/
│   └── figure_3i_V6.png             # Pre vs Post fusion heatmap
│
└── README.md
```

## Pipeline

```
RNA-seq BAMs -> STAR chimeric re-alignment -> Arriba v2.4.0 -> Confidence filtering
    -> Pre vs Post comparison -> Heatmap + Coverage diagrams
```

### Step 1: STAR Chimeric Re-alignment
Re-align existing BAMs with `--chimOutType WithinBAM HardClip` for Arriba compatibility.

### Step 2: Arriba Fusion Calling
Detect fusions using Arriba v2.4.0 with hg38 blacklist and known fusion databases.

### Step 3: Confidence Filtering
Retain only high and medium confidence fusions (140 -> 35).

### Step 4: Pre vs Post Comparison
Classify each fusion as Pre-only, Post-only, or Both.

### Step 5: Visualization
- Cohort-level heatmap (Figure 3i style)
- Per-fusion two-panel coverage diagrams (Figure 3b style)
- Per-patient A4 landscape fusion sheets

## Software

| Tool | Version | Purpose |
|------|---------|---------|
| STAR | 2.7.11b | Chimeric RNA-seq alignment |
| Arriba | 2.4.0 | Gene fusion detection |
| samtools | 1.21 | BAM processing |
| pysam | latest | Coverage extraction |
| matplotlib | 3.10 | Visualization |
| scipy | latest | Spline interpolation |
| Modal | latest | Cloud execution |

## References

1. Yudina et al. Clinical and analytical validation of a combined RNA and DNA exome assay across a large tumor cohort. *Communications Medicine* **5**, 236 (2025). https://doi.org/10.1038/s43856-025-00934-3

2. Cha et al. Personalized neoantigen vaccines as early intervention in untreated patients with lymphoplasmacytic lymphoma: a non-randomized phase 1 trial. *Nature Communications* **15**, 6608 (2024). https://doi.org/10.1038/s41467-024-50880-2

## License

MIT License
