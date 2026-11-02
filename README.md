# Quantitative Neuropathology & Spatial Microglial-Amyloid Stoichiometry in Alzheimer’s Disease: Multi-Regional Analysis & Non-Parametric Modeling

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Data Source: SEA-AD](https://img.shields.io/badge/Data-SEA--AD%20Atlas-green.svg)](https://data.sea-ad.org/)

---

## Project Overview

Traditional staging systems for Alzheimer’s Disease (AD) rely on discrete clinical or neuropathological categorizations (e.g., Braak staging, CERAD scores), which often fail to capture the continuous, non-linear spectrum of neurodegenerative progression and local microglial neuroprotective responses. The **Seattle Alzheimer’s Disease Brain Cell Atlas (SEA-AD)** quantitative neuropathology dataset provides high-resolution, HALO image analysis metrics across diverse cortical and allocortical structures.

This repository presents a computational and statistical framework to evaluate multi-regional biomarker dynamics, microglial-amyloid plaque barrier stoichiometry (`IBA1+ / 6E10+` colocalization), and unsupervised multivariable phenotyping across the official SEA-AD quantitative neuropathology studies:
* **Travaglini et al. (2026)**: Multi-region quantitative neuropathology across coarse grey matter regions (Aβ 6E10, pTau AT8, IBA1, GFAP, NeuN, pTDP-43, α-synuclein).
* **Kana et al. (2026)**: Comparative quantitative metrics in the Caudate Head (CaH).
* **Single-Region High-Resolution Profiles**: Regional breakdowns across Neocortex (e.g., `MTG`, `STG`, `DFC`, `ITG`, `FI`, `AnG`, `V1C`/`ESOC`) and Allocortex/Limbic structures (`Hip-MEC`, `CaH`).

---

## Key Scientific Questions & Analytical Objectives

1. **Microglial-Amyloid Barrier Stoichiometry:** How does microglial plaque encapsulation efficiency (`Colocalized 6E10 with IBA1 / Total 6E10`) vary across brain regions, and does microglial exhaustion correlate with uncompacted amyloid plaque expansion?
2. **Selective Regional Vulnerability & Spatial Pathology:** How do pTau (`AT8`) and Amyloid-β (`6E10`) surface densities (`% Area` and `cells/mm²`) diverge between allocortical regions (Hippocampus/Entorhinal cortex `Hip-MEC`) and neocortical regions (`DFC`, `MTG`, `V1C`)?
3. **Multivariable Donor Phenotyping (PCA):** Can unsupervised dimensionality reduction on multi-regional pathology metrics uncover distinct donor clusters (e.g., *tau-dominant*, *amyloid-dominant*, vs. *neuroinflammation-heavy* profiles)?
4. **Robust Non-Parametric Statistical Inference:** How do bootstrap estimations and paired non-parametric tests validate regional differences without making Gaussian normality assumptions on skewed neuropathological data?

---

## Methodology & Statistical Pipeline

### 1. Data Integrity & Automated Sanity Checks
* **Stereological Normalization:** Standardized all metrics to tissue area (`mm²`) to eliminate slide surface area confounds.
* **Deprecation & Curation Cautions:** Automated filtering of deprecated tabs (e.g., `Gabitto 2024 (deprecated; MTG)`) to prevent stale assay panel mixing.
* **Zero-Inflation & Missing Assay Detection:** Distinguished true biological zeros from unmeasured staining panels (`NaN` values) across regional slides.

### 2. Microglial Stoichiometry & Multivariable Phenotyping
* **Colocalization & Barrier Ratios:** Calculated microglial-to-amyloid colocalization fractions (`Colocalized Objects / Total 6E10 Objects`) to evaluate microglial plaque barrier compaction.
* **Log Transformation & Dimensionality Reduction:** Applied `log10(x + 1)` scaling to raw density metrics followed by Principal Component Analysis (PCA) to map multidimensional pathological trajectories across donors.

### 3. Non-Parametric Hypothesis Testing & Bootstrapping
* **Paired & Unpaired Wilcoxon Tests:** Wilcoxon signed-rank tests for matched intra-donor regional comparisons (e.g., `Hip-MEC` vs. `DFC` pTau load) and Mann-Whitney U tests across independent groups with False Discovery Rate (FDR) correction.
* **Effect Size Metrics:** Computed median difference (`Δ Median`) as a robust non-parametric measure of location shift.
* **Bootstrap Resampling:** 1,000–10,000 iteration bias-corrected bootstrap resampling to generate 95% Confidence Intervals (95% CI) for medians and paired differences.

---

## Repository Structure

```text
.
├── data/
│   └── 6a4579d1d67150b0e69ad044_sea-ad-quantitative-neuropathology-063026.xlsx   # SEA-AD primary QNP dataset
├── notebooks/
│   ├── 01_qc_and_curation.ipynb                 # Automated quality control, area scaling, & NaN handling
│   ├── 02_regional_vulnerability.ipynb          # Non-parametric stats, Wilcoxon tests, & FDR correction
│   ├── 03_microglial_stoichiometry.ipynb        # IBA1/6E10 colocalization ratios & barrier efficiency
│   ├── 04_pca_phenotyping.ipynb                 # Multivariable donor PCA & pathological clustering
│   └── 05_pseudo_progression.ipynb              # Continuous pseudo-progression trajectory modeling
├── src/
│   ├── __init__.py
│   ├── data_loader.py                           # Multi-tab data ingestion & filtering module
│   ├── stats.py                                 # Custom bootstrapping & non-parametric statistical wrappers
│   └── visualization.py                         # Publication-ready Seaborn/Matplotlib style configs
├── outputs/
│   ├── figures/                                 # Generated high-resolution figures (PNG/SVG)
│   └── tables/                                  # Exported statistical summaries (CSV)
├── requirements.txt                             # Python dependencies
├── LICENSE                                      # MIT License
└── README.md                                    # Project documentation

Summary of Findings (Dataset Overview)
| Study / Region Cohort | Donors (n) | Primary Metrics Analyzed | Core Analytical Focus |
|---|---|---|---|
| Travaglini 2026 (Multi-Region) | Multi-Region Cohort | 6E10, AT8, IBA1, GFAP, NeuN, pTDP-43, α-Syn | Coarse grey matter regional vulnerability trajectories across Neocortex and Allocortex |
| Kana 2026 (CaH) | Caudate Head Sub-Cohort | AT8, pTDP-43, 6E10, IBA1, Tangle Density | Subcortical striatal tau/amyloid concordance and tangle density scaling |
| Individual Region Panels (AnG, CaH, DFC, FI, Hip-MEC, ITG, MTG, STG, VIC-ESOC) | Matched Donor Slides | % Area, Object Densities (objects/mm²), Colocalization | Microglial barrier stoichiometry, layer-specific pathology, and allocortex vs. neocortex resistance |
Quick Start & Installation
Prerequisites
 * Python 3.10 or higher
 * pip package manager
Installation
 * Clone the repository:
   git clone [https://github.com/your-username/emory-sea-ad-qnp-analysis.git](https://github.com/your-username/emory-sea-ad-qnp-analysis.git)
cd emory-sea-ad-qnp-analysis

 * Create and activate a virtual environment:
   python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

 * Install dependencies:
   pip install -r requirements.txt

 * Run the pipeline scripts or notebooks:
   python src/data_loader.py
python src/stats.py
jupyter lab notebooks/

Dependencies
 * Pandas – Data wrangling, area normalization, and tabular processing
 * NumPy – High-performance array operations and vectorized bootstrap resampling
 * SciPy – Non-parametric statistical testing (scipy.stats.wilcoxon, scipy.stats.mannwhitneyu)
 * Matplotlib & Seaborn – Publication-ready visualization (heatmaps, boxplots, KDE curves)
 * Scikit-Learn – Dimensionality reduction (PCA) and Feature Scaling
 * OpenPyXL – Excel workbook multi-sheet parsing
> Data Credit: All primary quantitative neuropathology data sourced from the Seattle Alzheimer’s Disease Brain Cell Atlas (SEA-AD).
> This repository was built as an independent computational neuroscience project demonstrating workflow reproducibility, non-parametric statistical rigor, and microglial-amyloid stoichiometry analysis applied to human post-mortem neurodegeneration datasets.
> 

