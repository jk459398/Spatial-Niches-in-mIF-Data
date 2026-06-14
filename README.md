# Project 4: Spatial Niches in mIF Data

Systems Biology, University of Warsaw, MIM

Analysis of the lung tumour microenvironment using spatial neighbourhood features from multiplexed immunofluorescence (mIF) data.

---

## Requirements

Python 3.9+ with the following packages:

```
numpy
pandas
matplotlib
seaborn
scipy
scikit-learn
```

Install with:

```bash
pip install numpy pandas matplotlib seaborn scipy scikit-learn
```

---

## Input data

Place the cohort data folder in the repository root so the path looks like:

```
lung-cohort-tabular-data-small/
└── tsv/
    └── cells_properties/
        ├── patient1.tsv
        ├── patient2.tsv
        └── ...
```

The notebook expects 15 `.tsv` files (one per patient). Each file must contain at minimum the columns:

| Column | Description |
|--------|-------------|
| `nucleus.x`, `nucleus.y` | Cell coordinates (µm) |
| `cell.type` | Cell type label (e.g. `Tcell`, `Macrophage`, …) |
| `tissue.type` | `tumor` or `stroma` |
| `in.ROI.tumor_tissue` | Boolean — whether the cell is inside the annotated tumour ROI |

If your files are gzip-compressed (`.tsv.gz`), change one line in the setup cell:

```python
patient_files = sorted(glob.glob(os.path.join(DATA_DIR, "*.tsv.gz")))
```

---

## How to run

Open and run `Project4_clean.ipynb` top to bottom. The notebook must be run from the repository root (the directory that contains `lung-cohort-tabular-data-small/`).

```bash
cd <repo-root>
jupyter notebook Project4_clean.ipynb
```

Run all cells in order — each section depends on variables computed in the previous one:

1. **Setup cell** — imports, constants, loads `patient_files`
2. **D1** — border distances and T-cell infiltration scores for all 15 patients
3. **D2** — Moran's I spatial clustering with permutation null
4. **D3** — patient stratification (feature matrix → PCA → K-means)

There are no hidden manual steps. All intermediate results are computed inside the notebook.

---

## Outputs

The notebook saves the following figures to the working directory:

| File | Content |
|------|---------|
| `d1_distributions_<patient>.png` | Border-distance KDE per cell type (example patient) |
| `d1_tcell_profile_<patient>.png` | T-cell infiltration profile by distance bin |
| `d1_all_patients_ranking.png` | T-cell infiltration score ranked across all 15 patients |
| `d2_morans_i.png` | Moran's I and Z-scores for all cell types (example patient) |
| `d2_cross_patient_moran.png` | T-cell Moran's I across all 15 patients |
| `d3_pca_stratification.png` | PCA biplot with K-means cluster labels |

---

## Analysis overview

### D1 — Immune-cell infiltration profiles

For each cell the Euclidean distance to the nearest cell of the opposite tissue type is computed (border distance). The T-cell infiltration score is the **median border distance of T cells inside the tumour ROI** (`in.ROI.tumor_tissue == True`). Higher values indicate deeper penetration into the tumour core.

Thresholds used for biological interpretation:
- < 20 µm → immune-excluded
- 20–60 µm → mixed / intermediate
- \> 60 µm → infiltrated

### D2 — Moran's I spatial clustering

Moran's I is computed on a k-NN graph (k = 10) for each cell type as a binary indicator. Statistical significance is assessed via 500 random label permutations. Values near +1 indicate tight spatial clustering; values near 0 indicate random distribution.

### D3 — Patient stratification

A 14-dimensional feature vector is built per patient:
- 6 niche fractions (KMeans on neighbourhood composition, **one global model** fitted across all patients)
- 6 niche self-adjacency values
- T-cell infiltration score (from D1)
- T-cell Moran's I (from D2)

Features are z-scored, reduced with PCA (5 components), and clustered with K-means (k = 3) on the first 3 PCs.

---

## Key implementation notes

- **Global niche model**: a single KMeans is fitted on pooled neighbourhood composition vectors from all 15 patients. Each patient then uses `predict()` rather than `fit_predict()`, ensuring niche labels are comparable across patients.
- **ROI filter**: the infiltration score uses `in.ROI.tumor_tissue` to restrict to pathologist-annotated tumour ROI, not the broader `tissue.type == "tumor"` mask.
- **Reproducibility**: `random_state=42` and `np.random.seed(42)` are set at the top of every stochastic step.
