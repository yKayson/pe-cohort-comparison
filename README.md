# Do preeclampsia protein signatures differ between cohorts, and does maternal BMI explain it?

BIOM 5350 / GCB535 final project — Kayson Yao

A per-protein reanalysis of two SomaScan plasma proteomics cohorts (Stanford and Detroit)
asking whether the preeclampsia-associated change in each protein differs between cohorts,
and whether maternal BMI accounts for that difference.

**Headline result.** 219 of 1,116 shared proteins (19.6%) show a significantly different
preeclampsia effect between the two cohorts at FDR < 0.05. Adjusting for maternal BMI shrinks
the median interaction by 3.6% and leaves 89% of those proteins significant, so BMI does not
explain the discrepancy.

---

## Repository contents

```
pe-cohort-comparison/
├── README.md                          this file
├── IMPLEMENTATION_PLAN.md             scope, pipeline, validation, risks
├── requirements.txt                   pip dependencies
├── environment.yml                    conda environment (Python 3.14)
├── LICENSE                            MIT (code only; see note on data licence below)
├── .gitignore                         excludes data, results and the write-up
│
└── notebooks/
    └── PE_cohort_comparison.ipynb     the complete analysis, top to bottom
```

Running the notebook creates two further directories, neither of which is tracked:

```
data/     PE_proteomics.xlsx          downloaded from figshare on first run
results/  figure1_cohort_scatter.png  PE effects, cohort vs cohort
          figure2_forest_plot.png     DISPLAY ITEM OF MERIT
          per_protein_results.csv     all 1,116 proteins, both models
```

## Data

The dataset is public and downloads itself. No manual steps are required, and nothing under
`data/` is tracked in this repository.

**Proteomic Models in Preeclampsia**, figshare, DOI
[10.6084/m9.figshare.7962998](https://doi.org/10.6084/m9.figshare.7962998), licence CC BY 4.0.
The notebook creates `data/` and fetches `https://ndownloader.figshare.com/files/14826437`
into it (~7 MB) the first time it runs, reusing the local copy thereafter.

### Workbook layout

Four sheets, two per cohort:

| Sheet | Contents |
|---|---|
| `Patient data Stanford` | One row per woman: ID, group, age, BMI, race, gravidity, parity |
| `Proteomic data Stanford` | SomaScan RFU values; rows 0–7 are reagent metadata, measurements start at row 8 |
| `Patient data Detroit` | As above |
| `Proteomic data Detroit` | As above |

In the proteomic sheets, row 0 holds SOMAmer reagent IDs, row 2 the target protein name and
row 5 the gene symbol. Columns 0–2 of the measurement rows hold patient ID, gestational age at
draw (weeks) and clinical group. Section 2 of the notebook implements this parsing.

The dataset accompanies Ghaemi et al. (2022); the Detroit cohort was originally described in
Erez et al. (2017). Both are cited in full under References below.

## How to run
### Run from terminal
```bash
git clone https://github.com/ykayson/pe-cohort-comparison.git
cd pe-cohort-comparison

# conda (recommended -- pins Python 3.14):
conda env create -f environment.yml && conda activate pe-proteomics

# or pip:
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

jupyter notebook notebooks/PE_cohort_comparison.ipynb
```
### Run from notebook UI
First run the first cell which has 
```bash
%pip install openpyxl
```
Then run all cells from top to bottom. The notebook is strictly sequential — no cell depends
on anything defined below it, and nothing needs to be run out of order.

**Runtime: roughly 7 minutes.** The two modelling cells fit 1,116 linear mixed models each
(2,232 in total) and print progress every 300 proteins. Everything else runs in seconds.

Running the notebook regenerates both figures and the results table in `results/`, overwriting
the committed copies with identical output.

## Analysis workflow

| Section | What it does |
|---|---|
| 1 | Imports and path setup |
| 2 | Download and parse the four workbook sheets |
| 3 | Build the analysis table: shared proteins, GA < 33 weeks, log2 transform, cohort summary |
| 4 | Define the mixed model and the per-protein fitting function |
| 5 | Fit the base model; count cohort-dependent PE effects; gestational-age positive control; Figure 1 |
| 6 | Refit with maternal BMI; quantify shrinkage |
| 7 | Figure 2 — the display item of merit |
| 8 | Inspect the identity of the top proteins |
| 9 | Conclusions, limitations, references |

### The model

For each shared protein, fitted across both cohorts jointly:

```
log2(protein) ~ PE * cohort + (GA + GA²) * cohort + (1 | woman)
```

- `PE * cohort` — the term of interest. With Detroit as reference, the `PE` coefficient is the
  Detroit effect, `PE + PE:cohort[T.Stanford]` is the Stanford effect, and the interaction is
  the difference between them.
- `(GA + GA²) * cohort` — a cohort-specific quadratic in gestational age, so that differences in
  when the two cohorts drew samples cannot masquerade as a preeclampsia difference.
- `(1 | woman)` — random intercept; each woman contributes 2–6 longitudinal samples.

The BMI model adds maternal BMI as a fixed effect and is otherwise identical. P-values for the
interaction are corrected across the 1,116 proteins by Benjamini–Hochberg.

### Preprocessing decisions

- **Shared proteins only** (1,116 of 1,305 and 1,125). The cohorts ran different SomaScan panel
  versions; a protein measured in one cohort cannot contribute to a between-cohort comparison.
- **Samples before 33 weeks** (630 of 764). Detroit's cases are all late-onset, so this keeps
  every sample pre-diagnosis and gives the cohorts a comparable window.
- **log2 transform.** Median raw intensity differs nearly two-fold between cohorts; on the log
  scale that becomes an additive shift absorbed by the `cohort` main effect, and coefficients
  read as log2 fold changes.

## Display item of merit

`results/figure2_forest_plot.png` — the PE effect with 95% confidence intervals in each cohort
for the 14 proteins with the strongest cohort differences, with BMI-adjusted Stanford estimates
overlaid as open circles. It is produced by section 7 of the notebook.

This repository tracks code only: `data/` and `results/` are populated when the notebook runs.
The source workbook downloads itself from figshare, and every figure and table is regenerated,
so a fresh clone reproduces the display item with no manual steps.

## Reproducibility notes

- All randomness-free: the models are deterministic maximum-likelihood fits, so repeated runs
  give identical numbers.
- Tested on Python 3.13 with numpy 2.5, pandas 3.0, statsmodels 0.15, scipy 1.18, matplotlib 3.11.
- `statsmodels` emits `ConvergenceWarning` for a handful of proteins where the random-intercept
  variance is estimated at zero. These are suppressed inside the fitting loop; all 1,116 models
  converge, and the `converged` flag is checked and reported.

## Licence

Code in this repository is MIT licensed. The underlying dataset is CC BY 4.0 and belongs to
Ghaemi et al.; please cite the dataset DOI and the associated publications if you reuse it.

## References

1. Ghaemi MS, Tarca AL, Romero R, et al. Proteomic signatures predict preeclampsia in
   individual cohorts but not across cohorts — implications for clinical biomarker studies.
   *J Matern Fetal Neonatal Med.* 2022;35(25):5621–5628.
2. Erez O, Romero R, Maymon E, et al. The prediction of late-onset preeclampsia: results from a
   longitudinal proteomics study. *PLoS One.* 2017;12(7):e0181468.
3. Ghaemi MS, et al. Proteomic Models in Preeclampsia [dataset]. figshare; 2019.
   doi:10.6084/m9.figshare.7962998
