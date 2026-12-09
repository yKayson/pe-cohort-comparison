# GCB535 Final Project — Implementation Plan

Kayson Yao · 8 December 2026

Per-protein reanalysis of two SomaScan plasma proteomics cohorts, testing whether the preeclampsia effect on each protein differs between cohorts and whether maternal BMI explains that difference.

## 1. Objective and scope

Ghaemi et al. (2022) trained multi-protein classifiers for preeclampsia (PE) in two SomaScan cohorts and found they predicted well within each cohort but failed across them, attributing this to the biological heterogeneity of PE. This project tests the single-protein version of that question:

> For each protein measured in both cohorts, does the PE-associated change differ between cohorts, and is that difference explained by maternal BMI?

**Scope reduction after reviewer feedback.** The proposal tested three candidate explanations for cohort differences — maternal BMI, timing in pregnancy, and PE subtype. The reviewer noted that the mixed model plus three explanatory variables was too much for the project's scope and recommended showing work for a single comparison. The implementation therefore keeps the core interaction test and **one** explanation, maternal BMI, selected because the case-control BMI gap differs measurably between cohorts (Stanford 22.3 → 28.0 kg/m²; Detroit 25.8 → 30.0 kg/m²) and so is the most plausible confounder. The timing and subtype analyses were dropped.

**One further change from the proposal.** The proposed cohort-specific natural spline for gestational age produced a rank-deficient design in the smaller Stanford cohort and failed to converge. It was replaced with a cohort-specific quadratic, which retains flexible GA adjustment and converged on all 1,116 proteins.

**Deliverables.** A three-page write-up; a public, clonable GitHub repository containing the analysis notebook, a README, and the results; and a display item of merit (forest plot) reproducible by running the notebook.

## 2. Data

**Source.** *Proteomic Models in Preeclampsia*, figshare, [doi:10.6084/m9.figshare.7962998](https://doi.org/10.6084/m9.figshare.7962998), licence CC BY 4.0, released with Ghaemi et al. (2022). The Detroit cohort was originally described by Erez et al. (2017).

**Access.** A single 7 MB workbook holding four sheets (patient covariates and SomaScan relative fluorescence values for each cohort). It is public and requires no credentials. The notebook locates it automatically: on CoCalc it reads the workbook from the course upload folder (`P00_Final_Project_Data`, else `P00_Final_Project`), and anywhere else it downloads the file into `data/` and caches it. No manual step is needed and no data file is committed to the repository.

**Raw contents.** Stanford: 98 samples from 36 women (18 PE — 5 early-onset, 13 late-onset — and 18 term controls). Detroit: 666 samples from 166 women (76 late-onset PE, 90 controls). Each woman contributes 2–6 longitudinal samples.

**Preprocessing decisions.** Three, each affecting what the comparison can mean:

| Decision | Effect | Rationale |
| --- | --- | --- |
| Keep only SOMAmers in both cohorts | 1,116 of 1,305 / 1,125 retained | The cohorts ran different panel versions; a protein measured in one cannot support a between-cohort comparison |
| Restrict to gestational age < 33 weeks | 630 of 764 samples retained (Stanford 96/36 women, Detroit 534/166) | Detroit's cases are all late-onset, so later draws risk postdating diagnosis; this gives both cohorts a comparable pre-diagnosis window |
| log2-transform intensities | — | Median raw intensity differs nearly two-fold between cohorts; on the log scale this becomes an additive shift absorbed by the cohort main effect, and coefficients read as log2 fold changes |

Three samples from one Stanford woman lack a BMI value and drop out of the BMI-adjusted model only.

## 3. Analysis pipeline

Implemented end to end in `notebooks/PE_cohort_comparison.ipynb`, strictly sequential — no cell depends on anything defined below it. Total runtime about 7 minutes, dominated by the two model-fitting steps.

1. **Download and parse** the four workbook sheets. The protein sheets need custom parsing: rows 0–7 hold reagent metadata (row 0 SOMAmer ID, row 2 target name, row 5 gene symbol) and measurements begin at row 8.
2. **Build the analysis table** — prefix patient IDs by cohort, derive a binary PE indicator from the differing group labels, merge covariates, intersect to shared proteins, filter to GA < 33 weeks, log2-transform, and centre gestational age.
3. **Describe the cohorts** — sample and woman counts, median GA, BMI and age by cohort and PE status. This is where the BMI asymmetry that motivates step 6 becomes visible.
4. **Fit the base model** — one linear mixed model per protein (`statsmodels` `MixedLM`, REML), 1,116 fits.
5. **Test and correct** — extract the interaction coefficient, apply Benjamini–Hochberg across proteins, and run the gestational-age positive control from the same fits.
6. **Fit the BMI-adjusted model** — identical specification with maternal BMI added, 1,116 further fits; compare counts and interaction magnitudes against the base model.
7. **Produce figures** — cohort-versus-cohort scatter of PE effects, and the forest plot that serves as the display item.
8. **Export** — write both figures and the full per-protein results table to `results/`.

### Model specification

For each protein, fitted across both cohorts jointly:

```latex
\log_2(\text{protein}) \sim \text{PE} \times \text{cohort} + (\text{GA} + \text{GA}^2) \times \text{cohort} + (1 \mid \text{woman})
```

With Detroit as the reference level, the `PE` coefficient estimates the Detroit effect, `PE + PE:cohort` the Stanford effect, and **the interaction term is the quantity under test** — the difference between them. The cohort-specific quadratic in gestational age prevents differing sampling times from presenting as a PE difference. The random intercept per woman accounts for the 2–6 repeated samples each contributes; treating them as independent would understate standard errors.

**Statistical approach.** Benjamini–Hochberg FDR control at 0.05 across the 1,116 proteins, applied separately to the PE and GA interaction tests. Effect sizes are reported alongside p-values throughout, because the BMI comparison yields a highly significant but negligible shrinkage — a case where the p-value alone would mislead.

## 4. Software environment

Python, with the analysis developed and executed on Python 3.13 and the target environment moving to Python 3.14. All required packages have Python 3.14 builds on both Apple Silicon and Linux.

| Package | Version used | Role |
| --- | --- | --- |
| python | 3.13 (tested) / 3.14 (target) | — |
| statsmodels | 0.15.0 | `MixedLM` linear mixed models; Benjamini–Hochberg correction |
| pandas | 3.0.5 | Data manipulation and the Excel reader |
| numpy | 2.5.3 | Numerics |
| scipy | 1.18.1 | Pearson correlation, Wilcoxon signed-rank test |
| matplotlib | 3.11.2 | Both figures |
| openpyxl | 3.1.5 | `.xlsx` parsing backend |
| jupyterlab / ipykernel | current | Notebook execution; `ipykernel` is required for VS Code |

**Reproduction by the grader.** Clone the repository, install from `requirements.txt` (pip) or `environment.yml` (conda), and run the notebook top to bottom. The data downloads itself. No seeds are needed — the mixed models are deterministic maximum-likelihood fits, so repeated runs give byte-identical numbers.

```bash
git clone https://github.com/<username>/pe-cohort-comparison.git
cd pe-cohort-comparison
conda env create -f environment.yml && conda activate pe-proteomics
jupyter lab notebooks/PE_cohort_comparison.ipynb
```

## 5. Deliverables and repository structure

Two submissions: the write-up (50%) and the code repository (50%).

```
pe-cohort-comparison/
├── README.md                          contents, data provenance, how to run, model spec
├── IMPLEMENTATION_PLAN.md             this document
├── requirements.txt                   pip dependencies
├── environment.yml                    conda environment (Python 3.14)
├── LICENSE                            MIT (code only)
├── .gitignore                         excludes data, results and the write-up
└── notebooks/
    └── PE_cohort_comparison.ipynb     the complete analysis, 21 markdown + 15 code cells
```

The repository tracks code and documentation only. Running the notebook creates two further directories, neither of which is tracked: `data/` (the workbook, downloaded or read from the CoCalc course folder) and `results/` (both figures and the per-protein results table). The write-up is submitted separately and is not in the repository.

Where each graded criterion is satisfied:

| Criterion | Weight | Where |
| --- | --- | --- |
| Introduction + rationale | 10% | Write-up §1 |
| Methods and dataset description | 10% | Write-up §2; `README.md` (Data section); this plan §2 |
| Results and interpretation | 10% | Write-up §3 |
| Display item of merit | 15% | Forest plot, write-up §4; regenerated into `results/` by notebook §7 |
| References | 5% | Write-up, end |
| Public and clonable | 10% | Public GitHub repository |
| README present and documented | 12.5% | `README.md`, which carries the data provenance and workbook layout |
| Code structured and commented | 12.5% | Notebook: a markdown cell explaining rationale precedes every code cell; strictly top-to-bottom |
| Code reproduces the display item | 15% | Notebook §7 regenerates `results/figure2_forest_plot.png` |

## 6. Timeline and status

| # | Milestone | Status | Notes |
| --- | --- | --- | --- |
| 1 | Proposal submitted | Complete | 25 Nov 2026 |
| 2 | Reviewer feedback received and scope reduced | Complete | Three explanations cut to one (BMI) |
| 3 | Data located, downloaded and verified | Complete | figshare workbook; counts checked against the publication |
| 4 | Preprocessing pipeline built | Complete | 630 samples, 202 women, 1,116 shared proteins |
| 5 | Base mixed model fitted across all proteins | Complete | 1,116/1,116 converged |
| 6 | Gestational-age positive control | Complete | 119 proteins (10.7%) |
| 7 | BMI-adjusted model fitted and compared | Complete | 1,116/1,116 converged |
| 8 | Figures and results export | Complete | Both figures plus the per-protein CSV |
| 9 | Notebook documented and verified end to end | Complete | 0 errors, 0 warnings, 7.1 min runtime |
| 10 | Write-up drafted | Complete | 1,409 words, within the three-page limit |
| 11 | Repository assembled with README | Complete | Local; pending push |
| 12 | Repository pushed to public GitHub | **Outstanding** | Needs `<username>` placeholders replaced first |
| 13 | Write-up converted to the required format | **Outstanding** | 11 pt, 0.75″ margins, figure embedded |
| 14 | Environment migrated to Python 3.14 and re-verified | **Outstanding** | Packages confirmed available; notebook not yet re-run on 3.14 |

## 7. Validation and reproducibility checks

- **Sample counts reconciled** against the source publication before modelling: 98/36 Stanford and 666/166 Detroit raw, 630 samples from 202 women after the GA filter.
- **Convergence checked explicitly.** Every fit records a `converged` flag; all 1,116 models converged in both the base and BMI specifications, and the count is printed rather than assumed.
- **A built-in positive control.** Gestational-age effects should agree between cohorts because the biology is identical at both sites. They differ significantly for 119 proteins against 219 for PE, confirming the datasets are comparable and that the failure is PE-specific rather than a general incompatibility.
- **Effect sizes reported with every p-value.** The BMI comparison returns p = 1.6 × 10⁻²⁶ for a 3.6% median shrinkage — significant only because it is consistent across 219 proteins. Reporting the p-value alone would invert the conclusion.
- **Deterministic.** No random seeds are involved; the models are maximum-likelihood fits, so reruns reproduce identical numbers.
- **Notebook verified end to end** from a clean kernel: 0 errors, 0 warning blocks, both figures rendered, 7.1 minutes.
- **Download path tested** independently of the cached copy, confirming the figshare URL returns all four sheets.

## 8. Risks and mitigations

| Risk | Mitigation |
| --- | --- |
| Confounding is irreducible — race, site, assay batch and panel version are all perfectly aligned with cohort (Stanford 32/36 Caucasian, Detroit 156/166 African American) | Stated as a hard limitation rather than adjusted away; no causal claim is made about which factor drives the residual difference |
| Stanford is small (36 women), so interaction estimates involving it are imprecise | Confidence intervals are reported throughout, and a non-significant interaction is explicitly not treated as evidence of a shared effect |
| Selecting one explanation (BMI) risks confirming a negative by omission | The gestational-age positive control shows the data can detect agreement when it exists, so the BMI null is informative rather than merely underpowered |
| The strongest hits are intracellular proteins, suggesting a pre-analytical artefact rather than biology | Reported as a hypothesis generated by the result, not a planned finding; testing it would need haemolysis markers absent from this dataset |
| Grader cannot reproduce the environment | `requirements.txt` and `environment.yml` pinned; data downloads automatically; notebook runs top to bottom with no manual steps |
| Runtime (~7 min) mistaken for a hang | Progress printed every 300 proteins and the expected runtime documented in the README |


## References

1. Ghaemi MS, Tarca AL, Romero R, et al. Proteomic signatures predict preeclampsia in individual cohorts but not across cohorts — implications for clinical biomarker studies. *J Matern Fetal Neonatal Med.* 2022;35(25):5621–5628.
2. Erez O, Romero R, Maymon E, et al. The prediction of late-onset preeclampsia: results from a longitudinal proteomics study. *PLoS One.* 2017;12(7):e0181468.
3. Ghaemi MS, et al. Proteomic Models in Preeclampsia [dataset]. figshare; 2019. doi:10.6084/m9.figshare.7962998
