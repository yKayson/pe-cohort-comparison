# Data

This directory is empty in the repository by design. The source workbook is ~7 MB and is
downloaded automatically into this folder the first time
`notebooks/PE_cohort_comparison.ipynb` is run.

## Source

**Proteomic Models in Preeclampsia** (dataset)
Ghaemi MS, Tarca AL, Romero R, et al. figshare, 2019.
DOI: [10.6084/m9.figshare.7962998](https://doi.org/10.6084/m9.figshare.7962998)
Licence: CC BY 4.0

Direct download used by the notebook:
`https://ndownloader.figshare.com/files/14826437` → saved as `data/PE_proteomics.xlsx`

## Contents of the workbook

Four sheets, two per cohort:

| Sheet | Contents |
|---|---|
| `Patient data Stanford` | One row per woman: ID, group, age, BMI, race, gravidity, parity |
| `Proteomic data Stanford` | SomaScan RFU values; rows 0–7 are reagent metadata, measurements start at row 8 |
| `Patient data Detroit` | As above |
| `Proteomic data Detroit` | As above |

In the proteomic sheets, row 0 holds SOMAmer reagent IDs, row 2 the target protein name and
row 5 the gene symbol. Columns 0–2 of the measurement rows hold patient ID, gestational age
at draw (weeks) and clinical group.

## Associated publication

Ghaemi MS, Tarca AL, Romero R, et al. Proteomic signatures predict preeclampsia in individual
cohorts but not across cohorts — implications for clinical biomarker studies.
*J Matern Fetal Neonatal Med.* 2022;35(25):5621–5628.

The Detroit cohort was originally described in Erez O, Romero R, Maymon E, et al.
*PLoS One.* 2017;12(7):e0181468.
