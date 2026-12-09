# Do preeclampsia protein signatures differ between cohorts, and does maternal BMI explain it?

**Kayson Yao** — BIOM 5350 / GCB535 Final Project
Code: `https://github.com/<your-username>/pe-cohort-comparison`

## Introduction and Rationale

Preeclampsia (PE) affects roughly 5% of pregnancies and remains a leading cause of maternal and
perinatal morbidity. Because it is preceded by weeks of subclinical placental and vascular
change, plasma proteomics has been an attractive route to early prediction. The obstacle is
reproducibility: candidate protein markers reported in one cohort frequently fail to replicate
in another.

Ghaemi et al. (2022) demonstrated this directly. Using the aptamer-based SomaScan platform in
two independent pregnancy cohorts — one at Stanford, one in Detroit — they trained multi-protein
classifiers that predicted PE well within each cohort but collapsed to near-chance when applied
across cohorts. Models predicting gestational age (GA), by contrast, transferred almost
perfectly. The authors attributed the PE failure to the biological heterogeneity of the
syndrome.

That explanation is plausible but untested, and a multi-protein classifier is a blunt instrument
for examining it: when a model fails to transfer, one cannot tell whether every protein shifted
slightly or a few shifted drastically. This project therefore asks the single-protein version of
the question:

> **For each protein measured in both cohorts, does the PE-associated change differ between
> cohorts, and is that difference explained by maternal body mass index?**

Maternal BMI is the natural first candidate. Obesity is an established PE risk factor, women
with PE are heavier than controls in both cohorts, and — critically — the size of that gap
differs between them (Stanford 22.3 → 28.0 kg/m²; Detroit 25.8 → 30.0 kg/m²). Any protein whose
abundance tracks BMI would therefore show a larger apparent PE effect at Stanford through that
imbalance alone, generating a cohort difference with no PE-specific cause.

**Hypotheses.** (H1) A substantial fraction of proteins show cohort-dependent PE effects, while
GA effects agree — localising the failure to PE rather than to assay incompatibility.
(H2) Adjusting for maternal BMI materially reduces those cohort differences.

## Methods and Dataset Description

**Data.** The dataset is public: *Proteomic Models in Preeclampsia*, figshare,
doi:10.6084/m9.figshare.7962998, CC BY 4.0, released with Ghaemi et al. (2022); the Detroit
cohort was originally described by Erez et al. (2017). A single workbook holds SomaScan relative
fluorescence values and patient covariates for both cohorts. Stanford contributes 98 samples
from 36 women (18 PE, of which 5 early- and 13 late-onset; 18 term controls), Detroit 666
samples from 166 women (76 late-onset PE, 90 controls), with 2–6 longitudinal samples per woman.

**Preprocessing.** Three decisions shape the comparison. First, only the 1,116 SOMAmer reagents
present in both cohorts were retained, since the two were run on different panel versions (1,305
vs 1,125 reagents). Second, samples drawn at or after 33 weeks were excluded: Detroit's cases
are exclusively late-onset, so later draws risk postdating diagnosis, and the cut gives both
cohorts a comparable pre-diagnosis window. This leaves **630 samples from 202 women** (Stanford
96/36, Detroit 534/166). Third, intensities were log2-transformed. Median raw intensity differs
nearly two-fold between cohorts; on the log scale this becomes an additive shift absorbed by the
cohort main effect, and model coefficients read directly as log2 fold changes.

**Statistical model.** For each of the 1,116 proteins, a linear mixed model was fitted across
both cohorts jointly (`statsmodels` `MixedLM`, REML):

```
log2(protein) ~ PE * cohort + (GA + GA²) * cohort + (1 | woman)
```

With Detroit as the reference level, the `PE` coefficient estimates the Detroit PE effect,
`PE + PE:cohort` the Stanford effect, and the **interaction term is the difference between
them** — the single quantity this project tests. The cohort-specific quadratic in gestational
age prevents differences in sampling time (median 16.0 vs 19.8 weeks in controls) from
presenting as a PE difference. The random intercept per woman accounts for repeated measures;
treating the 630 samples as independent would understate standard errors. Interaction p-values
were corrected across proteins by Benjamini–Hochberg at FDR < 0.05. The BMI model is identical
with maternal BMI added as a fixed effect (three samples from one Stanford woman lacking BMI
were dropped). As a positive control, the `GA × cohort` interaction from the same fits was
tested identically. All 1,116 models converged in both specifications.

## Results and Interpretation

**PE effects are strongly cohort-dependent (H1 supported).** 219 of 1,116 proteins (19.6%) show
a significantly different PE effect between cohorts at FDR < 0.05. Across all proteins the two
cohorts' PE effects correlate at only r = 0.23, falling to r = 0.09 among the significant
subset. Of those 219, only 118 agree even in direction; 101 point opposite ways. This reproduces
Ghaemi et al.'s classifier result at single-protein resolution and shows it is not a diffuse
effect — a fifth of the measured proteome behaves differently between sites.

**The assay is comparable (positive control passes).** GA × cohort interactions reach
significance for 119 proteins (10.7%), roughly half as often as PE. Gestational age — large,
well-characterised, and identical biology at both sites — replicates substantially better than
PE does, confirming the two datasets can be meaningfully compared and that the failure is
specific to PE rather than a general incompatibility.

**BMI does not explain the difference (H2 rejected).** After BMI adjustment, 200 proteins remain
significant and 195 of the original 219 (89%) survive. The median absolute interaction falls
from 0.1735 to 0.1672 — a 3.6% reduction. A paired Wilcoxon test on the significant set returns
p = 1.6 × 10⁻²⁶, which deserves comment: the shrinkage is highly significant because it is
*consistent* across 219 proteins, not because it is *large* in any of them. A systematic 3%
change is trivially detectable at that sample size and practically meaningless. Reporting the
p-value without the effect size would badly misrepresent the result.

**An unplanned observation points elsewhere.** The disagreement is asymmetric. Detroit's PE
effects cluster tightly around zero across essentially the whole proteome while Stanford's
spread several times wider (Figure 1). The cohorts are not giving conflicting answers so much as
Stanford carrying a large source of between-group variation that Detroit lacks entirely.
The identity of the top hits sharpens this: MAPK1, PPIA, CSK, TPT1, RAC1, the 14-3-3 protein
family, MDH1, TPI1 and HSP90 are **intracellular proteins** with no physiological role in
circulation, and each shows a near-zero effect in Detroit against a large positive effect at
Stanford (Figure 1, display item). This is the signature of haemolysis or incomplete cell
removal during plasma preparation, which releases cytoplasmic contents that SomaScan readily
detects. If Stanford's PE samples were handled differently from its controls — a plausible
difference in collection protocol or processing delay between a case and a routine term delivery
— intracellular proteins would appear elevated in exactly this pattern. This interpretation was
generated by the result rather than predicted, and should be treated as a hypothesis.

**Limitations.** Race, study site, assay batch and panel version are perfectly confounded with
cohort — Stanford's women are 32/36 Caucasian, Detroit's 156/166 African American — so no
analysis of these two datasets can attribute the residual difference to any one of them.
Stanford contributes only 36 women, so interaction estimates involving it are imprecise and a
non-significant interaction is not evidence of a shared effect. The haemolysis hypothesis
requires markers such as free haemoglobin that this dataset does not contain.

## Display Item of Merit

**Figure 1.** PE effect (log2 fold change, 95% CI) in each cohort for the 14 proteins with the
strongest cohort-dependent effects, ranked by interaction p-value. Blue: Detroit. Red: Stanford.
Open circles: the Stanford estimate after adjusting for maternal BMI. Detroit effects uniformly
straddle zero while Stanford effects are large and positive; the BMI-adjusted estimates sit
almost exactly on the unadjusted ones, showing visually that BMI accounts for essentially none
of the discrepancy. Nearly every protein shown is intracellular.

![Figure 1](../results/figure2_forest_plot.png)

*Generated by section 7 of `notebooks/PE_cohort_comparison.ipynb`; saved as
`results/figure2_forest_plot.png`.*

## References

1. Ghaemi MS, Tarca AL, Romero R, et al. Proteomic signatures predict preeclampsia in individual
   cohorts but not across cohorts — implications for clinical biomarker studies.
   *J Matern Fetal Neonatal Med.* 2022;35(25):5621–5628. doi:10.1080/14767058.2021.1888915
2. Erez O, Romero R, Maymon E, et al. The prediction of late-onset preeclampsia: results from a
   longitudinal proteomics study. *PLoS One.* 2017;12(7):e0181468.
   doi:10.1371/journal.pone.0181468
3. Ghaemi MS, Tarca AL, Romero R, et al. Proteomic Models in Preeclampsia [dataset]. figshare;
   2019. doi:10.6084/m9.figshare.7962998
4. Gold L, Ayers D, Bertino J, et al. Aptamer-based multiplexed proteomic technology for
   biomarker discovery. *PLoS One.* 2010;5(12):e15004. doi:10.1371/journal.pone.0015004
5. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful
   approach to multiple testing. *J R Stat Soc Series B.* 1995;57(1):289–300.
