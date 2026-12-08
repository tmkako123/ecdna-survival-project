# How to interpret this experiment

## What each comparison tests

M2 versus M1 asks whether maximum ecDNA copy number improves prognosis beyond age, sex and the six cancer histologies represented here. M3 versus M2 asks whether the **number of different annotated oncogenes carried on ecDNA** adds information beyond copy number. M4 versus M2 asks the analogous question about **reference enhancer density on ecDNA**. M5 versus M2 asks whether the two annotations jointly help. A forest can learn nonlinear relationships and interactions, but the presence of that capability does not establish that a particular interaction has been learned reliably.

A difference between M3/M4/M5 and M1 is not an isolated test of the new annotation: those models also include CN. The more specific biological comparisons therefore use M2 as their reference. All compared patients and evaluation folds are identical within a repeat. The endpoint sensitivity cohort has ten fewer patients and different folds; its scores cannot be subtracted from the primary scores as paired observations.

## What the two performance measures mean

**Uno C-index** measures how well predicted risk orders patients with different observed survival times, with inverse-censoring weights. Around 0.5 corresponds to chance-like ordering; higher is better. A gain of 0.01 is a one-percentage-point increase in weighted concordance, not a one-percent increase in survival or a change in the hazard ratio. It is not the percentage of patients whose survival time is predicted correctly.

**Integrated Brier score (IBS)** assesses predicted survival probabilities over a supported time interval, with censoring weights; lower is better. It reflects both discrimination and calibration and is not a pure calibration statistic. Its absolute value depends on outcome distribution and the evaluation interval. The training-derived interval is identical for paired models, but need not be identical across folds or endpoint cohorts. We therefore emphasize paired model differences within a fold and descriptive averages across repeats.

The three repeat dots indicate sensitivity to how patients are divided into folds. They are not three independent studies. The spread between them is not a confidence interval for a population effect. A favorable mean, or even three favorable repeats, does not itself supply a valid statistical-significance claim.

## Why model selection stays inside training data

The inner folds choose settings separately for every model. The outer fold evaluates a choice made without that fold's outcomes. Reading all outer scores and declaring the best mean model a validated winner would introduce another selection step. The separately reported **InnerSelected** strategy addresses that step: it chooses both the biological feature set and hyperparameters from inner scores, then evaluates the chosen family on the outer fold. Its predictions are reused from the already fitted selected forests; it is not an ensemble of all five models.

These safeguards reduce evaluation leakage within the current experiment. They do not erase the fact that the expansion was motivated by earlier inspection of these same patients. Independent external validation remains necessary for a clinical prediction claim.

## Why a null incremental result remains informative

A credible negative result means that these particular measurable summaries, under this cohort and validation design, did not demonstrate reliable incremental prediction. It does not mean that ecDNA is biologically irrelevant. Presence, abundance, gene identity, expressed cargo, enhancer activity, treatment response and longitudinal persistence are different quantities. A generic reference atlas cannot directly measure tumor-specific enhancer activity or the protein-mediated ecDNA segregation mechanism.

Conversely, an apparent predictive gain does not demonstrate that ecDNA causes poor survival, that more ecDNA always means worse survival, or that enhancer density is a drug target. Age, histology, treatment, stage, sampling and unmeasured disease biology can influence both annotation patterns and outcomes. The present clinical baseline includes age/sex/histology, not a complete modern clinical prognostic model.

## What makes this a substantive algorithms project

The experiment compares representations of the same biological system, independently tunes model families, evaluates selection stability, measures training-to-test optimism, and tests endpoint sensitivity. It also rebuilds and validates gene and interval annotations rather than treating missing measurements as biological zero. Success is a reproducible assessment of when extra representation complexity helps or harms generalization, not obtaining a predetermined P value.

Specific individual genes remain sparse: the most frequent exact-symbol COSMIC oncogene is carried by 21 patients, and most others by fewer than ten. Gene-level survival claims or broad high-dimensional feature selection would require additional safeguards and substantially larger comparable cohorts. The detailed donor–gene and donor–enhancer tables are retained to support that future work; they were not screened for favorable survival associations here.
