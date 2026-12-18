Supplementary data for:
"Fewer seizure generators, no clinical gain: a multicentre test of a two-speed Epileptor network"
Aftab Anwar and Navaid Zafar Rizvi

Result tables (CSV) behind the figures and tables of the manuscript. Patient IDs are the
public, de-identified subject IDs of the source datasets (OpenNeuro ds004100 "sub-HUPxxx",
OpenNeuro ds003029, NEMAR nm000454 "PID08"). Contact numbers refer to each patient's own
channel list. Code that produces every file:
https://github.com/DonafStrange/two-speed-epileptor-reproduction (MIT licence)

S01  Region-scale fits, 30 HUP patients (generators, fit error, SOZ/resection overlap per model)
S02  Contact-scale HUP: AUC for predicting surgical failure, each predictor
S03  Pooled outcome analysis (HUP + ds003029): per-patient predictors and outcome
S04  Pooled outcome analysis: AUC, 95% CI and permutation p for each test
S05  Next-seizure prediction, HUP: per-patient rank correlation for each model and the copy rule
S06  Next-seizure prediction, ds003029: same
S07  Single patient (Penn PID08): best fit of each model
S08  Robustness summary table (Table 7 of the manuscript)
S09  Robustness: per dataset and variant medians (generators, error, Jaccard, SOZ fraction, tests)
S10  Robustness: per patient and variant results (gm = minimal generator contacts)
S11  Robustness: pooled outcome AUC per variant
S12  Cross-seizure stability of generator sets (model vs earliest-onset rules)
S13  Hierarchical (pooled-seizure) fits vs single-seizure fits, per patient
S14  Model checks: per dataset and variant medians (coupling form, activation, shuffled networks; Table S3)
S15  Model checks: per patient and variant results (gm = minimal generator contacts)
S16  Model checks: pooled outcome AUC per variant
S17  Exhaustive search for the minimal set, per patient (greedy size, smallest feasible size, number of
     equally good sets, contacts common to all, range of SOZ overlap)
S18  Pooled outcome readouts: one- and two-sided and Holm-corrected p, PR-AUC, sensitivity, specificity,
     PPV, NPV, calibration, Brier score, sample size for 80% power (Table S2)
S19  Next-seizure prediction, HUP: recruited channels (F1), order (Spearman rho) and timing, per patient

Abbreviations: gens = number of generators; err = recruitment-time fit error (s);
jac = Jaccard overlap with the paper fit; soz_min / soz_early = fraction of model generators /
earliest-onset contacts inside the clinical SOZ; F = surgical failure (Engel II-IV / ILAE 3-6).
