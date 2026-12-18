# Model checks and outcome statistics

Code and results for the model checks and fuller outcome statistics of the paper. The checks cover:
- whether the result depends on the form of the fast coupling or the activation function;
- whether the network topology matters;
- whether the greedy minimal generator set (called "minimal EZ" in the code) is really the smallest;
- fuller statistics for the outcome and next-seizure tests.

They use the 82 scored patients and the same engine, start map, loss, fit and minimal-set rule as notebook 19. They were planned in writing before the runs, but without pre-stated pass criteria, so they are exploratory.

## Files

| File | What it does | Paper |
|---|---|---|
| `code/model_checks.py` | Refits one variant for all 82 patients (Python 2.7, `tvb_legacy`). Variants: `M-lin0.3`, `M-lin1`, `M-lin3`, `M-umax0.5`, `M-umax2`, `A-theta-1`, `A-theta0`, `A-step`, `A-soft`, `N-perm1`–`3`, `E-exhaust` | Sections 2.10, 3.9–3.10 |
| `code/score_checks.py` | Scores the variants → `results/checks_*.csv` | Table S3 |
| `code/fig_checks.py` | `figures/fig10_model_checks.png` | Fig. 10 |
| `code/outcome_stats.py` | Two-sided and Holm-corrected p, PR-AUC, sensitivity/specificity/PPV/NPV, calibration, Brier, sample size → `results/outcome_stats.csv` | Section 3.4, Table S2 |
| `code/next_metrics.py` | Next-seizure prediction split into which channels, order and timing (HUP) → `results/next_seizure_metrics_HUP*.csv` | Section 3.5 |
| `code/flow_fig.py` | Patient flow → `figures/figS_flow.png` | Fig. S1 |
| `code/table_outcome_tex.py`, `code/table_checks_tex.py` | LaTeX bodies of Tables S2 and S3 | Tables S2, S3 |

## Running

Run after notebooks 16–19; `model_checks.py` imports notebook 19's `robust19.py` from `Notebooks/vep_outputs/robustness/code/`. From the repository root:

```bash
V=$PWD/Notebooks/vep_outputs
# 13 variants x 82 patients; about 10 h on 11 cores. Each per-patient result is cached, so runs can be resumed.
for v in M-lin0.3 M-lin1 M-lin3 M-umax0.5 M-umax2 A-theta-1 A-theta0 A-step A-soft N-perm1 N-perm2 N-perm3 E-exhaust; do
  VEP_OUTPUTS=$V tvb_legacy/bin/python model_checks/code/model_checks.py $v $V/model_checks/runs 11
done
gnn_env/bin/python -I model_checks/code/score_checks.py $V $V/model_checks/stats
gnn_env/bin/python -I model_checks/code/fig_checks.py $V/model_checks/stats $V/model_checks/figures
gnn_env/bin/python -I model_checks/code/outcome_stats.py $V/new_data_tests/pooled_outcome_patients.csv $V/model_checks/stats
gnn_env/bin/python -I model_checks/code/next_metrics.py $V/hup_contact/xseizure $V/model_checks/stats
gnn_env/bin/python -I model_checks/code/flow_fig.py $V/model_checks/figures/figS_flow.png
```

The permutation tests use fixed seeds; the third decimal of a permutation p can differ from the paper's main tables, which were run separately.

## Results

### Is the result specific to saturating fast coupling?

Paired against the paper model. Error is the onset-time error of the minimal set; p values are two-sided Wilcoxon.

| Variant | Minimal generators, median (IQR) | Error vs paper, median (s) | Fits better / worse | Jaccard with paper set |
|---|---|---|---|---|
| paper (tanh, Kf 11.8, ceiling 1) | 1 (1–2) | 0 | – | 1 |
| linear, Kf 0.3 | 15 (6–28) | −0.36 (p = 0.005) | 45 / 35 | 0.11 |
| linear, Kf 1 | 11 (5–19) | +0.58 (p = 0.08) | 31 / 49 | 0.13 |
| linear, Kf 3 | 3 (2–6) | −0.24 (p < 0.001) | 52 / 27 | 0.50 |
| tanh, ceiling 0.5 | 3 (2–6) | −1.04 (p < 0.001) | 64 / 16 | 0.50 |
| tanh, ceiling 2 | 1 (1–1) | +8.85 (p < 0.001) | 0 / 81 | 0.50 |
| activation threshold −1 | 2 (1–3) | +0.11 (p = 0.01) | 31 / 49 | 0.67 |
| activation threshold 0 | 2 (2–4) | −0.41 (p < 0.001) | 57 / 22 | 0.50 |
| step-like activation | 1 (1–2) | +0.01 (p = 0.91) | 37 / 42 | 1.00 |
| soft activation (slope 0.3) | 4 (2–10) | −0.56 (p < 0.001) | 58 / 22 | 0.29 |

- **The number of generators is set by the coupling form, not identified by the data.** Several variants fit the onset times as well as the paper model or slightly better, yet need 3 to 15 generators instead of 1: linear coupling, a lower ceiling, a softer activation. This extends the paper's own trade-off (Fig. 3b): the paper model sits at the parsimonious end. Only a model with a higher ceiling (2) keeps one generator, and its fit is much worse (+8.9 s).
- **Which contacts are generators also depends on the model.** The median Jaccard with the paper's set is 0.11–0.67 for every variant except the step-like control.
- **The localisation result holds in every variant.** No variant placed its generators in the SOZ more often than the same number of earliest-onset contacts did. The one-sided p for "model better than earliest onset" was 0.50–1.00 in all 13 variants.
- **The outcome readout is not specific to the coupling form.** This is the readout "few full-fit generators in the SOZ" → failure, pooled within-dataset permutation, 10,000 permutations. It gave AUC 0.63–0.70 across the coupling and activation variants: paper 0.68, p = 0.009; linear Kf 3, 0.70, p = 0.004; soft activation 0.63, p = 0.06. Every variant fails a multiple-comparison correction, as the paper does.

### Does the network topology matter?

Contact labels were shuffled (3 seeds). This keeps every weight and the strength distribution, but breaks which contacts are connected. It is not degree-preserving rewiring; it is the stronger null "right weights, wrong contacts".

| Network | Error vs paper, median (s) | Fits worse in | Generators (median) | Outcome AUC (p) |
|---|---|---|---|---|
| shuffled 1 | +0.99 (p < 0.001) | 64 / 80 | 3 | 0.58 (0.17) |
| shuffled 2 | +0.79 (p < 0.001) | 61 / 80 | 4 | 0.63 (0.05) |
| shuffled 3 | +0.85 (p < 0.001) | 63 / 80 | 3 | 0.61 (0.09) |

- **The measured network carries real information about spread.** With shuffled contacts, the fit is worse in about 78% of patients (median +0.8 to +1.0 s), more generators are needed, and the outcome AUC drops from 0.68 to 0.58–0.63.

### Is the greedy minimal set really minimal, and is it unique?

The exhaustive search covers every subset of the paper's full-fit generators, from size 1 up to the greedy size, with at most 1,000 evaluations per patient. A subset is feasible under the greedy rule's own criterion (loss ≤ full-fit loss + 0.015). As a check, the greedy set re-tested as feasible in 78 of 78 patients where it was evaluated. The search was truncated in 4 patients.

- **Greedy set is the smallest: 62 / 82.** A smaller feasible set exists in 19 / 82: smaller by 1 generator in 14 patients, by 2–3 in 5. The answer is undetermined in 1.
- **Several sets of the minimal size fit equally well: 38 / 80.** In these patients, the median share of contacts common to every equally good set is 0. In 34 / 80 the equally good sets share no contact at all.
- **The equally good sets disagree on whether the generators lie in the SOZ in 15 / 80 patients.** In most of these, one set is fully inside the SOZ and another fully outside.
- **Limitation.** The search only covers subsets of the full-fit generators. It cannot find sets that use contacts the full fit switched off, so the true non-uniqueness is, if anything, larger.

So the greedy count is usually right; the minimal count is within one generator in 81 of 82 patients. But the identity of the generators is not unique in about half the patients. It supports the abstract's wording ("how many and roughly where, not which contacts") and the proposed rename to "minimal generator set".

### Outcome statistics (`results/outcome_stats.csv`)

These use the paper's own statistic and reproduce its numbers: primary readout AUC 0.57, p = 0.10; best readout (few generators in SOZ) AUC 0.68 (0.55–0.81), one-sided p = 0.007.

- Holm over the nine readouts: p = 0.063 one-sided, 0.12 two-sided. Nothing survives in HUP alone.
- Best readout:
  - PR-AUC 0.54 against a base rate of 0.33;
  - sensitivity 0.68, specificity 0.62, PPV 0.46, NPV 0.80;
  - calibration slope 0.69; Brier score 0.209 against 0.219 for the base rate.
- A confirmatory study would need about 92 patients if the true AUC is 0.68, and about 670 for the primary readout.

### Next-seizure targets split (HUP, n = 28; `results/next_seizure_metrics_HUP*.csv`)

| Method | Which channels (F1) | Order (Spearman ρ) | Timing error (s) |
|---|---|---|---|
| copy the last seizure | 0.905 | 0.756 | 4.59 |
| slow coupling + minimal set | 0.878 (worse, p < 0.001) | 0.774 (p = 0.82) | 4.43 (p = 0.053) |
| two-speed + minimal set | 0.867 (worse, p = 0.001) | 0.644 (worse, p < 0.001) | 5.04 |

Neither model beats copying the last seizure on any of the three targets.

### Summary

1. The small number of generators is a property of the chosen coupling (high gain, ceiling 1), not something the data force: variants that fit equally well need 3–15 generators.
2. The negative clinical conclusions hold in all 13 variants: no model beats the earliest-onset contacts, and the outcome signal is modest and similar under every coupling form.
3. The measured network matters: networks with shuffled contact labels fit worse.
4. The greedy search is adequate for counting generators but not for naming them.
