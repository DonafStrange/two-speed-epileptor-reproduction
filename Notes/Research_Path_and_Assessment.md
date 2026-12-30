# Research path and assessment: Stage 2 — the two-speed Epileptor network (and Stage 3 in brief)

This repository is the second stage of a three-stage piece of work. Read in this order:

1. **Virtual Epileptic Patient project** (Stage 1): reproduction of Jirsa's Virtual Epileptic Patient (VEP), patients as graphs, MLP / GCN / GAT localisation, first real-patient tests.
2. **This repository**: a two-speed Epileptor network, tested on 82 real patients against data-only rules.
3. **[MISEN-receiver-limited-relay](https://github.com/DonafStrange/MISEN-receiver-limited-relay)**: a reduced excitatory–inhibitory model, built to ask *why* such models fail to predict recruitment.

---

## Where Stage 1 left off

In Stage 1 the VEP model reproduced the paper's seizures, and the graph models localised the epileptogenic zone well, but **only on simulated data**. On a real patient (Penn sub-PID08), one problem stood out. In the VEP network, regions interact only through the slow permittivity variable *z*. Fitted to the recorded seizures, the model reproduced the spread only by making propagation regions **more** excitable than the epileptogenic zone. With excitabilities in the order a clinician would expect, the seizure did not spread at all.

## The question of this stage

1. **Why two-speed?** Experimental work shows fast recruitment: seizing tissue overwhelms its neighbours' inhibition within seconds. So a fast, saturating coupling term was added to the Epileptor network (the slow coupling is kept). The slow-coupling model is the same model with the fast term switched off, so the two differ in one term only.
2. **Is it clinically useful?** Both models were fitted to intracranial EEG recruitment times, blind to clinical labels. Each was then compared with simple rules that need no model, on three questions:
   - localising the seizure-onset zone (SOZ), against the earliest-onset channels;
   - predicting surgical failure by virtual resection;
   - predicting the next seizure's spread, against copying the previous seizure.

Every test plan was time-stamped before it was run.

## What was done

- Contact-level virtual patients built from the recording alone: each bipolar channel is a node, linked by pre-ictal correlation.
- 82 patients from five centres: HUP (OpenNeuro ds004100, n = 52) and ds003029 (OpenNeuro, four centres, n = 30).
- A minimal-generator search: the fewest generators that reproduce the recorded spread.
- Robustness: 31 pipeline and coupling variants, shuffled networks and an exhaustive search.

Notebooks 12 and 15–19 and the scripts in `model_checks/` reproduce every result (see the [README](../README.md)).

## What was achieved

- **Far fewer generators:** median 1 vs 27.5 contacts in HUP, and 2 vs 25 in ds003029. The slow model explained most channels as independent generators; the two-speed model recruits them through the network.
- **Excitabilities in clinical order:** the epileptogenic zone is the most excitable region, as clinicians would expect.
- **Closer to the SOZ:** generators fell in the SOZ more often (0.66 vs 0.37 in HUP; 0.62 vs 0.41 in ds003029; chance 0.13 and 0.21).
- **The measured network matters:** shuffling the network's labels worsened the fit in 61–64 of 80 patients.

## What was not achieved

- **No better than earliest onset** for localising the SOZ (0.69 and 0.72).
- **No outcome prediction:** the pre-specified predictor reached a pooled AUC of 0.57 (p = 0.10), and no outcome readout survived Holm correction.
- **No better next-seizure prediction:** a patient's own previous seizure predicted the next one better than either model.
- **Generators not identifiable:**
  - the number of generators depended on the coupling form chosen;
  - in 38 of 80 patients, several equally good generator sets existed;
  - in 34 of those 38, the equally good sets had no contact in common.

**In one line:** the two-speed model describes seizures more realistically, but in 82 patients it gave no clinical advantage over rules read directly from the recording.

## Why a third stage was needed

The Epileptor is phenomenological. The fast term folds the local balance of excitation and inhibition into one excitability value and one global gain. It can say *where* the generators are, but not *why* a seizure passes from one region to the next, and not which of its parameters the data can pin down. The identifiability results above suggested the limit may lie in what recruitment times can tell us, not only in the model.

So Stage 3 (**[MISEN](https://github.com/DonafStrange/MISEN-receiver-limited-relay)**) uses a reduced excitatory–inhibitory network model with explicit inhibition. It asks what limits recruitment, and what onset times can and cannot identify.

## Stage 3 in brief: MISEN

MISEN is a reduced excitatory–inhibitory network rate model, inspired by the Wilson–Cowan framework. Each region has three variables:
- excitation;
- inhibition;
- a slow chloride-like variable that weakens inhibition.

Regions are coupled through functional connectivity.

- **Achieved:**
  - On held-out intracranial EEG, the network improved onset timing. However, MISEN did not beat simple baselines, such as copying the previous seizure or static functional connectivity, and it was not tuned afterwards.
  - Pre-registered experiments on the frozen equations then showed, within the tested model configurations, that:
    - recruitment is limited mainly by the **receiving** region's inhibition, relative to the input it receives;
    - the sender's **rise time** matters only at strong connections;
    - onset times cannot separate a **weak connection** from a **resistant region**.
  - A full working draft of the manuscript is in the repository.
- **Not yet achieved:**
  - biological validation (these are model results only);
  - seizure termination;
  - a clinical or predictive advantage over simpler data-driven approaches.

**Overall, what Stages 2 and 3 point to:** recruitment times alone cannot pin down what drives seizure spread. Further progress needs independent information:
- the patient's own **structural connectivity**, from diffusion MRI;
- **stimulation responses** (CCEP/SPES), which probe connections and regional resistance directly.

Full details are in the **[MISEN repository](https://github.com/DonafStrange/MISEN-receiver-limited-relay)**.
