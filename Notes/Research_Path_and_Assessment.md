# Research path and assessment: Stage 2 — the two-speed Epileptor network (and Stage 3 in brief)

This repository is the second stage of a three-stage piece of work. Read in this order:

1. **Virtual Epileptic Patient project** (Stage 1): reproduction of Jirsa's Virtual Epileptic Patient (VEP), patients as graphs, MLP / GCN / GAT localisation, first real-patient tests.
2. **This repository**: a two-speed Epileptor network, tested on 82 real patients against data-only rules. This note describes it in detail.
3. **[MISEN-receiver-limited-relay](https://github.com/DonafStrange/MISEN-receiver-limited-relay)**: a reduced excitatory–inhibitory model, built to ask *why* such models fail to predict recruitment (summary at the end of this note).

**Contents:**
1. [Where Stage 1 left off](#1-where-stage-1-left-off)
2. [Questions of this stage](#2-questions-of-this-stage)
3. [Data](#3-data)
4. [What is being localised](#4-what-is-being-localised)
5. [Recruitment times from the recording](#5-recruitment-times-from-the-recording)
6. [The model](#6-the-model)
7. [Virtual patients](#7-virtual-patients)
8. [Fitting, minimal generator set and virtual surgery](#8-fitting-minimal-generator-set-and-virtual-surgery)
9. [Data-only baselines and clinical tests](#9-data-only-baselines-and-clinical-tests)
10. [Robustness, identifiability and model checks](#10-robustness-identifiability-and-model-checks)
11. [Results](#11-results)
12. [What the results mean](#12-what-the-results-mean)
13. [Limitations](#13-limitations)
14. [What a next test would need](#14-what-a-next-test-would-need)
15. [Why a third stage was needed](#15-why-a-third-stage-was-needed)
16. [Stage 3 in brief: MISEN](#16-stage-3-in-brief-misen)

The figures are in [`figures/`](figures/). The code for every result is listed in the [README](../README.md).

---

## 1. Where Stage 1 left off

In Stage 1 the VEP reproduced the published seizures, and graph models localised the epileptogenic zone well, but only on simulated data. Fitting the VEP network to a real patient (Penn sub-PID08) exposed a problem.

In the VEP, brain regions interact only through the slow permittivity variable *z*. To reproduce the spread seen in the intracranial EEG (iEEG), the fit made the propagation regions **more** excitable than the epileptogenic zone (EZ), up to x0 = +3. With the excitabilities in the order a clinician would expect, the seizure did not spread at all.

The excitability map is the VEP's main output, and in this fit it had lost its clinical meaning.

Experimental work points to a different mechanism for local spread. Seizing tissue bombards its neighbours with excitatory input until their feedforward inhibition fails, within seconds.

## 2. Questions of this stage

1. **Does a fast coupling fix the problem?** A fast, saturating coupling term was added to the Epileptor network, alongside the original slow coupling. This is the **two-speed model**.
2. **Does either model add clinical value over rules that need no model?** The comparison used three clinical questions:
   - **localising the seizure-onset zone (SOZ)**, against simply taking the earliest-onset channels;
   - **predicting surgical failure** by virtual surgery, against data rules such as the fraction of recruited channels inside the SOZ;
   - **predicting the next seizure**, against copying the patient's previous seizure.
3. **How far do the results depend on our own analysis choices**, and are the inferred generators identifiable?

All models were fitted **blind to clinical labels**: no SOZ, resection or outcome was used in fitting. All results are reported, including those that went against the model.

![Study design](figures/Fig01_study_design.png)

*Figure 1. Study design. Recordings from two public cohorts were turned into contact-level virtual patients, fitted without clinical labels with slow coupling and with the two-speed model, each with and without a minimal-set search, and scored on three clinical questions against data-only baselines.*

## 3. Data

Both datasets are public, de-identified iEEG releases under a CC0 licence.

| | HUP (OpenNeuro ds004100) | ds003029 (OpenNeuro, v1.0.7) |
|---|---|---|
| Patients with ictal data | 56 | 31 |
| Seizure-free / not seizure-free / not operated | 36 / 20 / 0 | 18 / 8 / 5 |
| Surgery | 29 resection, 27 laser ablation | resection |
| Centres | 1 | 4 (NIH 14, UMMC 9, JHH 7, UMF 1) |
| Bipolar channels per patient, median (IQR) | 90 (72–105) | 51 (41–76) |
| Seizures analysed per patient | 1–2 (46 with two) | 1–3 (22 with three) |
| SOZ channels per patient, median | 9 | 8 |
| Resected channels | available (median 9) | not available |
| Contact coordinates | available | not available |
| **Scored at contact scale** | **52** | **30** |
| Included in outcome test (failures) | 52 (18) | 25 (7) |

- **HUP** (Hospital of the University of Pennsylvania) has stereo-EEG or electrocorticography, Engel outcome, channel-level SOZ and resection annotations, and contact coordinates. The one or two smallest ictal recordings per patient were downloaded. Two patients were excluded, one with no ictal recording and one with no annotations.
- **ds003029** (Epilepsy-iEEG-Multicenter-Dataset) has no SOZ or resection labels in the release. The SOZ contacts and outcomes were taken from the supplementary table of Li et al. (2021, *Nature Neuroscience*). Only the segment from 60 s before to 70 s after each seizure onset was downloaded, for at most three seizures per patient.
- **Development data:** Penn 3T–7T sub-PID08 (24 regions, three seizures) and a region-scale HUP analysis (DK-84 and Destrieux-166 parcellations) with a normative connectome.
- **Order of analysis:**
  - model settings and pipeline were developed on the region-scale data and the first HUP patients, then **kept fixed** for later HUP patients and for ds003029;
  - the first 42 HUP patients were analysed first, with ten held back until an interim analysis was done, and 14 more were added afterwards;
  - HUP is therefore not an independent validation cohort, and ds003029 is the closest to one.

The patient flow for every analysis is in [figures/FigS1_patient_flow.png](figures/FigS1_patient_flow.png).

## 4. What is being localised

Four sets of contacts appear in this work. They are different things:

| Set | What it is |
|---|---|
| **EZ** (epileptogenic zone) | the tissue whose removal stops the seizures. A theoretical construct, never observed directly |
| **SOZ** (seizure-onset zone) | the clinicians' estimate of where seizures start, read from the iEEG |
| **Resected set** | what the surgeon removed or ablated, planned largely from the SOZ |
| **Generators** | the contacts the model places above its seizure threshold |

The **minimal generator set** is the smallest set of generators that still reproduces the recorded spread. It is a parsimonious account of the recording, not an estimate of the EZ.

Surgical outcome is the only one of these that bears on the EZ directly, and only in one direction: seizure freedom suggests the EZ lay inside the resection. Agreement with the SOZ therefore measures agreement with clinical judgement, not correctness.

## 5. Recruitment times from the recording

- **Montage:** neighbouring contacts on the same shaft or grid row were re-referenced to bipolar pairs. A pair was kept only if both contacts were good in every seizure.
- **Filtering:** band-pass 1–100 Hz (third-order Butterworth, zero phase), notch at 60 Hz.
- **Recruitment detection:**
  - line length in 1-s windows, moved in 0.5-s steps;
  - a channel's recruitment time is the first window, searched from 10 s before the clinical onset mark, where line length exceeds **3 times** its pre-ictal median (−50 to −10 s) and stays above it for at least **2.5 s**.
- **Combining seizures:** times are relative to the earliest channel. With several seizures, a channel counts as recruited if it was recruited in at least half of them, and its median delay is used. Delays over 60 s count as non-recruitment.

## 6. The model

### 6.1 The Epileptor node

Each node is an EpileptorDP, as implemented in tvb-epilepsy:

```math
\begin{aligned}
\dot x_{1,i} &= y_{1,i} - z_i + I_{\mathrm{ext1}} + f_1(x_{1,i}, x_{2,i}, z_i) + u_i\\
\dot y_{1,i} &= 1 - 5x_{1,i}^2 - y_{1,i}\\
\dot z_i &= \frac{1}{\tau_0}\Big(4(x_{1,i}-x_{0,i}) - z_i + h(z_i) - K\sum_j W_{ij}\,(x_{1,j}-x_{1,i})\Big)\\
\dot x_{2,i} &= -y_{2,i} + x_{2,i} - x_{2,i}^3 + I_{\mathrm{ext2}} + 2g_i - 0.3\,(z_i-3.5)\\
\dot y_{2,i} &= \tfrac{1}{10}\big(-y_{2,i} + 6\,(x_{2,i}+0.25)\,\mathbb{1}[x_{2,i}\ge -0.25]\big)\\
\dot g_i &= -0.01\,(g_i - 0.1\,x_{1,i})
\end{aligned}
```

Details:
- f1 = −x1³ + 3x1² for x1 < 0, and f1 = (−x2 + 0.6(z − 4)²)x1 otherwise;
- h(z) = −0.1z⁷ for z < 0, and zero otherwise;
- I_ext1 = 3.1, I_ext2 = 0.45, and noise of variance 8.7 × 10⁻⁴ is added to x2 and y2;
- **x0 is the excitability.** An isolated node seizes when x0 > −2.05, and such nodes are called **generators**. A node is in seizure when x1 > −0.5;
- one second is 12.8 units of model time;
- integration used Euler–Maruyama (step 0.05) in a compiled (numba) port of the tvb-epilepsy EpileptorDP, checked against The Virtual Brain.

### 6.2 Two kinds of coupling

- **Slow coupling** (Proix et al. 2014; Jirsa et al. 2017) is the K term in ż. It acts through the slow permittivity variable, which is how regions interact in the VEP.
- **Fast coupling (new)** enters the fast variable x1:

```math
u_i = U_{\max}\tanh\!\Big(\frac{K_f}{U_{\max}}\sum_j W_{ij}\,a_j\Big),
\qquad
a_j = \frac{1}{1+\exp\!\big(-(x_{1,j}+0.5)/0.1\big)}
```

with U_max = 1.
- a_j is close to 0 between seizures and close to 1 during one, so a seizing neighbour pushes x1,i within seconds.
- The tanh makes the drive saturate.
- W_ij is the input that node i receives from node j, so a directed (asymmetric) network can be used without changing the equations.

### 6.3 How the fast term should be read

The fast term is **phenomenological**. It is not a model of synapses, and it has no separate excitatory and inhibitory populations.

- a_j stands for the high firing of a seizing population, and u_i for the net excitatory drive this produces in node i. The saturation reflects the fact that synaptic current is bounded.
- In tissue, the effect of that drive depends on the local balance of excitation and inhibition: feedforward inhibition first vetoes the input and gives way only after sustained excitation. In the model, this balance is absorbed into two quantities:
  - the excitability **x0**, which sets how close a node is to seizing;
  - one global gain **K_f**, which sets how strongly neighbours can push it.
- Two consequences follow:
  - a low fitted x0 can mean strong inhibition as well as low intrinsic excitability, and the model cannot tell them apart;
  - a single K_f assumes the same balance everywhere.
- A variant with an additional collapsible inhibitory restraint was tested in one patient and added nothing.

### 6.4 Model configurations

| Model | K | τ0 | K_f | Description |
|---|---|---|---|---|
| Slow coupling, own settings | 6.65 | 7073 | 0 | working point tuned for slow coupling |
| Slow coupling | 0.77 | 2954 | 0 | same settings as two-speed, no fast term |
| **Two-speed** | 0.77 | 2954 | 11.8 | slow and fast coupling |

"Slow coupling" and "two-speed" differ **only in the fast term**. Every model was also evaluated after the minimal-set search (Section 8). All models shared the integration engine, fitting procedure, noise seeds and search budget.

## 7. Virtual patients

- **Region scale** (development):
  - each channel was assigned to a DK-84 (or Destrieux-166) region, and a region's recruitment time was that of its earliest channel;
  - the connectome was a normative hybrid: cortical links from the TVB default connectivity, and subcortical links from a template built from three subjects of the Virtual Epileptic Patient Cohort;
  - regions without electrodes were set to x0 = −3.
- **Contact scale** (main analysis): each bipolar channel is a node, and W comes from the patient's own pre-ictal recording.
  - Absolute Pearson correlation in non-overlapping 1-s windows from −55 to −10 s, averaged.
  - Links below the patient's median link were set to zero, and the rest were squared.
  - W was scaled so that its mean node strength matched the DK-84 model, which keeps K and K_f on the same scale.
  - **No imaging was used at this scale.** The cohorts have no diffusion MRI.

## 8. Fitting, minimal generator set and virtual surgery

- **Fit (blind to labels).** The excitabilities x0 were fitted by minimising the mean onset-delay error:

```math
L = \frac{1}{60\,N}\sum_{i=1}^{N}\big|t_i^{\mathrm{model}} - t_i^{\mathrm{rec}}\big|
```

  - A channel that is not recruited has t = 60 s.
  - Model onsets are the median over two noise seeds of each node's delay after the first simulated onset in a 200-s run.
  - The fit was a fixed-point update: a channel that seized too late was made more excitable, and one that seized too early less so. The step was 0.6, halved every five iterations, over 14 iterations, with x0 in [−3.2, −1.2]. The best map was kept.
  - The start map put channels recruited within 2 s above threshold. Because this start favours early channels as generators, label-free starts were also tested (Section 10).
- **Minimal generator set.**
  - Generators were switched off one at a time, latest-recruited first, by setting x0 = −2.2, a value at which the channel can still be recruited by its neighbours.
  - A switch-off was kept if the loss rose by at most 0.015 (about 1 s of mean delay error).
  - The search is greedy, so other orders can end at other sets. This was tested, and the greedy set was compared with an exhaustive search.
- **Virtual surgery.**
  - Removed channels were set to x0 = −5 and disconnected.
  - **"Still seizes"** = the fraction of three seeds in which any remaining node seized within 900 s.
  - **Seizure margin** = the smallest uniform rise in the remaining excitabilities at which the network seized within 300 s, found by bisection.
  - In HUP, the removed set was the channels actually resected. In the pooled test it was the SOZ, because ds003029 has no resection lists.

## 9. Data-only baselines and clinical tests

**Baselines that need no model:**
- **Localisation:** the k earliest-recruited channels, with k equal to the number of generators of the model being compared.
- **Outcome:**
  - the fraction of recruited channels inside the SOZ;
  - the fraction of the three earliest channels inside the SOZ;
  - in HUP, the fraction of the SOZ or of recruited channels left in place after surgery (low values predict failure);
  - the change in synchronizability (Kini et al. 2019).
- **Next seizure:** copying the recorded delays of the patient's other seizure or seizures.

**Tests and statistics:**
- **Localisation:**
  - per patient, the fraction of a model's generators in the SOZ against the same number of earliest-onset channels (paired one-sided Wilcoxon);
  - in seizure-free HUP patients, also a within-patient AUC for resected against non-resected channels.
- **Surgical outcome:**
  - each readout was scored by its AUC for failure, with 95% bootstrap intervals (2,000 resamples) and one-sided Mann–Whitney tests;
  - the pooled test used a permutation test with labels shuffled within each dataset (10,000 permutations);
  - also reported: two-sided p, Holm correction over the nine readouts, precision–recall AUC, sensitivity, specificity, predictive values, Brier score against the base rate, and the sample size needed for 80% power.
- **Next seizure:**
  - in HUP, 28 patients had two seizures: one was fitted and the other predicted, both ways round;
  - in ds003029, 22 patients had three seizures, and each was held out in turn, with the coupling chosen per patient on a validation seizure;
  - the HUP prediction was split into which channels are recruited (F1), recruitment order (Spearman ρ) and timing.

**Analysis plans.** Before each test, the primary measure, secondary measures and the result that would count as support were written down with a time stamp. The plans are kept in the analysis notebooks. They were not deposited in a public registry.

The pooled primary predictor was fixed after the ds003029 result was known: "two-speed model after the minimal-set search still seizes after SOZ removal". HUP was therefore named in advance as the replication set. Support required pooled p < 0.05, and in HUP alone an AUC above 0.5 with p < 0.10.

## 10. Robustness, identifiability and model checks

**Robustness (22 single changes to the pipeline, plans time-stamped before any run).** All used the two-speed model, the 82 scored patients, and the same engine, loss, fit and minimal-set rule.
- **Start map:** uniform (x0 = −2.1 everywhere, no onset information), or random per channel (three seeds).
- **Removal order:** three random orders, and earliest-recruited first.
- **Network:** six alternatives:
  - phase-locking value;
  - amplitude-envelope correlation;
  - partial correlation;
  - conditional Granger causality (directed);
  - two distance-based networks (λ = 10 or 20 mm, HUP only), as a structural stand-in because no patient has diffusion MRI.
- **Detection:** line-length ratio 2 or 4, or a hold of 1.5 or 4 s.
- **Seizures:** each seizure fitted on its own, and a hierarchical fit across seizures (partial pooling towards the patient mean).

**Identifiability** was measured as the share of patients for whom a variant fitted within 1 s of the main fit with a largely different generator set (Jaccard < 0.5). This counts different but equally good solutions.

**Model checks (planned in writing, no pre-stated pass criteria, so exploratory):**
- coupling form: linear fast coupling (K_f = 0.3, 1, 3), and saturating with a ceiling of 0.5 or 2;
- activation: threshold of a_j at x1 = −1 or 0, and a step-like or soft slope;
- network topology: contact labels of W shuffled (three seeds), keeping every weight but breaking which contacts are linked;
- exhaustive search: every subset of the full-fit generators, up to the size of the greedy set, tested under the same acceptance rule (up to 1,000 subsets per patient).

## 11. Results

### 11.1 Fast coupling keeps excitabilities in clinical order

In Penn sub-PID08 (24 regions, three seizures, 360 parameter sets per variant):
- **Slow coupling** scored 0.404 ± 0.045 (Spearman ρ = 0.33 for recruitment order). It got there by giving propagation regions excitabilities of up to +3, above the EZ. With the propagation zone held below threshold, it did not spread at all.
- **The two-speed model** scored 0.263 ± 0.004 (ρ = 0.67) and recruited all 24 regions. It kept the excitabilities in clinical order: EZ above early-recruited regions, those above late-recruited regions, and those above healthy tissue.
- **The price:** delay error in seconds was no lower (9.5 vs 9.3 s), and acceptable solutions were rarer in the search (14 vs 103).
- Adding a collapsible inhibitory restraint did not help (0.463).

### 11.2 One or two generators per seizure

In sub-HUP094 (seizure-free after surgery; 67 channels recruited within 22 s):
- **Slow coupling** matched the spread to within 1.2 s, but made **61 of the 67 channels generators**: each channel seized on its own clock.
- **The two-speed model** matched the same spread from **one generator** (error 1.9 s), with every other channel pulled in through the network.
- With the SOZ removed, the two-speed model did not seize in 400 s.

![Model and example patient](figures/Fig02_model_and_example.png)

*Figure 2. (a) Slow permittivity coupling on z (grey) and fast, saturating coupling on x1 (red). (b) Recorded recruitment in sub-HUP094; blue, clinical SOZ; green, resected. (c) Model against recorded onset. (d, e) Simulated x1 for slow coupling (61 generators) and the two-speed model (one generator); white dots, recorded onsets. (f) Two-speed model after removal of the SOZ: no seizure in 400 s.*

The pattern held across patients and scales:

| Contact scale (median per patient) | HUP generators | HUP fit error (s) | ds003029 generators | ds003029 fit error (s) |
|---|---|---|---|---|
| Slow coupling, own settings | 17.5 | 8.87 | 15 | 7.10 |
| Slow coupling | 32 | 0.17 | 27 | 0.15 |
| Slow coupling + minimal set | 27.5 | 1.00 | 25 | 0.94 |
| Two-speed | 6 | 1.94 | 3.5 | 2.97 |
| **Two-speed + minimal set** | **1** | 2.26 | **2** | 3.29 |

- At region scale (HUP, DK-84, 30 patients), the median was 3 generator regions with the two-speed model and 7.5 with slow coupling.
- The two-speed model produced a seizure in every patient. Slow coupling at its own settings did so in only 44% of HUP and 33% of ds003029 patients.
- **Fewer generators meant a looser fit.** In 28 HUP patients, raising K_f from 0 to 11.8 traded generators for timing error steadily:
  - without fast coupling, 25 generators gave 0.13 s error;
  - with K_f = 2, 5 and 11.8, the minimal-set models used 4.75, 2.5 and 1.5 generators, at 1.70, 1.90 and 2.03 s.

  Slow coupling fits the timing closely because it can give nearly every recruited channel its own generator.

![Generators](figures/Fig03_generators.png)

*Figure 3. (a) Generators needed per patient. (b) Generators against fit error as K_f increases. (c) Region-scale fit in Penn sub-PID08.*

### 11.3 Localisation: closer to the SOZ than slow coupling, not closer than earliest onset

| Fraction of generators inside the SOZ | HUP: model | HUP: earliest k | ds003029: model | ds003029: earliest k |
|---|---|---|---|---|
| Slow coupling, own settings | 0.44 | 0.44 | 0.54 | 0.54 |
| Slow coupling | 0.34 | 0.34 | 0.40 | 0.40 |
| Slow coupling + minimal set | 0.37 | 0.37 | 0.41 | 0.43 |
| Two-speed | 0.55 | 0.56 | 0.61 | 0.64 |
| **Two-speed + minimal set** | **0.66** | **0.69** | **0.62** | **0.72** |
| Chance (share of channels in the SOZ) | 0.13 | | 0.21 | |

- Two-speed generators were in the SOZ almost **twice as often** as slow-coupling generators.
- They did **not beat the same number of earliest-onset channels**. In HUP the model was better in 4 patients and worse in 8. In ds003029 it was better in none and worse in 5. No model was significantly better than its earliest-k baseline.
- **Against the resected channels** of seizure-free HUP patients (n = 23), a target less tied to how the SOZ is drawn, the within-patient AUC was:

  | Method | AUC |
  |---|---|
  | Clinical SOZ | 0.78 |
  | Earliest onset | 0.74 |
  | Slow coupling, own settings | 0.74 |
  | Slow coupling | 0.73 |
  | Two-speed | 0.71 |
  | Two-speed + minimal set | 0.70 |
  | Pre-ictal DC shift | 0.60 |
  | High-frequency power ratio | 0.58 |

![Localisation](figures/Fig04_localisation.png)

*Figure 4. (a) Per patient, two-speed generators in the SOZ against the same number of earliest-onset channels. (b) Mean fraction in the SOZ per model; black tick, earliest-k; dotted, chance. (c) Within-patient AUC for resected channels.*

### 11.4 Surgical outcome

**With the actual resections (HUP, 40 patients, 17 failures).** No readout predicted failure convincingly once the number of tests is considered.

| Readout | AUC |
|---|---|
| Two-speed + minimal set, still seizes | 0.48 |
| Two-speed + minimal set, seizure margin | 0.51 |
| Slow coupling + minimal set, still seizes | 0.59 (p = 0.04, uncorrected) |
| Share of slow-coupling generators left unresected | 0.645 (p = 0.06) |
| Data rule: SOZ left in place | 0.60 |
| Data rule: recruited channels left in place | 0.61 |
| Synchronizability change | 0.45 |
| Hidden, unsampled generator (separately planned) | 0.60 (p = 0.15) |

**Pooled test with virtual SOZ removal (77 patients, 25 not seizure-free):**

| Readout (failure predicted when…) | HUP (52; 18 F) | ds003029 (25; 7 F) | Pooled (77; 25 F) |
|---|---|---|---|
| **Two-speed + min. set still seizes [primary]** | 0.52 | 0.69* | **0.57** (0.45–0.68) |
| Two-speed + min. set, low seizure margin | 0.55 | 0.66 | 0.60 |
| Two-speed: few generators in SOZ | 0.64* | 0.72* | 0.68* (0.54–0.81) |
| Two-speed + min. set: few generators in SOZ | 0.56 | 0.69 | 0.60 |
| Slow coupling (own) still seizes | 0.51 | 0.51 | 0.50 |
| Slow coupling + min. set still seizes | 0.59 | 0.53 | 0.57 |
| Slow coupling (own): few generators in SOZ | 0.61 | 0.66 | 0.65* |
| Data: few recruited channels in SOZ | 0.62 | 0.61 | 0.64* |
| Data: few of earliest three in SOZ | 0.60 | 0.58 | 0.59 |

*F, not seizure-free. \*One-sided p < 0.05, uncorrected.*

- **The primary hypothesis was not supported:** pooled AUC 0.57 (p = 0.10), and 0.52 in HUP, the replication set.
- **The best secondary readout** was a low fraction of two-speed generators (full fit) in the SOZ. Its pooled AUC was 0.68 (p = 0.008), and it was the only readout above 0.6 in both datasets.
  - At a SOZ fraction below 0.5: sensitivity 0.68, specificity 0.62, positive predictive value 0.46, negative predictive value 0.80.
  - Precision–recall AUC 0.54, against a base rate of 0.32.
  - Brier score 0.209, against 0.219 for the base rate.
  - Its lead over the best data rule was +0.04 (95% CI −0.11 to +0.19), and over slow coupling +0.03 (−0.10 to +0.16). Neither lead is distinguishable from zero.
- **No readout survived Holm correction** over the nine readouts (smallest adjusted p = 0.06 one-sided, 0.12 two-sided).

![Outcome](figures/Fig05_outcome.png)

*Figure 5. AUC for surgical failure after virtual removal of the SOZ, per dataset and pooled; first row, the pre-specified primary readout.*

### 11.5 Next seizure: copying the previous seizure was not beaten

- **HUP (28 patients).** Median error on the unseen seizure:
  - copying: 4.59 s;
  - slow coupling + minimal set: 4.43 s, but better than copying in only 10 patients and worse in 18 (p = 0.053);
  - two-speed + minimal set: 5.04 s, worse than copying in 24 of 28 (p = 0.0001).

  Copying was not beaten on any part of the prediction: which channels are recruited (F1 0.91 vs 0.88 and 0.87), recruitment order (ρ 0.76 vs 0.77 and 0.64), or timing.
- **ds003029 (22 patients, coupling chosen per patient):**

| Method | Error (s) | Better / worse than copy | p |
|---|---|---|---|
| Copy (mean of the other two seizures) | 8.06 | – | – |
| Slow coupling, personalised | 8.03 | 9 / 13 | 0.29 |
| Slow coupling, fixed | 8.05 | – | – |
| Two-speed, personalised | 9.38 | 1 / 21 | < 0.001 |
| Two-speed, fixed | 10.98 | 1 / 21 | < 0.001 |

Choosing the coupling per patient improved the two-speed model (17 of 22 patients, p = 0.007), but not enough. Most patients took the weakest fast coupling offered (K_f = 2 in 37 of 66 rotations).

![Next seizure](figures/Fig06_next_seizure.png)

*Figure 6. Predicting an unseen seizure. Points above the diagonal: the model did worse than copying the patient's other seizures.*

### 11.6 Robustness to pipeline choices

- **The number of generators hardly changed.** The median stayed at 1 or 2 in every variant, except two HUP networks: Granger causality (4) and the 10-mm distance network (3).
- **SOZ overlap did not come from the onset-informed start.** With uniform or random starts, the SOZ fraction was 0.62–0.66 in HUP (chance 0.13) and 0.49–0.73 in ds003029 (chance 0.21). Label-free starts did cost fit quality. **The model never beat earliest-k in any variant.**
- **The generator sets themselves were not stable.**
  - In HUP, the median Jaccard with the main set fell below 0.5 in 13 of 22 variants. It reached 0 for earliest-first removal and for a detection ratio of 2.
  - In ds003029, it fell below 0.5 in 4 of 19 variants.
  - Changing only the removal order was enough to change the set in many patients.
- **Networks:** the directed (Granger) network fitted best in ds003029 (2.41 vs 3.29 s). The distance networks fitted about as well as the main network (2.1–2.4 s), with 2–3 generators.
- **The outcome readout was the least robust result.** Its AUC kept the same direction in every variant (0.53–0.69), but stayed significant in only 10 of 22.

![Robustness](figures/Fig07_robustness.png)

*Figure 7. Robustness of the two-speed results to 22 changes in the pipeline: generators, fit error, stability of the generator set, SOZ fraction and outcome AUC.*

### 11.7 Identifiability and seizure-to-seizure variation

- **Equally good fits with different generators were common.** In HUP, a variant fitted within 1 s of the main fit with a largely different set in 10–40% of patients under label-free starts, and in 46–65% under other removal orders. In ds003029 the shares were 10–33% and 20–40%.
- **Seizures of the same patient gave different generators.**
  - The median Jaccard between per-seizure minimal sets was 0 in HUP and 0.29 in ds003029.
  - The earliest-onset channels were not more stable (0.07 and 0.33).
  - Seizures of the same patient genuinely begin in different places.

![Identifiability](figures/Fig08_identifiability.png)

*Figure 8. (a) Fits as good as the main one but with different generators (shaded corner). (b) Agreement between generator sets fitted to two seizures of the same patient. (c) Generators of sub-HUP094 under every variant.*

### 11.8 Fitting seizures jointly does not fix identifiability

If generator sets differ only because each seizure is noisy, fitting all seizures together should make them more reproducible. It did not. In the pre-stated test over 68 patients, the median Jaccard between fits from different starts was 0.44 for single fits and 0.48 for hierarchical fits (23 better, 23 worse; p = 0.35).

![Pooled seizures](figures/Fig09_pooled_seizures.png)

*Figure 9. Hierarchical fit across seizures: stability, fit error and SOZ fraction.*

### 11.9 The number of generators depends on the form of the coupling

The count of one or two generators was **not forced by the data**. Several changes to the fast term fitted the onsets as well as the main model, or slightly better, yet needed more generators:

| Variant | Generators | Fit error vs main model |
|---|---|---|
| Linear coupling, K_f = 0.3 | 15 | 0.36 s lower |
| Linear coupling, K_f = 3 | 3 | 0.24 s lower |
| Ceiling U_max = 0.5 | 3 | 1.0 s lower |
| Soft activation | 4 | 0.56 s lower |
| Higher ceiling | 1 | 8.9 s higher |

- Step-like activation reproduced the main fits exactly, which checks the refitting pipeline.
- In every variant the model's generators were no more often in the SOZ than earliest onset.
- **The measured network carried information about spread.** With shuffled contact labels, the fit was worse in 61–64 of 80 patients (p < 0.001), more generators were needed (3–4), and the outcome AUC fell to 0.58–0.63.

### 11.10 Exhaustive search for the minimal set

- The greedy search found the smallest set in 62 of 82 patients. In 19, a smaller set existed, by one generator in 14 of them.
- **In 38 of 80 patients, several sets of the minimal size fitted equally well.**
  - In 34 of these, no contact was common to all of them.
  - In 15, the equally good sets differed in their overlap with the SOZ. In most of these, one set lay entirely inside the SOZ and another entirely outside.

![Model checks](figures/Fig10_model_checks.png)

*Figure 10. (a, b) Generators and fit error under other coupling forms, activations and shuffled networks. (c) Exhaustive search: how often the greedy set was the smallest and how often equally good sets existed.*

### 11.11 Overview

| Question | Against slow coupling | Against data-only baselines | Across variants |
|---|---|---|---|
| Excitabilities in clinical order | **yes** | – | – |
| Generators per seizure | **yes** (1–3 vs 7.5–27.5) | – | median 1–2 in 22 variants; 3–15 with other coupling forms that fit as well |
| In-sample timing accuracy | no (traded for fewer generators) | – | best with Granger and partial correlation |
| Which contacts are generators | – | – | **not identifiable** |
| Generators in the SOZ | **yes** (0.62–0.66 vs 0.37–0.41) | **no** (earliest onset 0.69–0.72) | far above chance in all; never above earliest onset |
| Resected channels, seizure-free | no | no (SOZ 0.78, earliest onset 0.74) | – |
| Surgical outcome, pooled | first, +0.03 (n.s.) | first, +0.04 (n.s.) | same direction; significant in 10 of 22; none after Holm correction |
| Next seizure | no | **no** | – |

## 12. What the results mean

- **What the model says reliably.** With fast coupling, the Epileptor network no longer has to turn most recorded channels into generators to reproduce iEEG recruitment.
  - It explains each seizure from one or two generators, with excitabilities in clinical order.
  - Its generators overlap the SOZ more than those of slow coupling.
  - These features held across 22 changes to the pipeline, including starts with no onset information.

  As an account of where a seizure starts and how it spreads, this is closer to how clinicians and experimentalists describe a focus.
- **What it does not say reliably.**
  - **The number of generators** comes from the coupling form, not from the recording. The two-speed model is the most parsimonious of several adequate accounts, not the one the data select.
  - **Which contacts are generators** is not identifiable. Several different sets often fit equally well. Fitting several seizures jointly did not help.

  A contact-level "this is the EZ" should not be taken from a single fit.
- **Why the generators are not identifiable.**
  - Recruitment times are a thin description of a seizure: one number per channel, often with ties, and seconds of variation between seizures.
  - With fast coupling, an early channel can be either a generator or a neighbour recruited within a second. Within the 1-s tolerance of the search, these explanations are often indistinguishable.
  - The exhaustive search shows that the ambiguity lies in the data, not only in the greedy search.
  - Data with more information about the source would help more than a better search over the same times: high-frequency activity at onset, responses to stimulation, or the spatial shape of the onset.
- **Why the baselines are hard to beat.**
  - **SOZ:** in both datasets the SOZ is, by clinical practice, the set of contacts involved earliest. Earliest onset is therefore close to the label by construction. A model fitted to the same recruitment times can at best match it.
  - **Resected channels:** a less circular target. Even there, every model (0.70–0.74) scored below the SOZ itself (0.78), as expected when the resection was planned from the SOZ.
  - **Next seizure:** seizures of the same patient differed by 4.6–8 s per channel. Copying a seizure is already an unbiased guess at the next one. Slow coupling, with a generator at almost every channel, can memorise the fitted seizure; the two-speed model, with few generators, cannot.
  - **Outcome:** with 25 failures, the pooled test can detect an AUC difference of about 0.15, not the 0.03–0.04 observed. At its observed AUC of 0.68, a confirmatory study of the best readout would need about 92 patients with the same failure rate.
- **Relation to previous work.**
  - This does not contradict Proix et al. (2014), who showed that slow coupling explains the slow recruitment of distant regions. When the network is fitted to iEEG recruitment times, slow coupling alone reproduces the timing only by giving up the clinical meaning of the excitability map, and a fast term restores it.
  - The slow-coupling model here is the VEP network engine fitted in the same way, not the full VEP pipeline. The full pipeline uses patient-specific diffusion MRI, Bayesian inference and stereo-EEG. These cohorts lack the imaging it needs. A head-to-head comparison would need a cohort with imaging, iEEG and resection lists.

## 13. Limitations

- **The fast term is phenomenological**, and its form determines the number of generators. Excitation and inhibition are folded into x0 and one global K_f, so the model cannot say whether a contact seizes because it is intrinsically excitable or because its inhibition is weak. It also assumes the same coupling strength everywhere.
- **Not the full VEP:**
  - no patient-specific structural connectome;
  - no Bayesian inference: point estimates from a fixed-point rule, not posterior distributions;
  - the structural test used inter-contact distance in HUP only, a crude stand-in for anatomy.
- **Sampling:**
  - iEEG samples a small part of the brain, so a generator outside the implanted region appears as an early recorded contact;
  - in the pooled outcome test the virtual resection was the SOZ, which assumes the SOZ lay inside the resection.
- **Analysis plans:**
  - the plans were time-stamped but not publicly registered;
  - the pooled primary predictor was chosen after the ds003029 result was known;
  - the model checks had no pre-stated criteria;
  - nine outcome readouts were tested.
- **Mixed cohorts:**
  - HUP combines laser ablation (27) with resection (29);
  - ds003029 combines electrocorticography and stereo-EEG from four centres, three of which contributed few failures;
  - the region-scale comparison rests on one patient with a normative connectome.

## 14. What a next test would need

- **Report data-only baselines on the same patients** when a virtual-patient model is proposed as a clinical tool:
  - earliest-onset localisation;
  - the recruited-channel outcome rule;
  - copy-the-previous-seizure prediction.

  Also refit under other start maps, search orders, networks and detection settings, and state how often equally good fits disagree on the generators.
- **Use targets that do not depend on how the SOZ was drawn:** resection-based targets in seizure-free patients, or the resection cavity on post-operative imaging.
- **A single pre-registered outcome test** for the two-speed model in a new cohort with resected-contact lists and at least 25–30 failures: "few model generators inside the planned resection predicts failure". It would be compared with the recruited-channel rule and slow coupling.
- **Before that,** the model needs inference with uncertainty, and an account of seizure-to-seizure variation (for example, a per-seizure change in excitability or in the state of inhibition).

## 15. Why a third stage was needed

The Epileptor is phenomenological. The fast term folds the local balance of excitation and inhibition into one excitability value and one global gain. It can say *where* the generators are, but not *why* a seizure passes from one region to the next, and not which of its parameters the data can pin down.

The identifiability results above suggested the limit may lie in what recruitment times can tell us, not only in the model. So Stage 3 (**[MISEN](https://github.com/DonafStrange/MISEN-receiver-limited-relay)**) uses a reduced excitatory–inhibitory network model with explicit inhibition. It asks what limits recruitment, and what onset times can and cannot identify.

## 16. Stage 3 in brief: MISEN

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
