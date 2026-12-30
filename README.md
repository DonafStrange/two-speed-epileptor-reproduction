# Two-speed Epileptor network: reproduction code

Code to reproduce the results, figures and tables of the paper

> **Fewer seizure generators, no clinical gain: a multicentre test of a two-speed Epileptor network** (preprint).

**Where this fits:** this is Stage 2 of a three-stage piece of work (Virtual Epileptic Patient → two-speed Epileptor → [MISEN](https://github.com/DonafStrange/MISEN-receiver-limited-relay)). See **[Notes/Research_Path_and_Assessment.md](Notes/Research_Path_and_Assessment.md)** for what was tested here, what was and was not achieved, and why the next stage was needed.

The paper adds a fast, saturating synaptic coupling to the Epileptor network used in the Virtual Epileptic Patient (VEP), fits it to intracranial EEG recruitment times in 82 patients from two public datasets (HUP and ds003029), and compares it with the original slow coupling and with data-only rules for localisation, surgical outcome and next-seizure prediction. Notebook 19 adds the robustness and identifiability analyses, and [`model_checks/`](model_checks/) adds the coupling-form, network and search checks and the fuller outcome statistics.

This repository holds the code (notebooks, scripts, environment specifications and the lists of data files used) and, in [`supplementary_data/`](supplementary_data/), the paper's supplementary result tables. No patient recordings are stored here. Every result is recomputed from the public data, and every per-patient result is cached on disk as it is computed, so runs can be stopped and resumed.

## What reproduces what

| Notebook / script | Paper content |
|---|---|
| `Notebooks/12_…_PID08_Refit` | Hybrid normative DK-84 connectome (two of its cells are run by notebook 16); region-scale development on Penn sub-PID08 |
| `Notebooks/15_Beyond_Jirsa2016_Two_Speed_…` | Single-patient comparison of four model variants on Penn sub-PID08 (Section 3.1; Fig. 3c) |
| `Notebooks/16_HUP_Clinical_Test_…` | Network engine (`vepx.py`), fit (`hupfit.py`, `fitpat.py`), region-scale HUP analysis (DK-84, Destrieux-166) |
| `Notebooks/17_HUP_Contact_Level_Virtual_Patient_…` | Contact-level virtual patients for HUP: fits, minimal EZ, localisation, outcome with resected channels, hidden generator, cross-seizure prediction, $K_f$ scan (Tables 3–4; Figs. 2–4, 6a) |
| `Notebooks/18_New_Patients_ds003029_and_Pooled_Outcome_…` | ds003029 download (seizure windows only), 14 further HUP patients, pooled outcome test, personalised next-seizure test (Tables 5–6; Figs. 5, 6b) |
| `Notebooks/19_Robustness_Analyses_…` | Robustness and identifiability: start maps, removal orders, six networks (incl. Granger and distance-based), detection settings, per-seizure and hierarchical fits (Table 7; Figs. 7–9) |
| [`model_checks/`](model_checks/) | Coupling-form, activation and shuffled-network checks, exhaustive minimal-set search, fuller outcome statistics (Holm, PR-AUC, calibration, sample size), next-seizure split, patient flow (Sections 2.10, 3.4–3.5, 3.9–3.10; Figs. 10 and S1; Tables S2–S3) |
| `paper_figures/` | Figures 1–6 from the notebooks' cached results, including the onset features and resected-channel AUCs of Fig. 4c (see below) |

Each notebook writes its own code to `Notebooks/vep_outputs/<name>/code/` with `%%writefile` cells, so the code that produced a result is always next to it. Run the notebooks in the order 12, 15, 16, 17, 18, 19, then the scripts in `model_checks/` (commands in [its README](model_checks/README.md)).

## 1. Environments

Two Python environments are needed, both created in the repository root:

* **`tvb_legacy`** — Python 2.7 (conda), for [tvb-epilepsy](https://github.com/the-virtual-brain/tvb-epilepsy), the network engine and all fits. Jupyter kernel name `tvb_legacy`.
* **`gnn_env`** — Python 3.12 (venv), for reading the iEEG files, scoring and figures. The notebooks call it as `gnn_env/bin/python -I`.

```bash
# Python 2.7 environment
conda create -p ./tvb_legacy python=2.7
./tvb_legacy/bin/pip install -r environment/tvb_legacy_requirements.txt
./tvb_legacy/bin/python -m ipykernel install --user --name tvb_legacy --display-name tvb_legacy

# Python 3 environment
python3.12 -m venv gnn_env
gnn_env/bin/pip install -r environment/py3_requirements.txt

# tvb-epilepsy, at the commit used for the paper (imported from source, not installed)
git clone https://github.com/the-virtual-brain/tvb-epilepsy.git
git -C tvb-epilepsy checkout cfeb5e117d47b9c3ea417f872c187d3b336d2e64
```

The pinned versions in `environment/tvb_legacy_requirements.txt` are the ones used for the paper.

## 2. Data

All datasets are public. Put them under `data/` with the folder names below; the notebooks find the repository root by looking for the `data/` and `tvb-epilepsy/` folders. The exact files used are listed in `data_manifests/`.

| Folder | Dataset | Licence | Size used | How to get it |
|---|---|---|---|---|
| `data/HUP_iEEG_ds004100/` | HUP iEEG, OpenNeuro [ds004100](https://openneuro.org/datasets/ds004100) (Bernabei et al. 2022) | CC0 | 4.0 GB, 562 files | `python3 scripts/download_hup.py` |
| `data/ds003029_windows/` | Epilepsy-iEEG-Multicenter-Dataset, OpenNeuro [ds003029](https://openneuro.org/datasets/ds003029/versions/1.0.7) v1.0.7 (Li et al. 2021) | CC0 | about 4 GB of the 11 GB | `python3 scripts/prepare_ds003029.py`, then section 2 of notebook 18 downloads only 60 s before to 70 s after each seizure onset |
| `data/Li2021_supplementary/` | Clinical labels for ds003029 (SOZ contacts, outcome): Supplementary Table of Li et al. 2021, *Nat. Neurosci.* 24:1465–1474, [doi:10.1038/s41593-021-00901-w](https://doi.org/10.1038/s41593-021-00901-w) | journal | 1 file | download the supplementary spreadsheet `41593_2021_901_MOESM3_ESM.xlsx` from the article page and save it as `data/Li2021_supplementary/sup-3-41593_2021_901_MOESM3_ESM.xlsx` |
| `data/Penn3T7T_nm000454/` | Penn 3T–7T epilepsy dataset, NEMAR [nm000454](https://www.nemar.org/dataset/nm000454) v1.0.2, sub-PID08 | CC-BY-4.0 | about 0.5 GB | `python3 scripts/download_penn.py` |
| `data/VirtualEpilepticCohort/` | Virtual Epileptic Patient Cohort, EBRAINS [doi:10.25493/XWG2-S8X](https://doi.org/10.25493/XWG2-S8X); subjects sub-001, sub-005, sub-012 (used as a subcortical template) | EBRAINS terms | 3.8 MB | free EBRAINS login; see below |
| `data/normative_connectome/connectivity_68.zip` | TVB default DK-68 connectome | GPL-3 (tvb-data) | 20 kB | `gnn_env/bin/pip install tvb-data` and copy `tvb_data/connectivity/connectivity_68.zip` |
| `~/mne_data/MNE-fsaverage-data/` | FreeSurfer fsaverage (contact-to-region mapping in notebook 16) | FreeSurfer | about 0.8 GB | `gnn_env/bin/python -c "import mne; mne.datasets.fetch_fsaverage()"` |

**Virtual Epileptic Patient Cohort.** Accept the dataset's access conditions on its EBRAINS page, then download, for sub-001, sub-005 and sub-012: the top-level `dataset_description.json`, `participants.tsv` and `vep_atlas.tsv`; `sub-XXX/sub-XXX_electrodes.tsv`; `derivatives/tvb/sub-XXX/struct/` (connectome zip and gain matrix); and `derivatives/tvb/sub-XXX/ses-01/VEPhypothesis/parameters/`. Unzip `sub-001_connectome.zip` into `sub-001_connectome/` next to it. `python3 scripts/check_vep_cohort.py` checks every file against the sizes and SHA-256 checksums of the copy used for the paper.

**Dataset versions.** The HUP files were taken from OpenNeuro's public S3 bucket (the paper cites snapshot v1.1.3). `download_hup.py` warns if a file's size differs from the paper's copy.

Please cite the datasets as their providers request.

## 3. Running

Start Jupyter from the repository root and run the notebooks in order (kernel `tvb_legacy`). The first run is long: the contact-level fits of notebooks 17–18 take many hours on a multi-core machine, and notebook 19's 2,050 robustness runs took about 8 hours on 10–12 cores. Every step is skipped when its per-patient result already exists. The number of parallel workers is set by `WORKERS` in each notebook's setup cell.

Figures 1–6 come from `paper_figures/`, run from inside that folder after notebooks 12–18:

```bash
cd paper_figures
SUBS=$(ls ../Notebooks/vep_outputs/hup_contact/contacts | sed 's/\.json$//' | paste -sd, -)
../gnn_env/bin/python -I prep_features.py ../data/HUP_iEEG_ds004100 ../Notebooks/vep_outputs/hup_contact/contacts \
      ../Notebooks/vep_outputs/hup_contact/features "$SUBS"    # per-channel onset features (Fig. 4c)
../tvb_legacy/bin/python resected_auc.py              # Fig. 4c table  -> Dres.csv
../tvb_legacy/bin/python sim_example.py sub-HUP094 ex_HUP094.pkl   # Fig. 2 example traces
../gnn_env/bin/python collect.py                      # every number used in the figures -> tables.pkl
../gnn_env/bin/python figs.py out                     # Figures 1-6 -> out/
```

In `out/`, `fig1_model_example.png` is the paper's Figure 2 and `fig2_design.png` its Figure 1; the others match their numbers.

Figures 7–9 and Table 7 are written by notebook 19 to `Notebooks/vep_outputs/robustness/figures/`. Figure 10, Figure S1 and Tables S2–S3 come from the scripts in [`model_checks/`](model_checks/README.md); their outputs are also stored in `model_checks/results/` and `model_checks/figures/`.

## Supplementary data

[`supplementary_data/`](supplementary_data/) holds the 19 CSV result tables behind the paper's figures and tables (S01–S19), with a [README](supplementary_data/README.txt) describing each file and its columns. They are the same tables submitted to medRxiv as the paper's supplementary file. Patient IDs are the public, de-identified subject IDs of the source datasets. Running the notebooks regenerates them.

## Analysis plans

The plan of each test was written down, with a time stamp, before the test was run. The plans for the robustness analyses are reproduced in section 2 of notebook 19; the others are summarised in the paper's Supplementary Table S1.

## Use of AI tools

An AI assistant (Claude, Anthropic) helped write the analysis code and figures. The author checked the analyses and takes responsibility for them.

## Licence

The code in this repository is released under the MIT licence (see `LICENSE`). It does not cover the datasets, the Li et al. 2021 supplementary table, tvb-epilepsy or tvb-data, which keep their own licences and terms (see the data table above). The files in `data_manifests/` are lists of public files and their sizes; `ds003029_listing.xml` and `ds003029_participants.tsv` come from the CC0 OpenNeuro dataset ds003029.
