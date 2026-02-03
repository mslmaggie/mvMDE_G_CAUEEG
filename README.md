# Evaluation of Graph-Based Multivariate Multiscale Dispersion Entropy for Resting-State EEG Characterisation of MCI and Dementia

This repository contains the MATLAB and Python code submitted to **EMBC** under the title:

**"Evaluation of Graph-Based Multivariate Multiscale Dispersion Entropy for Resting-State EEG Characterisation of MCI and Dementia"**

The code implements **graph-based multivariate multiscale dispersion entropy (mvMDEG)** for EEG analysis of subjects with **Mild Cognitive Impairment (MCI)**, **Dementia**, and healthy controls (**HC**). It processes resting-state EEG recordings, constructs weighted graphs from standard 10-20 electrodes, and computes entropy features for classification and group comparisons.

---

## Table of Contents

- [Introduction](#introduction)
- [Workflow Diagram](#workflow-diagram)
- [Prerequisites](#prerequisites)
- [Python Scripts](#python-scripts)
- [MATLAB Scripts](#matlab-scripts)
- [Usage](#usage)

---

## Introduction

The provided code performs the following steps:

1. **EEG Dataset Loading**
   - Loads the CAUEEG dataset (EEG recordings) and metadata using `caueeg_script.py`.
   - Optionally drops non-EEG channels such as `EKG` or `Photic`.

2. **EEG Preprocessing**
   - Organizes the dataset into subjects per diagnostic group: `normal`, `MCI`, `dementia`.
   - Converts EEG signals into MATLAB `.mat` files for further processing in MATLAB.
   - ASR reconstruction with ICA artefact removal with EKG channel.

3. **Graph Construction**
   - Constructs a weighted graph from the standard 10-20 EEG electrode positions.
   - Computes adjacency matrices and Laplacian matrices for each EEG recording.

4. **Feature Extraction**
   - Computes **multivariate multiscale dispersion entropy (mvMDE)** and **graph-based mvMDE (mvMDEG)** over sliding windows.
   - Aggregates entropy features per subject and per group.

5. **Statistical Analysis**
   - Performs one-way ANOVA and pairwise t-tests to compare entropy features between groups.
   - Visualizes group differences and highlights significant scales.

---

## Workflow Diagram

Below is a schematic of the data processing pipeline:

```text
+------------------+       +------------------+       +------------------+
| CAUEEG Dataset:  |  -->  | Python Script:   |  -->  | MATLAB Export:   |
| (EEG recordings) |       | prepare_caueeg   |       | .mat files by    |
|                  |       |                  |       | group            |
+------------------+       +------------------+       +------------------+
                                                             |
                                                             v
                                                      +------------------+
                                                      | Pre-Processing   |
                                                      | (ASR + ICA)      |
                                                      +------------------+
                                                                |
                                                                v
                                                      +------------------+
                                                      | Graph Construction|
                                                      | build_graph_from_ |
                                                      | labels_caueeg.m  |
                                                      +------------------+
                                                                |
                                                                v
                                                      +------------------+
                                                      | Feature Extraction|
                                                      | compute_mvMDEG_  |
                                                      | windows.m        |
                                                      +------------------+
                                                                |
                                                                v
                                                      +------------------+
                                                      | Statistical &    |
                                                      | Visualization    |
                                                      | plot_mvMDEG_stats|
                                                      +------------------+

```

---

## Prerequisites

### Datasets

- **CAUEEG dataset** (required): [GitHub link](https://github.com/ipis-mjkim/caueeg-ceednet/tree/main)

### Required Code
- **CAUEEG dataloader** (required): [GitHub link](https://github.com/ipis-mjkim/caueeg-ceednet/tree/main)
- **mvMDE**: [GitHub link](https://github.com/HamedAzami/mvMDE)  
- **mvMDEG**: [GitHub link](https://github.com/JohnFabila/MMDE)

### MATLAB Packages

- [FieldTrip](https://www.fieldtriptoolbox.org/)  
- [EEGlab](https://sccn.ucsd.edu/eeglab/index.php)

### Python Packages

```text
numpy
pandas
scipy
pyedflib
torchvision
```

