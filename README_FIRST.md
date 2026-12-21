# README FIRST
This repository contains the preprocessing and analysis code used in the study:

Title: "Rapid decoding of neural information representation from ultrafast functional magnetic resonance imaging signals"       
Authors: Yoichi Miyawaki, Kenshu Koiso, Daniel A Handwerker, Javier Gonzalez-Castillo, Laurentius Huber, Arman Khojandi, Yuhui Chai, Daniel R Glen, Peter A Bandettini

## MRI dataset
The MRI dataset is available on OpenNeuro:
https://openneuro.org/datasets/ds006661


## Workflow
Throughout the documentation, `${EXPDIR}` refers to the root directory of the project. 
Create the required input/output directories as described in the individual README files if necessary.


### 1. Preprocessing

Follow the instructions in the corresponding README file:     

- [README for preprocessing](preprocessing/README.preprocessing.md)

to preprocess the MRI data and prepare the datasets for subsequent analyses.


### 2. Decoding and HRF analyses

Follow the instructions in the corresponding README files:

- [README for decoding analysis](decode/README.decode.md)
- [README for HRF analysis](HRF/README.HRF.md)

to perform decoding analyses, HRF computation, and related analyses.

### 3. Sparse decoding analysis

Follow the instructions in the corresponding README file:

- [README for sparse decoding analysis](sparse/README.sparse.md)

to perform sparse decoding and venous voxel analyses.

### 4. Figure generation

Follow the instructions in the corresponding README files to reproduce the materials for the figures:

**Main figures**
- Figure 1 illustrates the experiment design.
- Figure 2 can be generated from individual results obtained by preprocessing with AFNI and running `decode.py` and `compHRF.py`.
- [Figure 3](analysis/README.Figure3.md)
- [Figure 4](analysis/README.Figure4.md)
- [Figure 5](analysis/README.Figure5.md)
- [Figure 6](analysis/README.Figure6.md)
- [Figure 7](analysis/README.Figure7.md)
- [Figure 8](sparse/analysis/README.Figures8_S10.md)

**Supplementary figures**

- [Supplementary Figure 1](mapImg/README.FigureS1.md)
- [Supplementary Figure 2](mapImg/README.FigureS2.md)
- [Supplementary Figure 3](mapImg/README.FigureS3.md)
- [Supplementary Figure 4](analysis/README.FigureS4.md)
- [Supplementary Figure 5](analysis/README.FigureS5.md)
- [Supplementary Figure 6](analysis/README.FigureS6.md)
- [Supplementary Figure 7](analysis/README.FigureS7.md)
- [Supplementary Figure 8](analysis/README.FigureS8.md)
- [Supplementary Figure 9](analysis/README.FigureS9.md)
- [Supplementary Figure 10](sparse/analysis/README.Figures8_S10.md)
- [Supplementary Figure 11](analysis/README.FigureS11.md)

## Software environment

MRI data preprocessing and analyses were performed using AFNI (26.3.10),
FreeSurfer (documented versions: 5.3.0 and 6.0.0), MATLAB (R2020b), Python (see below), and R (version 3.6.1 for rpy2-based analyses and version 4.5.3 for ART analysis).

Information on Python packages and their versions is provided in the following files:

- [Preprocessing, decoding, HRF, and related analyses (Linux)](python_env/env_rapid_fmri_decoding_linux.yml)
- [Analyses using Jupyter Notebook (macOS)](python_env/env_rapid_fmri_decoding_mac_jupyter.yml)
- [Page's trend test (macOS)](python_env/env_rapid_fmri_decoding_mac_scipy17.yml)

Additional software requirements are described in the individual README files where applicable.

