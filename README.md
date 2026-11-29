# Flow hands-on (toy Monte Carlo, Jupyter notebooks)

Open in GitHub Codespaces (Code -> Codespaces -> Create), open a notebook and run the cells from the top.
Pure numpy, every cell runs in a few seconds. Students write their answers in a separate answer sheet.

> **First time only: choose the kernel.** When you run the first code cell (`import numpy ...`), a box
> **"Select Kernel"** appears **at the very top of the window** (easy to miss). Choose
> **Python Environments... -> Python 3.11 (`/usr/local/bin/python`)**.

The toy events are Pb-Pb-like: about 10000 particles per event (Exercise 1: 1000, so that non-flow is visible), and flow (when present) is v2 = 0.1.

| Notebook | Task |
|---|---|
| `00_distributions.ipynb` | Known sample (pure flow, v2 = 0.1): single-event phi, event-summed phi and Delta-phi distributions - what do they mean? |
| `01_unknown_samples.ipynb` | Three unknown samples (isotropic / flow / flow + dijet): identify them from single events, summed phi, Delta-phi and v2{2}. |
| `01b_unknown_samples_random_jets.ipynb` | Same as 01, but the jet directions are random (jets do not flow), M = 500. For the instructor to compare - keep only one of 01 / 01b for students. |
| `02_playground.ipynb` | Choose v2, v3, v4, multiplicity and dijet non-flow in one settings cell; see phi, Delta-phi with Fourier fit, and vn{2}. |
| `03_centrality.ipynb` | Three unknown samples: central, mid-central, peripheral from v2{2} and v3{2}. |
| `04_radial_flow.ipynb` | Pions, kaons, protons: spectra, v2(pT), v2 in pT intervals, without and with radial flow. |

`flowlib.py` contains the generators, observables and plotting helpers (and the encoded answers to the unknown samples).
`INSTRUCTOR_NOTES.md` has the solutions - remove it from the student repository.
