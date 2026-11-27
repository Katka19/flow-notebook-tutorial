# Flow hands-on (toy Monte Carlo, four Jupyter notebooks)

Open in GitHub Codespaces (Code -> Codespaces -> Create), open a notebook and run the cells from the top.
Pure numpy, every cell runs in seconds. Students write their answers in a separate answer sheet.

| Notebook | Task |
|---|---|
| `01_unknown_samples.ipynb` | Four unknown samples (isotropic / flow, with / without dijet non-flow): identify them from single events, averages, Delta-phi and v2{2}, v2{4}. |
| `02_playground.ipynb` | Choose v2, v3, v4, multiplicity, non-flow, fluctuations in one settings cell; see phi, Delta-phi and Fourier fit. |
| `03_centrality.ipynb` | Three unknown samples: central, mid-central, peripheral from v2 and v3. |
| `04_radial_flow.ipynb` | Pions, kaons, protons: spectra, v2(pT), v2 in pT intervals, without and with radial flow. |

`flowlib.py` contains the generators, observables and plotting helpers (and the encoded answers to the unknown samples).
`INSTRUCTOR_NOTES.md` has the solutions - remove it from the student repository.
