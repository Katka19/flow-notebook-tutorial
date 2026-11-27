# Flow hands-on (toy Monte Carlo, Jupyter notebook)

Open in GitHub Codespaces (Code -> Codespaces -> Create), then open `flow_exercise.ipynb` and run the cells from the top.
Everything is pure numpy: each cell runs in seconds, nothing to compile.

1. **Unknown samples A-D**: isotropic / anisotropic, with / without dijet non-flow. Look at single-event phi, the average phi,
   Delta-phi of pairs, and the printout of naive |Q2|/M, v2{2}, v2{4}.
2. **Playground**: configurable v2, v3, v4, multiplicity, non-flow (pairs, dijets), v_n fluctuations; single-event and
   Delta-phi Fourier decomposition (fit of 1 + 2 sum V_n cos(n Dphi), V_n = v_n^2).
3. **Unknown samples X, Y, Z**: central / mid-central / peripheral from v2 and v3.
4. **Radial flow**: pions, kaons, protons; spectra, v2(pT) and v2 in pT intervals, without and with radial flow
   (+ an optional blast-wave cross-check).

`flowlib.py` holds the generators and observables. It also contains the encoded answers to the unknown samples
(`fl.check(...)` / `fl.reveal(...)` in the notebook). Instructor notes: `INSTRUCTOR_NOTES.md` (delete it from the student repo).
