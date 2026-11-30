# Instructor notes (spoilers)

Notebooks 00-04 correspond to Exercises 0-4. Solutions of the unknown samples can also be printed with `fl.reveal(1)` / `fl.reveal(3)`.

## Toy model (Exercises 0-3)
* Multiplicity Poisson around M; 500 events per sample (1000 in Exercise 3). Flow, when present, is v2 = 0.1.
  M = 10000 in Exercises 0 and 2 (default), M = 700 in Exercise 1, M = 500 / 2600 / 10000 in Exercise 3.
* Non-flow (dijets) is used in Exercise 1 and in the playground from Q2.5 on (same jets: 30 %, 15 + 15, random directions).
* **Event planes are "stratified"**: over a sample, Psi_n is spread evenly over [0, 2pi/n) (random order). With purely random
  Psi_n the summed phi distribution keeps a residual cos(n phi) modulation of relative size ~ 2 v_n / sqrt(N_events)
  (~1 % for 500 events: a finite-statistics effect, visible when zooming in). The stratification removes it; within an event
  nothing changes. Worth mentioning if a student asks why the summed distribution is so perfectly flat.
* Dijet non-flow (Exercise 1 and playground): 30 % of the particles in back-to-back dijets of 15 + 15 particles with random
  directions; Gaussian width in phi 0.25 rad (near side) and 0.45 rad (away side). Exaggerated w.r.t. real minijets.
  The jet particles do not flow, so they dilute v2 by ~(1 - f), while the jet correlation adds delta_2 ~ 1/M:
  v2{2}^2 ~ (1-f)^2 v2^2 + delta_2. At M = 700 the net effect is v2{2} ~ 0.11 (pure flow 0.10); at large M the dilution wins.
* v_n{2} is computed from Q-vectors over all pairs; if the cumulant is less than 2 sigma above zero, 0 is printed.
* The Fourier-fit box gives V_nDelta +- error (spread of 10 sub-samples); sqrt is shown only for values > 2 sigma.
* All phi and Delta-phi axes run from -pi/2 to 3pi/2.

## Exercise 0 - answers
* Q0.1: no - Psi_2 is random in every event, so the two maxima (cos 2phi) sit at different phi.
* Q0.2: Psi_2 is uniformly distributed; adding cosines with random phases cancels the modulation.
* Q0.3: (a). In phi1 - phi2 of two particles from the same event Psi_2 cancels: <cos 2(phi1-phi2)> = v2 * v2 = v2^2.
  (b) is wrong: more statistics cannot reveal something that averages to exactly zero.
* Q0.4: cos 2Dphi has period pi; both particles prefer the same axis, which is the same at 0 and pi (same and opposite
  direction along the axis).
* Q0.5: yes: v2{2} ~ 0.100 and V2Delta ~ 0.0100 -> sqrt = 0.100.

## Exercise 1 - answers (A = flow+dijet, B = isotropic, C = flow)
M = 700, 30 % of particles in random-direction dijets of 15 + 15. Printout: A: v2{2} = 0.110 +- 0.003, B: 0 (+- 0.010),
C: 0.100 +- 0.001.
* Q1.1: A and C (noisy at M = 700); flow and flow+dijet cannot be told apart from single events.
* Q1.2: (a).
* Q1.3: B -> no correlation between particles: isotropic.
* Q1.4: pure v2 flow -> only V2Delta non-zero, V1, V3, V4 ~ 0 (C). A has a larger modulation, sharper peaks and V4Delta =
  0.0020 +- 0.0001 clearly non-zero -> not pure flow.
* Q1.5: v2{2} = v2 = 0.1.
* Q1.6: B (0, no flow) and A (0.110 > 0.1, non-flow from jets adds correlated pairs).
* Q1.7: (b).

## Exercise 2 - answers (default seed)
* Q2.1: V2Delta = 0.0100 = v2^2, v2{2} = 0.100, other coefficients ~ 0.
* Q2.2: one event = sum of three harmonics with independent planes; V_nDelta = v_n^2 (0.0100, 0.0025, 0.0009) -> sqrt
  reproduces 0.10, 0.05, 0.03.
* Q2.3: (c). For dN/dDphi ~ 1 + 2(v2^2 cos 2x + v3^2 cos 3x) the away side develops a dip when v3 > (2/3) v2 (0.067 for
  v2 = 0.1). ALICE 0-1 % Pb-Pb, PRL 107 (2011) 032301 (lecture slide "Higher order flow").
* Q2.4 (M = 700, V2 = 0.1): none / dijet: V1Delta 0 / -0.0004, V2Delta 0.0102 / 0.0114, V3Delta 0 / +0.0002,
  V4Delta 0 / +0.0021; v2{2} 0.101 / 0.107, v3{2} 0 / 0.014, v4{2} 0 / 0.046.
  Delta-phi: peaks higher and pointier, valleys flatter. Jet pairs at Dphi ~ 0 (cos n*0 = +1) and ~ pi (cos n pi = +1 for
  even n, -1 for odd n): even harmonics add, odd ones nearly cancel (not exactly: the away side is wider). A back-to-back
  dijet has the two-fold symmetry of an ellipse -> fakes elliptic flow. Narrow peaks need higher harmonics -> V4Delta.
* Q2.5: v2{2} ~ 0.107 (M = 700), 0.15 (300), 0.23 (100). Jet partners 29 of 699 (~4 %) at M = 700, 29 of 99 (~30 %) at
  M = 100: the jet correlation is a much larger share of all pairs in small events.
* Q2.6: v2{2} ~ 0.09 although v2 = 0: case (c) of slide 29 (v2 = 0, v2{2} > 0) - correlation among particles, no common plane.
* Toy artifact (note at the end of the notebook): jet particles do not flow, so at large M (e.g. 10000) v2{2} ~ 0.073 < V2
  (dilution by ~(1 - 0.3); non-flow ~1/M negligible). In reality v2 is defined over all particles: no such effect.

## Exercise 3 - answers (X = peripheral, Y = central, Z = mid-central)
X: M = 500, v2{2} = 0.075 +- 0.001, v3{2} = 0.021 +- 0.002;  Y: M = 10000, 0.035 / 0.028 (+- 0.0002);
Z: M = 2600, 0.100 / 0.035 (+- 0.0005).
* Q3.1: (a).   * Q3.2: (a).   * Q3.3: (b).
* Q3.4: X has the largest errors -> fewest particles per event (fewest pairs) -> low multiplicity -> peripheral. Consistent.

## Exercise 4 - blast wave
Semi-analytic blast wave (Huovinen et al., PLB 503 (2001) 58): rho(r, phi_s) = (r/R)(rho0 + rho2 cos 2phi_s), Boltzmann emission
at T, Cooper-Frye with Bjorken expansion -> spectra ~ mT Int I0(a) K1(b), v2 = Int cos2phi_s I2 K1 / Int I0 K1. No MC noise,
no resonance decays. Defaults T = 0.12 GeV, <beta_T> = 0.55 (rho0 ~ 0.98), rho2 = 0.13 (fixed, not a student setting).
Plots: left 1/pT dN/dpT (unit yield, scaled pi x1, K x0.1, p x0.01, like the ALICE pp vs Pb-Pb plots), right v2(pT);
in 4b the <beta_T> = 0.1 reference is dotted in both. v2 shown up to 2 GeV/c, spectra to 3.
Why only up to ~2 GeV/c: the model assumes every particle is emitted thermally from the fluid (bulk). Above ~2-3 GeV/c jets,
coalescence and energy loss dominate; the blast-wave v2 keeps rising instead of saturating as in data.
Typical numbers (<pT> / v2 at 1 GeV/c):
* <beta_T> = 0.10: pi 0.31 / 0.076, K 0.40 / 0.075, p 0.50 / 0.072 -> v2(pT) identical for all species.
* <beta_T> = 0.55: pi 0.50 / 0.113, K 0.73 / 0.083, p 1.05 / 0.023 -> <pT> close to ALICE 30-40 % values; strong mass ordering.
* Q4.1: protons. Same T = same typical kinetic energy; a heavier particle with the same kinetic energy has a larger
  momentum (non-relativistically p ~ sqrt(2 m E_kin)) -> flatter spectrum, larger <pT> (0.31 / 0.40 / 0.50 GeV/c).
* Q4.2: yes (identical v2(pT) without radial flow).
* Q4.3: all increase, the heavier the more (same velocity -> p ~ gamma beta m): pi 0.31 -> 0.50, K 0.40 -> 0.73,
  p 0.50 -> 1.05 GeV/c.
* Q4.4: protons (depleted at low pT, enhanced at high pT), cf. ALICE pp vs Pb-Pb spectra (lecture).
* Q4.5: v2(pi) > v2(K) > v2(p): mass ordering (at 1 GeV/c: 0.113 / 0.083 / 0.023).
* Q4.6: <beta_T> = 0.2 / 0.4 / 0.65: <pT> pi 0.33 / 0.39 / 0.64, p 0.55 / 0.75 / 1.40; v2 at 1 GeV/c
  (pi, K, p) = (0.122, 0.118, 0.109) / (0.137, 0.121, 0.085) / (0.087, 0.045, -0.023). Spectra flatter, most for protons;
  mass ordering grows with radial flow; at 0.65 proton v2 negative up to ~1 GeV/c. (Overall v2 at fixed pT falls at large
  <beta_T> because rho2 is kept fixed - side effect, not for students.)
* Negative proton v2 (note at the end of the notebook): low-pT protons must come from slow (out-of-plane) cells, since a
  fast in-plane cell alone gives a proton gamma*beta*m ~ 0.7 GeV/c -> more low-pT protons out-of-plane -> v2 < 0.
  Data: small, not clearly negative (model has one freeze-out time/temperature, no resonance decays, no hadronic
  rescattering).
