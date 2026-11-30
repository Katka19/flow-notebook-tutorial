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

## Exercise 0 - expected answers
Two maxima per event (cos 2phi), at different phi in each event because Psi_2 is random; (max-min)/(max+min) ~ 0.2 = 2 v2.
Summed distribution is flat because Psi_2 is uniformly distributed. In Delta-phi, Psi_2 cancels: <cos 2(phi1-phi2)> = v2^2,
so V2Delta ~ 0.0100, sqrt = 0.100, other V_nDelta ~ 0; peaks at 0 and pi because cos 2Delta-phi has period pi. Printed v2{2} ~ 0.100.

## Exercise 1 - solution
A = flow+dijet, B = isotropic, C = flow.  M = 700, 30 % of particles in random-direction dijets of 15 + 15.
Typical printout: A: v2{2} = 0.110 +- 0.003, B: 0 (+- 0.010), C: 0.100 +- 0.001.
Discussion points: summed phi is flat for all three. Single events of A and C both show cos 2phi (noisy at M = 700); they cannot
be told apart by eye. B has flat Delta-phi. A's Delta-phi has a somewhat larger modulation (same vertical scale) and a visibly
non-zero V4Delta in the box (C: consistent with 0). Since flow is known to be 0.1, A's v2{2} > 0.1 is the non-flow excess.

## Exercise 2 - what to expect
* Q2.1: V2Delta = 0.0100, v2{2} = 0.100, other coefficients ~ 0.
* Q2.2: one event shows the sum of three harmonics with independent planes; Delta-phi: V_nDelta = v_n^2 (0.01, 0.0025, 0.0009).
* Q2.3: double hump. For dN/dDphi ~ 1 + 2(v2^2 cos 2x + v3^2 cos 3x) the second derivative at x = pi is -4 v2^2 + 9 v3^2,
  so the away side develops a dip once v3 > (2/3) v2 (= 0.067 for v2 = 0.1); with v4 the condition becomes
  9 v3^2 > 4 v2^2 + 16 v4^2. The near side is always higher (v2^2+v3^2 vs v2^2-v3^2 at pi). This is the shape seen by ALICE in
  0-1 % Pb-Pb (PRL 107 (2011) 032301), where v2 ~ v3 (initial-state fluctuations dominate in ultra-central collisions).
  With V2 = 0.10, V3 = 0.05 (ratio 0.5) the away side is a single, broader and lower peak.
* Q2.4: the single-event cosine is drowned by sqrt(N) fluctuations below ~ a few hundred particles; v2{2} stays at 0.10 for all M,
  only its error grows: averaging the pairs over many events still works.
* Q2.5 (M = 700, V2 = 0.1): none -> v2{2} = 0.101, dijet -> 0.107; v3{2} ~ 0.02, v4{2} ~ 0.05 appear although set to 0.
  Even harmonics: pairs from the same jet sit at Dphi ~ 0 (cos n*0 = +1), pairs from opposite jets at Dphi ~ pi, where
  cos(n pi) = +1 for even n -> V2, V4 > 0 (back-to-back = two-fold symmetry, like an ellipse: dijets fake elliptic flow).
  For odd n, cos(n pi) = -1 and the two nearly cancel (not exactly: the away side is wider and has slightly more pairs).
* Q2.6: v2{2} = 0.15 (M = 300), 0.23 (M = 100). Through flow a particle is correlated with every other particle (common plane),
  through its jet only with its 29 jet partners, however big the event. v2{2} averages over all partners -> the smaller the
  event, the larger the jet share.
* Q2.7: V2 = 0 + dijets at M = 700 -> v2{2} ~ 0.09: case (c) of the lecture slide (v2 = 0, v2{2} > 0).
* Toy artifact (note at the end of the notebook): jet particles do not flow, so at large M (e.g. 10000) v2{2} ~ 0.073 < V2
  (dilution by ~(1 - 0.3); non-flow ~1/M negligible). In reality v2 is defined over all particles: no such effect.
* The playground uses seed 2 by default (typical values: at M = 700 pure flow gives v2{2} = 0.101 +- 0.001).

## Exercise 3 - solution (no non-flow any more)
X = peripheral (M = 500, v2 = 0.075, v3 = 0.020),
Y = central (M = 10000, v2 = 0.035, v3 = 0.028),
Z = mid-central (M = 2600, v2 = 0.10, v3 = 0.035).
Printed: X: v2{2} ~ 0.075 +- 0.001, v3{2} ~ 0.021 +- 0.002; Y: 0.035, 0.028 (+- 0.0002); Z: 0.100, 0.035.
Central: smallest v2 and v3/v2 ~ 0.8. Mid-central: largest v2 and v3. Peripheral: intermediate v2, smallest v3, and
the largest statistical errors (fewest particles) - Q3.4.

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
* Q4.1: same T = same typical kinetic energy; a heavier particle with the same kinetic energy has a larger momentum
  (non-relativistically p ~ sqrt(2 m E_kin)) -> flatter spectrum, larger <pT>.
* Q4.4: protons change most: depleted at low pT, enhanced at high pT (same velocity -> momentum ~ gamma beta m).
* Q4.6: the in-plane cells are faster; they push heavy particles to high pT, so low-pT protons come mostly from slow
  out-of-plane cells -> v2 reduced; for strong flow even negative (pT < 0.8 GeV/c), explained in the note at the end of the
  notebook. Data: small, not clearly negative (model has one freeze-out time/temperature, no resonance decays, no hadronic
  rescattering).
