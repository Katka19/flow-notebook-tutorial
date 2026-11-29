# Instructor notes (spoilers)

Notebooks 00-04 correspond to Exercises 0-4 (01b is an alternative version of 01, keep only one of them for students). Solutions of the unknown samples can also be printed with `fl.reveal(1)` / `fl.reveal(3)`.

## Toy model (Exercises 0-3)
* Multiplicity Poisson around M; 500 events per sample (1000 in Exercise 3). Flow, when present, is v2 = 0.1.
  M = 10000 in Exercises 0 and 2 (default), M = 1000 in Exercise 1 (500 in 01b), M = 500 / 2600 / 10000 in Exercise 3.
* **Event planes are "stratified"**: over a sample, Psi_n is spread evenly over [0, 2pi/n) (random order). With purely random
  Psi_n the summed phi distribution keeps a residual cos(n phi) modulation of relative size ~ 2 v_n / sqrt(N_events)
  (~1 % for 500 events: a finite-statistics effect, visible when zooming in). The stratification removes it; within an event
  nothing changes. Worth mentioning if a student asks why the summed distribution is so perfectly flat.
* Dijet non-flow: a fraction FRAC_NF of the particles (30 %) is in back-to-back dijets, Gaussian width in phi 0.25 rad (near side) and
  0.45 rad (away side); 10 + 10 particles per dijet by default (Exercise 2), 15 + 15 in Exercise 1. Exaggerated w.r.t. real minijets.
* Jet axis, two options (`jet_axis=` in `make_sample` / `explore`):
  * `"flow"` (default; Exercises 1, 2): the jet axes follow the flow pattern, with v2 (and v4) enhanced to compensate the Gaussian
    smearing, so that the jet particles have the same single-particle v2 as the bulk. Non-flow is then purely *added*:
    v2{2}^2 = v2^2 + delta_2 with delta_2 ~ f (2k-1) <cos 2 Dphi>_jet / M > 0.
  * `"random"` (01b): isotropic jet axes. The jet particles do not flow and dilute v2 by (1-f):
    v2{2}^2 ~ (1-f)^2 v2^2 + delta_2. At large M the dilution wins and v2{2} < input. With f = 0.3, 15+15 jets:
    v2{2} ~ 0.10 at M = 1000, ~0.125 at M = 500 - but at M = 500 the single-event cosine is hard to see.
* v_n{2} is computed from Q-vectors over all pairs; if the cumulant is less than 2 sigma above zero, 0 is printed.
* The Fourier-fit box gives V_nDelta +- error (spread of 10 sub-samples); sqrt is shown only for values > 2 sigma.
* All phi and Delta-phi axes run from -pi/2 to 3pi/2.

## Exercise 0 - expected answers
Two maxima per event (cos 2phi), at different phi in each event because Psi_2 is random; (max-min)/(max+min) ~ 0.2 = 2 v2.
Summed distribution is flat because Psi_2 is uniformly distributed. In Delta-phi, Psi_2 cancels: <cos 2(phi1-phi2)> = v2^2,
so V2Delta ~ 0.0100, sqrt = 0.100, other V_nDelta ~ 0; peaks at 0 and pi because cos 2Delta-phi has period pi. Printed v2{2} ~ 0.100.

## Exercise 1 - solution (same assignment in 01 and 01b)
A = flow+dijet, B = isotropic, C = flow.
Typical printout, 01 (M = 1000): A: v2{2} = 0.123 +- 0.002, B: 0 (+- 0.008), C: 0.099 +- 0.001.
01b (M = 500): A: 0.125 +- 0.003, B: 0, C: 0.100 +- 0.002.
Discussion points: summed phi is flat for all three. Single events of A and C both show cos 2phi (noisy at M = 1000); they cannot
be told apart by eye. B has flat Delta-phi. With realistic (wide) jets A's Delta-phi still looks cosine-like, but the modulation is
larger (same vertical scale) and the box shows V4Delta = 0.0013 +- 0.0001 (C: consistent with 0) and a small V3Delta from the
near/away width difference. In 01b the peaks of A are visibly narrower with flatter valleys. Since flow is known to be 0.1,
A's v2{2} > 0.1 is the non-flow excess.

## Exercise 2 - what to expect
* Q2.1: V2Delta = 0.0100, v2{2} = 0.100, other coefficients ~ 0.
* Q2.2: one event shows the sum of three harmonics with independent planes; Delta-phi: V_nDelta = v_n^2 (0.01, 0.0025, 0.0009).
* Q2.3: double hump. For dN/dDphi ~ 1 + 2(v2^2 cos 2x + v3^2 cos 3x) the second derivative at x = pi is -4 v2^2 + 9 v3^2,
  so the away side develops a dip once v3 > (2/3) v2 (= 0.067 for v2 = 0.1); with v4 the condition becomes
  9 v3^2 > 4 v2^2 + 16 v4^2. The near side is always higher (v2^2+v3^2 vs v2^2-v3^2 at pi). This is the shape seen by ALICE in
  0-1 % Pb-Pb (PRL 107 (2011) 032301), where v2 ~ v3 (initial-state fluctuations dominate in ultra-central collisions).
  With V2 = 0.10, V3 = 0.05 (ratio 0.5) the away side is a single, broader and lower peak.
* Q2.4: the single-event cosine is drowned by sqrt(N) fluctuations below ~ a few hundred particles; the Delta-phi fit still works
  (averaging over events), with larger errors.
* Q2.5: broad bumps at 0 (width ~0.35 rad) and pi (~0.5 rad). V2Delta ~ 0.0003, V4Delta ~ 0.0001, V6Delta ~ 0 (wide peaks:
  few harmonics); odd V_nDelta small because near-side pairs give +cos(n*0), away-side pairs cos(n pi) = -1 for odd n (they nearly cancel;
  small positive leftover because the near side is narrower). Pure flow had only V2Delta.
* Q2.6: M = 10000: v2{2} ~ 0.102; M = 3000: ~ 0.106; M = 1000: ~ 0.117; V4Delta becomes non-zero.
  Non-flow delta_2 ~ 1/M: the number of correlated pairs inside jets grows like M, all pairs like M^2. Non-flow increases v2{2}.

## Exercise 3 - solution (no non-flow any more)
X = peripheral (M = 500, v2 = 0.075, v3 = 0.020),
Y = central (M = 10000, v2 = 0.035, v3 = 0.028),
Z = mid-central (M = 2600, v2 = 0.10, v3 = 0.035).
Printed: X: v2{2} ~ 0.075 +- 0.001, v3{2} ~ 0.021 +- 0.002; Y: 0.035, 0.028 (+- 0.0002); Z: 0.100, 0.035.
Central: smallest v2 and v3/v2 ~ 0.8. Mid-central: largest v2 and v3. Peripheral: intermediate v2, smallest v3, and
the largest statistical errors (fewest particles) - Q3.4.

## Exercise 4 - what to expect (rho0 = 0.6)  [unchanged]
Without radial flow: identical v2(pT) for pi, K, p (by construction); protons have the largest integrated v2 (harder spectrum).
With radial flow: spectra harden, most for protons; v2 at fixed pT decreases, more for heavier particles, giving mass ordering at low pT
(0.5-1 GeV/c in my run: pi 0.048, K 0.043, p 0.037). The boost is applied after v2 is fixed from the thermal pT, and collinear to the particle direction, so it overestimates
the shift of a real blast wave. The blast-wave cell (4c) shows a stronger mass ordering with a velocity field that produces both radial and elliptic flow.
