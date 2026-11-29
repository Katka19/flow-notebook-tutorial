# Instructor notes (spoilers)

Notebooks 00-04 correspond to Exercises 0-4. Solutions of the unknown samples can also be printed with `fl.reveal(1)` / `fl.reveal(3)`.

## Toy model (Exercises 0-3)
* About 10000 particles per event (Poisson), 500 events per sample. Flow, when present, is v2 = 0.1, with a random Psi_n per event.
* Dijet non-flow: 30 % of the particles are in back-to-back dijets of 25 + 25 particles; Gaussian width in phi 0.05 rad (near side),
  0.08 rad (away side). Deliberately exaggerated so that it is visible at M = 10000.
* **The jet axes follow the same flow distribution as the bulk** (jets "flow" too). Therefore non-flow is always *added* on top of
  the flow: v2{2}^2 ~ v2^2 + delta_2 with delta_2 ~ f (2k-1)/M > 0 (f = fraction in jets, k = particles per jet).
  The previous version emitted the jet particles isotropically, which *diluted* the flow by (1-f); at large M the dilution won over
  the 1/M non-flow term and v2{2} came out *below* the input - that was the "flow+dijet gives smaller v2" effect.
* v_n{2} is computed from Q-vectors over all pairs; if the cumulant is less than 2 sigma above zero, 0 is printed.
* The Delta-phi axis runs from -pi/2 to 3pi/2.

## Exercise 0 - expected answers
Two maxima per event (cos 2phi), at different phi in each event because Psi_2 is random; (max-min)/(max+min) ~ 0.2 = 2 v2.
Summed distribution is flat because Psi_2 is uniformly distributed. In Delta-phi, Psi_2 cancels: <cos 2(phi1-phi2)> = v2^2,
so V2Delta ~ 0.0100, sqrt = 0.100, other V_nDelta ~ 0; peaks at 0 and pi because cos 2Delta-phi has period pi. Printed v2{2} ~ 0.100.

## Exercise 1 - solution
A = flow+dijet, B = isotropic, C = flow.
Typical printout: A: v2{2} = 0.107 +- 0.001, B: 0 (+- 0.002), C: 0.100 +- 0.0003.
Discussion points: summed phi is flat for all three (Psi_2 random). Single events of A and C both show cos 2phi; they cannot be
distinguished by eye. B has flat Delta-phi. A's Delta-phi has narrow spikes at 0 and pi on top of the cosine that the n<=4
Fourier fit cannot follow (narrow structure = many harmonics). Since flow is known to be 0.1, A's v2{2} > 0.1 is the non-flow excess.

## Exercise 2 - what to expect
* Q2.1: V2Delta = 0.0100, v2{2} = 0.100, other coefficients ~ 0.
* Q2.2: one event shows the sum of three harmonics with independent planes; Delta-phi: V_nDelta = v_n^2 (0.01, 0.0025, 0.0009).
* Q2.3: double hump. For dN/dDphi ~ 1 + 2(v2^2 cos 2x + v3^2 cos 3x) the second derivative at x = pi is -4 v2^2 + 9 v3^2,
  so the away side develops a dip once v3 > (2/3) v2 (= 0.067 for v2 = 0.1); with v4 the condition becomes
  9 v3^2 > 4 v2^2 + 16 v4^2. The near side is always higher (v2^2+v3^2 vs v2^2-v3^2 at pi). This is the shape seen by ALICE in
  0-1 % Pb-Pb (PRL 107 (2011) 032301), where v2 ~ v3 (initial-state fluctuations dominate in ultra-central collisions).
  With the default V2 = 0.10, V3 = 0.05 (ratio 0.5) the away side is a single, broader and lower peak - not a bug of the toy.
* Q2.4: the single-event cosine is drowned by sqrt(N) fluctuations below ~ a few hundred particles; the Delta-phi fit still works
  (averaging over events), with larger errors.
* Q2.5: narrow peaks at 0 and pi; even V_nDelta positive for all n (decreasing slowly with n), odd V_nDelta ~ 0
  (near side +, away side -, cancel). A narrow peak needs many harmonics.
* Q2.6: M = 10000: v2{2} ~ 0.107; M = 3000: ~ 0.12; M = 1000: ~ 0.15. Non-flow delta_2 ~ 1/M: the number of correlated
  pairs inside jets grows like M, all pairs like M^2. Non-flow always increases v2{2}.

## Exercise 3 - solution
X = peripheral (M = 500, v2 = 0.07, v3 = 0.015, + dijets: 20 % in 10+10 jets),
Y = central (M = 10000, v2 = 0.035, v3 = 0.028),
Z = mid-central (M = 2600, v2 = 0.10, v3 = 0.035).
Printed: X: v2{2} ~ 0.110, v3{2} = 0 (+- 0.009); Y: 0.035, 0.028; Z: 0.101, 0.035.
Trap: X has the largest v2{2}, inflated by non-flow (low multiplicity), so "largest v2" does not mean "mid-central";
the jet non-flow cancels in odd harmonics (near side +, away side -), which together with the small input v3 gives v3{2} ~ 0.
Central is recognised by v3/v2 ~ 0.8 and both small.

## Exercise 4 - what to expect (rho0 = 0.6)  [unchanged]
Without radial flow: identical v2(pT) for pi, K, p (by construction); protons have the largest integrated v2 (harder spectrum).
With radial flow: spectra harden, most for protons; v2 at fixed pT decreases, more for heavier particles, giving mass ordering at low pT
(0.5-1 GeV/c in my run: pi 0.048, K 0.043, p 0.037). The boost is applied after v2 is fixed from the thermal pT, and collinear to the particle direction, so it overestimates
the shift of a real blast wave. The blast-wave cell (4c) shows a stronger mass ordering with a velocity field that produces both radial and elliptic flow.
