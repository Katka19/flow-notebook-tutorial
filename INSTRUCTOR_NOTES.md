# Instructor notes (spoilers)

Notebooks 01-04 correspond to Parts 1-4 below. Solutions can also be printed with `fl.reveal(1)` / `fl.reveal(3)`.

## Part 1 - solution
A = flow+dijet, B = isotropic, C = flow, D = isotropic+dijet (flow: v2 = 0.06; dijets: 20 % of particles in 5+5 clusters; M = 300, 4000 events).
Typical printout (my run): 
| | naive | v2{2} | v2{4} |
|---|---|---|---|
| A | 0.086 | 0.077 | 0.039 |
| B | 0.051 | n/a | n/a |
| C | 0.076 | 0.061 | 0.061 |
| D | 0.074 | 0.060 | n/a |
Discussion points: naive |Q2|/M ~ sqrt(pi/(4M)) = 0.051 even for isotropic events; Delta-phi shows a cos(2 Dphi) modulation for flow AND dijets
(cannot separate them); v2{4} does. A: v2{4} (0.039) is below the input 0.06, because the 4-particle cumulant of the
dijet sample is not exactly zero at this multiplicity. v2{4} is also noisy: the 4th root of a noise-level cumulant gives ~0.03 for M=300 - check with more events.

## Part 3 - solution
X = peripheral (M = 80, v2 = 0.04 + 6 % dijets, v3 = 0.01), Y = central (M = 700, v2 = 0.03, v3 = 0.026), Z = mid-central (M = 300, v2 = 0.09, v3 = 0.03).
Printed v2{2}: X ~ 0.07, Y ~ 0.029, Z ~ 0.090; v3{2}: X n/a, Y ~ 0.026, Z ~ 0.030.
Trap: X's v2{2} is inflated by non-flow, so "largest v2" does not mean "most semi-central"; central is recognised by v3 ~ v2 and both small.

## Part 4 - what to expect (rho0 = 0.6)
Without radial flow: identical v2(pT) for pi, K, p (by construction); protons have the largest integrated v2 (harder spectrum).
With radial flow: spectra harden, most for protons; v2 at fixed pT decreases, more for heavier particles, giving mass ordering at low pT
(0.5-1 GeV/c in my run: pi 0.048, K 0.043, p 0.037). The boost is applied after v2 is fixed from the thermal pT, and collinear to the particle direction, so it overestimates
the shift of a real blast wave. The blast-wave cell (4c) shows a stronger mass ordering with a velocity field that produces both radial and elliptic flow.
