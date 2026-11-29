"""flowlib.py - helper functions for the flow notebooks (numpy + matplotlib only).

Students: you are welcome to read this file, but it contains the (lightly encoded) answers
to the "unknown sample" exercises - try the exercises first!
"""
import base64, json
import numpy as np
import matplotlib.pyplot as plt

_RNG = np.random.default_rng()
SPECIES = {"pion": 0.13957, "kaon": 0.49368, "proton": 0.93827}      # masses [GeV]
COLORS = {"pion": "C0", "kaon": "C1", "proton": "C2"}

# Default toy-event settings
MULT = 10000          # mean number of particles per event (Pb-Pb-like; Exercise 1 uses fewer, see _P1_MULT)
V2_FLOW = 0.10        # v2 used whenever a sample "has flow"
JET_SIZE = 10         # particles per jet (near side) - the away-side jet has the same number
JET_WIDTH = 0.25      # Gaussian width [rad] of the near-side jet in phi
AWAY_WIDTH = 0.45     # Gaussian width [rad] of the away-side jet (wider: acoplanarity, kT)
FRAC_NF = 0.30        # fraction of particles that belong to dijets (exaggerated)
JET_AXIS = "flow"     # "flow": jet axes follow the flow pattern; "random": jet axes isotropic
PHI_LO = -np.pi / 2   # all phi and Delta-phi axes run from -pi/2 to 3pi/2


# =====================================================================================
#  Parts 0-3: azimuthal-angle toy events
# =====================================================================================
def wrap(phi):
    """Map angles into [-pi/2, 3pi/2)."""
    return np.mod(phi - PHI_LO, 2 * np.pi) + PHI_LO


def sample_phi(n, vn, psi, rng=_RNG):
    """n angles from dN/dphi ~ 1 + 2 sum_n v_n cos(n (phi - Psi_n))   (accept-reject).
    vn, psi: dicts {harmonic n: value}."""
    out = np.empty(0)
    vmax = 1 + 2 * sum(abs(v) for v in vn.values())
    while out.size < n:
        phi = rng.uniform(-np.pi, np.pi, int(1.3 * n) + 10)
        w = 1 + 2 * sum(v * np.cos(k * (phi - psi[k])) for k, v in vn.items())
        out = np.concatenate([out, phi[rng.uniform(0, vmax, phi.size) < w]])
    return out[:n]


def toy_event(mult=MULT, vn=None, nonflow="none", frac_nf=FRAC_NF, rng=_RNG, psi=None, jet_size=JET_SIZE,
              jet_width=JET_WIDTH, away_width=AWAY_WIDTH, jet_axis=JET_AXIS):
    """One toy event -> array of phi in [-pi/2, 3pi/2).
    mult     : mean number of particles (Poisson fluctuating)
    vn       : flow coefficients {2: v2, 3: v3, 4: v4}
    psi      : symmetry planes {n: Psi_n}; random if not given
    nonflow  : 'none' | 'dijet'
               dijet = back-to-back pairs of jets, jet_size particles each, near side around the jet axis
               and away side around axis + pi (Gaussian widths jet_width, away_width).
    frac_nf  : fraction of the particles that belong to dijets
    jet_axis : 'flow'   - jet axes follow the flow pattern, such that the jet particles have the same v2 as
                          the bulk (jets 'flow' too): non-flow is simply ADDED on top of the flow
               'random' - jet axes isotropic: the jet particles do not flow, so they also DILUTE the flow
                          of the event by a factor (1 - frac_nf)"""
    M = rng.poisson(mult)
    vn = {k: v for k, v in (vn or {}).items() if v != 0}
    if psi is None:
        psi = {k: rng.uniform(-np.pi, np.pi) for k in vn}
    flowing = (lambda n: sample_phi(n, vn, psi, rng)) if vn else (lambda n: rng.uniform(-np.pi, np.pi, n))
    njet = 0
    if nonflow == "dijet" and frac_nf > 0:
        njet = min(rng.poisson(frac_nf * M / (2 * jet_size)), M // (2 * jet_size))
    elif nonflow not in ("none", "dijet"):
        raise ValueError("nonflow must be 'none' or 'dijet'")
    phi = flowing(M - 2 * jet_size * njet)
    if njet:
        if jet_axis == "flow":
            # The Gaussian spread around the axis reduces v_n of the jet particles by
            # s_n = <exp(-n^2 sigma^2/2)> (near and away side).  The axes get v_n / s_n for even n, so that the
            # jet particles carry the SAME single-particle v2 (and v4) as the bulk: no dilution, non-flow only adds.
            # (Odd n: the away side flips the sign, cannot be compensated - left as is.)
            s_n = {n: 0.5 * (np.exp(-n ** 2 * jet_width ** 2 / 2) + np.exp(-n ** 2 * away_width ** 2 / 2)) for n in vn}
            vax = {n: (min(v / s_n[n], 0.4) if n % 2 == 0 else v) for n, v in vn.items()}
            axis = sample_phi(njet, vax, psi, rng) if vn else rng.uniform(-np.pi, np.pi, njet)
        elif jet_axis == "random":
            axis = rng.uniform(-np.pi, np.pi, njet)
        else:
            raise ValueError("jet_axis must be 'flow' or 'random'")
        near = (axis[:, None] + rng.normal(0, jet_width, (njet, jet_size))).ravel()
        away = (axis[:, None] + np.pi + rng.normal(0, away_width, (njet, jet_size))).ravel()
        phi = np.concatenate([phi, near, away])
    return wrap(phi)


def make_sample(nev=500, mult=MULT, v2=0.0, v3=0.0, v4=0.0, nonflow="none", frac_nf=FRAC_NF,
                seed=None, **jet):
    """A list of nev toy events (extra keywords jet_size, jet_width, away_width, jet_axis go to toy_event).

    The symmetry planes Psi_n are uniformly distributed, but 'stratified': over the sample they are spread
    evenly in [0, 2pi/n) (in random order).  With purely random Psi_n the summed phi distribution keeps a
    residual cos(n phi) modulation of relative size ~ 2 v_n / sqrt(nev) (~1 % for 500 events) - a finite-
    statistics effect.  The stratification removes it, so the summed distribution is really flat.
    Nothing else changes: within one event Psi_n is still a single unknown angle."""
    rng = np.random.default_rng(seed) if seed is not None else _RNG
    vn = {2: v2, 3: v3, 4: v4}
    planes = {n: (rng.permutation(nev) + rng.uniform()) / nev * 2 * np.pi / n for n in vn}
    return [toy_event(mult, vn, nonflow, frac_nf, rng, psi={n: planes[n][i] for n in vn}, **jet)
            for i in range(nev)]


# ------------------------------------------------------------------ observables
def qvec(phi, n):
    """Flow vector  Q_n = sum_j exp(i n phi_j)."""
    return np.sum(np.exp(1j * n * phi))


def vn2_err(events, n=2):
    """v_n{2} from the 2-particle cumulant <<cos n(phi1-phi2)>> (all pairs, Q-vector method) and its
    statistical error (from the event-by-event spread).  A cumulant that is negative or less than
    2 standard deviations above zero (= consistent with zero, or anti-correlation) gives v_n{2} = 0."""
    M = np.array([e.size for e in events], float)
    num = np.array([abs(qvec(e, n)) ** 2 for e in events]) - M
    den = M * (M - 1)
    c2 = num.sum() / den.sum()
    dc2 = np.std(num / den, ddof=1) / np.sqrt(len(events))
    if c2 <= 2 * dc2:                    # not significantly above zero -> quote 0
        return 0.0, np.sqrt(max(c2, 0) + dc2)
    v = np.sqrt(c2)
    return v, min(dc2 / (2 * v), np.sqrt(dc2))


def vn_2pc(events, n=2):
    """v_n{2} (0 if the 2-particle cumulant is negative)."""
    return vn2_err(events, n)[0]


def summary(events, name="", harmonics=(2, 3), show_mult=True):
    """Print v_n{2}, one harmonic per line."""
    info = f"{len(events)} events" + (f", <M> = {np.mean([e.size for e in events]):.0f}" if show_mult else "")
    print(f"--- {name} ---   ({info})" if name else f"--- ({info})")
    for n in harmonics:
        v, dv = vn2_err(events, n)
        print(f"   v{n}{{2}} = {v:.4f} +- {dv:.4f}")


# -------------------------------------------------------------- delta-phi, Fourier fit
DPHI_LO = PHI_LO              # Delta-phi axis runs from -pi/2 to 3pi/2: near side left, away side right


def dphi_counts(events, nphi=180):
    """Pair counts vs Delta phi, event by event, using all events and all pairs.
    Each event's phi histogram h (nphi bins) is auto-correlated (via FFT): the number of ordered pairs
    with lag k is  sum_i h_i h_{i+k}  (self-pairs removed).
    Returns (array (nev, nphi), bin centres), the centres running from -pi/2 to 3pi/2."""
    H = np.stack([np.histogram(e, nphi, range=(PHI_LO, PHI_LO + 2 * np.pi))[0] for e in events]).astype(float)
    C = np.fft.irfft(np.abs(np.fft.rfft(H, axis=1)) ** 2, n=nphi, axis=1)
    C[:, 0] -= H.sum(axis=1)
    lag = np.arange(nphi) * 2 * np.pi / nphi
    lag = np.where(lag >= DPHI_LO + 2 * np.pi - 1e-9, lag - 2 * np.pi, lag)
    order = np.argsort(lag)
    return C[:, order], lag[order]


def dphi_hist(events, nphi=180):
    """Histogram of Delta phi = phi_i - phi_j over all pairs i != j in the same event, all events."""
    C, centers = dphi_counts(events, nphi)
    return centers, C.sum(axis=0)


def fit_dphi(centers, counts, nmax=4):
    """Least-squares Fourier fit  counts = A [1 + 2 sum_n V_n cos(n dphi)].
    Returns V (index n-1 -> V_n) and A.  For pure flow  V_n = v_n^2."""
    X = np.column_stack([np.ones_like(centers)] + [2 * np.cos(n * centers) for n in range(1, nmax + 1)])
    c = np.linalg.lstsq(X, counts, rcond=None)[0]
    return c[1:] / c[0], c[0]


def fourier_curve(x, Vs, A=1.0):
    """A * (1 + 2 sum V_n cos(n x))   for Vs = [V_1, V_2, ...]"""
    return A * (1 + 2 * sum(V * np.cos((n + 1) * x) for n, V in enumerate(Vs)))


# ----------------------------------------------------------------------- plotting


def _nbins(phi):
    """Fewer bins for small events, so that single-event histograms are not dominated by noise."""
    return int(np.clip(4 * round(phi.size / 240), 12, 36))


def _single(ax, phi, title, fourier_nmax=0, nbins=None):
    """phi histogram of one event (optionally with its Fourier decomposition from the Q-vectors)."""
    nb = nbins or _nbins(phi)
    ax.hist(phi, nb, range=(PHI_LO, PHI_LO + 2 * np.pi), histtype="step", lw=1.5)
    x = np.linspace(PHI_LO, PHI_LO + 2 * np.pi, 300)
    if fourier_nmax:
        y = 1 + 2 * sum(abs(qvec(phi, n)) / phi.size * np.cos(n * x - np.angle(qvec(phi, n)))
                        for n in range(1, fourier_nmax + 1))
        ax.plot(x, phi.size / nb * y, "k--", lw=1, label=f"Fourier, n<={fourier_nmax}")
        ax.legend(fontsize=7, loc="lower right")
    ax.set_ylim(0)
    ax.set_xlim(PHI_LO, PHI_LO + 2 * np.pi); _pi_ticks(ax, PHI_LO, PHI_LO + 2 * np.pi)
    ax.set_title(title, fontsize=9); ax.set_xlabel(r"$\varphi$"); ax.set_ylabel("particles", fontsize=8)


def _average(ax, events, title):
    ax.hist(np.concatenate(events), 36, range=(PHI_LO, PHI_LO + 2 * np.pi), histtype="step", lw=1.5, color="C3")
    ax.set_ylim(0); ax.set_xlim(PHI_LO, PHI_LO + 2 * np.pi); _pi_ticks(ax, PHI_LO, PHI_LO + 2 * np.pi)
    ax.set_title(title, fontsize=9); ax.set_xlabel(r"$\varphi$"); ax.set_ylabel("particles", fontsize=8)


def _pi_ticks(ax, lo, hi):
    labels = {-1.0: r"$-\pi$", -0.5: r"$-\pi/2$", 0.0: "0", 0.5: r"$\pi/2$", 1.0: r"$\pi$", 1.5: r"$3\pi/2$"}
    t = [k for k in labels if lo / np.pi - 1e-9 <= k <= hi / np.pi + 1e-9]
    ax.set_xticks([k * np.pi for k in t]); ax.set_xticklabels([labels[k] for k in t])


def _dphi(ax, events, title, nmax=4, fit=True, box=False, ylim=None):
    """Delta-phi distribution (normalised to its mean) with optional Fourier fit and result box.
    Returns fitted V_n and the (min, max) of the data."""
    C, c = dphi_counts(events)
    h = C.sum(axis=0)
    V, A = fit_dphi(c, h, nmax)
    parts = np.array_split(np.arange(len(events)), 10)            # error from the spread of 10 sub-samples
    dV = np.array([fit_dphi(c, C[q].sum(axis=0), nmax)[0] for q in parts]).std(axis=0, ddof=1) / np.sqrt(10)
    mean = h.mean(); y = h / mean
    ax.plot(c, y, "o", ms=2.5, label="pairs")
    if fit:
        xf = np.linspace(c[0], c[-1], 400)
        ax.plot(xf, fourier_curve(xf, V, A) / mean, "r-", lw=1.2, label=f"Fourier fit, n<={nmax}")
    if ylim is None:                      # zoomed: the correlation is a % effect on top of a flat background
        lo, hi = y.min(), y.max()
        r = max(hi - lo, 0.004)
        mid = 0.5 * (hi + lo)
        ylim = (mid - 0.6 * r, mid + (1.2 if box else 0.75) * r)
    ax.set_ylim(*ylim)
    ax.set_xlim(DPHI_LO, DPHI_LO + 2 * np.pi); _pi_ticks(ax, DPHI_LO, DPHI_LO + 2 * np.pi)
    ax.set_xlabel(r"$\Delta\varphi = \varphi_1-\varphi_2$"); ax.set_ylabel("pairs / mean (zoomed)", fontsize=8)
    ax.set_title(title, fontsize=10); ax.legend(fontsize=10, loc="upper left")
    if box:
        lines = ["Fourier fit  (sqrt if > 2 sigma)"]
        for n in range(1, nmax + 1):
            s = f"  \u221a={np.sqrt(V[n - 1]):.4f}" if V[n - 1] > 2 * dV[n - 1] else ""
            lines.append(f"V{n}\u0394 = {V[n - 1]:+.5f}\u00b1{dV[n - 1]:.5f}{s}")
        ax.text(0.99, 0.98, "\n".join(lines), transform=ax.transAxes, ha="right", va="top", ma="left", fontsize=9.5,
                family="monospace", bbox=dict(boxstyle="round", fc="white", ec="0.6", alpha=0.9))
    return V, (y.min(), y.max())


def plot_single_events(events, n=3, name=""):
    """phi distributions of the first n events."""
    fig, ax = plt.subplots(1, n, figsize=(4.3 * n, 3.3), squeeze=False)
    for k in range(n):
        _single(ax[0, k], events[k], f"{name} event {k + 1}  (N = {events[k].size})")
    plt.tight_layout(); plt.show()


def plot_average(events, name=""):
    """phi distribution summed over all events."""
    fig, ax = plt.subplots(figsize=(4.5, 3.3))
    _average(ax, events, f"{name} sum of {len(events)} events")
    plt.tight_layout(); plt.show()


def plot_dphi(events, name="", nmax=4):
    """Delta-phi distribution of all pairs with Fourier fit and the fitted coefficients."""
    fig, ax = plt.subplots(figsize=(6, 3.8))
    V, _ = _dphi(ax, events, name, nmax=nmax, box=True)
    plt.tight_layout(); plt.show()
    return V


def compare_samples(samples, nmax=4):
    """One row per sample: one single event, the sum of all events, the Delta-phi distribution with Fourier
    fit and fitted coefficients (same vertical scale for all samples).  Then v2{2} for every sample."""
    names = list(samples)
    fig, ax = plt.subplots(len(names), 3, figsize=(15, 3.4 * len(names)), squeeze=False,
                           gridspec_kw=dict(width_ratios=[1, 1, 1.35]))
    ranges = []
    for i, name in enumerate(names):
        ev = samples[name]
        _single(ax[i, 0], ev[0], f"sample {name}: one event  (N = {ev[0].size})")
        _average(ax[i, 1], ev, f"sample {name}: sum of {len(ev)} events")
        ranges.append(_dphi(ax[i, 2], ev, f"sample {name}: pairs", nmax=nmax, box=True)[1])
    lo, hi = min(r[0] for r in ranges), max(r[1] for r in ranges)
    for i in range(len(names)):
        ax[i, 2].set_ylim(lo - 0.1 * (hi - lo), hi + 1.0 * (hi - lo))
    plt.tight_layout(); plt.show()
    for name in names:
        summary(samples[name], f"sample {name}", harmonics=(2,))


def centrality_summary(samples):
    """v2{2} and v3{2} printout and the v3{2} vs v2{2} plot, in one go."""
    res = {}
    for name, ev in samples.items():
        summary(ev, f"sample {name}", harmonics=(2, 3), show_mult=False)
        res[name] = (vn2_err(ev, 2), vn2_err(ev, 3))
    fig, ax = plt.subplots(figsize=(5, 4.3))
    for name, ((v2, e2), (v3, e3)) in res.items():
        ax.errorbar(v2, v3, xerr=e2, yerr=e3, fmt="o", ms=10, label=name)
        ax.annotate(f"  {name}", (v2, v3), fontsize=12)
    top = max(max(a[0], b[0]) for a, b in res.values()) * 1.15
    ax.plot([0, top], [0, top], "k:", lw=1, label="v3 = v2")
    ax.set_xlabel("v2{2}"); ax.set_ylabel("v3{2}"); ax.set_xlim(0, top); ax.set_ylim(0, top)
    ax.legend(); plt.tight_layout(); plt.show()


# =====================================================================================
#  Unknown samples (Parts 1 and 3)
# =====================================================================================
def _enc(d):  return base64.b64encode(json.dumps(d).encode()).decode()
def _dec(s):  return json.loads(base64.b64decode(s).decode())

_PART1_SOL = "eyJBIjogImZsb3crZGlqZXQiLCAiQiI6ICJpc290cm9waWMiLCAiQyI6ICJmbG93In0="
_PART3_SOL = "eyJYIjogInBlcmlwaGVyYWwgKDYwLTcwJSkiLCAiWSI6ICJjZW50cmFsICgwLTUlKSIsICJaIjogIm1pZC1jZW50cmFsICgzMC00MCUpIn0="

# Exercise 1: lower multiplicity than central Pb-Pb, so that non-flow (~1/M) is clearly visible.
# The jet axes are random, so the jet particles do not flow: they also dilute v2 by ~(1 - frac_nf).
_P1_MULT = 700
_P1_JET = dict(frac_nf=0.30, jet_size=20, jet_axis="random")


def _p1_config(label):
    return {"isotropic": dict(), "flow": dict(v2=V2_FLOW),
            "flow+dijet": dict(v2=V2_FLOW, nonflow="dijet", **_P1_JET)}[label]


_P3_CONFIG = {
    "peripheral (60-70%)":  dict(mult=500,   v2=0.075, v3=0.020),
    "central (0-5%)":       dict(mult=10000, v2=0.035, v3=0.028, v4=0.012),
    "mid-central (30-40%)": dict(mult=2600,  v2=0.100, v3=0.035, v4=0.018),
}


def unknown_samples_part1(nev=500):
    """Three samples named A-C (assignment hidden)."""
    sol = _dec(_PART1_SOL)
    return {k: make_sample(nev, mult=_P1_MULT, seed=100 + i, **_p1_config(v)) for i, (k, v) in enumerate(sol.items())}


def unknown_samples_part3(nev=1000):
    """Three Pb-Pb-like samples X, Y, Z of different centrality (assignment hidden)."""
    sol = _dec(_PART3_SOL)
    return {k: make_sample(nev, seed=200 + i, **_P3_CONFIG[v]) for i, (k, v) in enumerate(sol.items())}


def check(part, answers):
    """Check your answers without revealing the solution.  answers: dict sample -> label"""
    sol = _dec(_PART1_SOL if part == 1 else _PART3_SOL)
    for k, v in answers.items():
        ok = v.strip().lower().split(" ")[0] == sol[k].lower().split(" ")[0]
        print(f"  {k}: {'correct' if ok else 'not correct (yet)'}")


def reveal(part):
    sol = _dec(_PART1_SOL if part == 1 else _PART3_SOL)
    for k, v in sol.items():
        print(f"  {k}: {v}")
    if part == 1:
        print(f"\n  Input: M = {_P1_MULT}, flow = v2 of {V2_FLOW}; dijet = 30% of particles in jets of 20+20 particles "
              "with random directions")


# =====================================================================================
#  Part 4: pions, kaons, protons from a blast wave - spectra, v2(pT) and radial flow
# =====================================================================================
#  Blast wave (Siemens-Rasmussen, Schnedermann-Sollfrank-Heinz; with elliptic flow as in Huovinen et al.,
#  PLB 503 (2001) 58): at freeze-out the fireball is a disc of radius R; the fluid at radius r and azimuth phi_s
#  moves outward with transverse flow rapidity
#        rho(r, phi_s) = (r/R) [rho0 + rho2 cos(2 phi_s)],      beta = tanh(rho),
#  and every fluid cell emits particles thermally (Boltzmann, temperature T) in its own rest frame.
#  Integrating over the source (Cooper-Frye, Bjorken longitudinal expansion) gives
#        dN/(pT dpT)  ~  mT  Int r dr dphi_s  I0(a) K1(b)
#        v2(pT)       =  Int r dr dphi_s cos(2 phi_s) I2(a) K1(b)  /  Int r dr dphi_s I0(a) K1(b)
#  with a = pT sinh(rho) / T and b = mT cosh(rho) / T.  The same velocity field gives radial AND elliptic flow.
#  No resonance decays; meant for pT below ~2 GeV/c.  Bessel functions by numerical quadrature (numpy only).

_trapz = getattr(np, "trapezoid", None) or np.trapz      # numpy >= 2 / older numpy
_TH = np.linspace(0, np.pi, 65)
_TT = np.linspace(0, 7, 250)


def _bessel_I(n, a):
    return _trapz(np.exp(a[..., None] * np.cos(_TH)) * np.cos(n * _TH), _TH, axis=-1) / np.pi


def _bessel_K1(x):
    return _trapz(np.exp(-x[..., None] * np.cosh(_TT)) * np.cosh(_TT), _TT, axis=-1)


def _source_grid(rho0, rho2, nr=30, nphi=16):
    r = (np.arange(nr) + 0.5) / nr
    ph = (np.arange(nphi) + 0.5) / nphi * np.pi / 2          # symmetry: phi_s in [0, pi/2] is enough
    R, PH = np.meshgrid(r, ph, indexing="ij")
    return R, PH, R * (rho0 + rho2 * np.cos(2 * PH))


def mean_beta(rho0, nr=400):
    """Average transverse velocity <beta_T> of the source (weighted with r dr) for flow rapidity rho0."""
    r = (np.arange(nr) + 0.5) / nr
    return np.sum(r * np.tanh(r * rho0)) / np.sum(r)


def rho0_for_beta(beta):
    """Inverse of mean_beta."""
    grid = np.linspace(0, 3, 601)
    return np.interp(beta, [mean_beta(g) for g in grid], grid)


def blastwave(m, pt, T=0.12, beta=0.55, rho2=0.13):
    """Spectrum dN/(pT dpT) (arbitrary normalisation) and v2 at the transverse momenta pt, particle mass m."""
    rho0 = max(rho0_for_beta(beta), rho2)                     # keep rho >= 0 everywhere
    R, PH, rho = _source_grid(rho0, rho2)
    spec, v2 = np.empty(len(pt)), np.empty(len(pt))
    for i, p in enumerate(pt):
        mt = np.sqrt(p * p + m * m)
        w = R * _bessel_K1(mt * np.cosh(rho) / T)
        a = p * np.sinh(rho) / T
        s0 = np.sum(w * _bessel_I(0, a))
        spec[i] = mt * s0
        v2[i] = np.sum(w * np.cos(2 * PH) * _bessel_I(2, a)) / s0
    return spec, v2


_PT = np.arange(0.025, 5.0, 0.05)                             # pT grid [GeV/c]


def _species_curves(T, beta, rho2):
    out = {}
    for name, m in SPECIES.items():
        spec, v2 = blastwave(m, _PT, T, beta, rho2)
        dndpt = spec * _PT
        out[name] = dict(spec=spec, v2=v2, dndpt=dndpt / _trapz(dndpt, _PT),
                         mean_pt=_trapz(dndpt * _PT, _PT) / _trapz(dndpt, _PT))
    return out


def radial_flow(beta=0.55, T=0.12, rho2=0.13, ref_beta=None):
    """Blast-wave pions, kaons, protons: (left) pT spectra, (middle) spectra versus mT - m,
    (right) v2(pT).  Optional dotted reference with average velocity ref_beta.  Then a printout."""
    cur = _species_curves(T, beta, rho2)
    ref = _species_curves(T, ref_beta, rho2) if ref_beta is not None else None
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
    for name, m in SPECIES.items():
        c = COLORS[name]
        for d, ls, lab in ((cur, "-", name), (ref, ":", None)):
            if d is None:
                continue
            ax[0].semilogy(_PT, d[name]["dndpt"], ls, color=c, label=lab)
            mtm = np.sqrt(_PT ** 2 + m ** 2) - m
            sel = mtm < 2.0
            ax[1].semilogy(mtm[sel], d[name]["spec"][sel] / d[name]["spec"][0], ls, color=c, label=lab)
            sel = _PT < 2.5
            ax[2].plot(_PT[sel], d[name]["v2"][sel], ls, color=c, label=lab)
    ax[0].set_xlim(0, 3); ax[0].set_ylim(1e-3, 3)
    ax[0].set_xlabel(r"$p_T$ [GeV/c]"); ax[0].set_ylabel(r"$dN/dp_T$  (normalised to 1)"); ax[0].set_title("$p_T$ spectra")
    ax[1].set_xlim(0, 2); ax[1].set_ylim(1e-5, 1.5)
    ax[1].set_xlabel(r"$m_T - m$ [GeV/c$^2$]"); ax[1].set_ylabel(r"$dN/(m_T\,dm_T)$  (= 1 at $m_T=m$)")
    ax[1].set_title("spectra versus transverse kinetic energy")
    ax[2].axhline(0, color="0.7", lw=0.8); ax[2].set_xlim(0, 2.5)
    ax[2].set_xlabel(r"$p_T$ [GeV/c]"); ax[2].set_ylabel(r"$v_2(p_T)$"); ax[2].set_title("elliptic flow")
    for a in ax:
        a.legend(fontsize=10)
    t = rf"$\langle\beta_T\rangle$ = {beta}, T = {T} GeV"
    if ref is not None:
        t += rf"     (dotted: $\langle\beta_T\rangle$ = {ref_beta})"
    fig.suptitle(t)
    plt.tight_layout(); plt.show()

    pts = (0.5, 1.0, 1.5, 2.0)
    print(f"{'':10s}<pT> [GeV/c]   " + "".join(f"v2(pT={p})  " for p in pts))
    for label, d, b in (("this setting", cur, beta), ("reference (dotted)", ref, ref_beta)):
        if d is None:
            continue
        print(f"{label}:  <beta_T> = {b}")
        for name in SPECIES:
            v = np.interp(pts, _PT, d[name]["v2"])
            print(f"  {name:7s}   {d[name]['mean_pt']:.3f}       " + "".join(f"  {x:7.3f}   " for x in v))


# =====================================================================================
#  Ready-made plot used by notebook 2 (students only change the settings)
# =====================================================================================
def explore(v2=0.10, v3=0.05, v4=0.0, mult=MULT, nonflow="none", frac_nf=FRAC_NF, nev=500, nmax=4, seed=1,
            jet_axis=JET_AXIS):
    """Generate events with the given settings and show: one event with its Fourier decomposition,
    the sum over events, the Delta-phi distribution of pairs with Fourier fit and fit result.
    Then print v_n{2}, one harmonic per line."""
    events = make_sample(nev, mult, v2, v3, v4, nonflow, frac_nf, seed=seed, jet_axis=jet_axis)
    fig, ax = plt.subplots(1, 3, figsize=(16, 3.9), gridspec_kw=dict(width_ratios=[1, 1, 1.35]))
    _single(ax[0], events[0], f"one event (N = {events[0].size})", fourier_nmax=nmax)
    _average(ax[1], events, f"sum of {nev} events")
    _dphi(ax[2], events, "pairs in the same event", nmax=nmax, box=True)
    plt.tight_layout(); plt.show()
    print(f"Two-particle cumulants ({nev} events, <M> = {np.mean([e.size for e in events]):.0f}):")
    for n, vin in ((2, v2), (3, v3), (4, v4)):
        v, dv = vn2_err(events, n)
        print(f"   v{n}{{2}} = {v:.4f} +- {dv:.4f}      (SETTINGS: V{n} = {vin})")
    return events
