"""flowlib.py - helper functions for the flow notebook (numpy + matplotlib only).

Students: you are welcome to read this file, but it contains the (lightly encoded) answers
to the "unknown sample" exercises - try the exercises first!
"""
import base64, json
import numpy as np
import matplotlib.pyplot as plt

_RNG = np.random.default_rng()
SPECIES = {"pion": 0.13957, "kaon": 0.49368, "proton": 0.93827}      # masses [GeV]
COLORS = {"pion": "C0", "kaon": "C1", "proton": "C2"}

# =====================================================================================
#  Part 1-3: azimuthal-angle toy events
# =====================================================================================
def sample_phi(n, vn, psi, rng=_RNG):
    """n angles from dN/dphi ~ 1 + 2 sum_n v_n cos(n (phi - Psi_n))   (accept-reject).
    vn, psi: dicts {harmonic n: value}."""
    out = np.empty(0)
    vmax = 1 + 2 * sum(abs(v) for v in vn.values())
    while out.size < n:
        phi = rng.uniform(-np.pi, np.pi, 2 * n + 10)
        w = 1 + 2 * sum(v * np.cos(k * (phi - psi[k])) for k, v in vn.items())
        out = np.concatenate([out, phi[rng.uniform(0, vmax, phi.size) < w]])
    return out[:n]


def toy_event(mult=300, vn=None, nonflow="none", frac_nf=0.15, fluct=0.0, rng=_RNG, poisson=True):
    """One toy event -> array of phi in (-pi, pi].
    mult     : mean number of particles (Poisson fluctuating if poisson=True)
    vn       : flow coefficients {2: v2, 3: v3, 4: v4}; each harmonic gets its own random plane Psi_n
    nonflow  : 'none' | 'pairs' (close-by pairs, like resonance decays) | 'dijet' (clusters, back-to-back)
    frac_nf  : fraction of the particles that belong to non-flow clusters
    fluct    : relative event-by-event fluctuation of v_n (0 = every event has exactly v_n)"""
    M = rng.poisson(mult) if poisson else int(mult)
    n_nf = int(round(frac_nf * M)) if nonflow != "none" else 0
    n_bulk = M - n_nf
    vn = {k: v for k, v in (vn or {}).items() if v != 0}
    if vn:
        if fluct > 0:
            vn = {k: max(0.0, v * (1 + fluct * rng.normal())) for k, v in vn.items()}
        psi = {k: rng.uniform(-np.pi, np.pi) for k in vn}
        phi = sample_phi(n_bulk, vn, psi, rng)
    else:
        phi = rng.uniform(-np.pi, np.pi, n_bulk)
    if nonflow == "pairs":                       # pairs separated by ~0.3 rad
        a = rng.uniform(-np.pi, np.pi, n_nf // 2)
        phi = np.concatenate([phi, a, a + rng.normal(0, 0.3, a.size)])
    elif nonflow == "dijet":                     # ~10 particles per dijet: 5 near side, 5 away side
        njet = rng.poisson(n_nf / 10)
        p0 = rng.uniform(-np.pi, np.pi, njet)
        near = (p0[:, None] + rng.normal(0, 0.3, (njet, 5))).ravel()
        away = (p0[:, None] + np.pi + rng.normal(0, 0.4, (njet, 5))).ravel()
        phi = np.concatenate([phi, near, away])
    return np.angle(np.exp(1j * phi))


def make_sample(nev=3000, mult=300, v2=0.0, v3=0.0, v4=0.0, nonflow="none", frac_nf=0.15,
                fluct=0.0, seed=None):
    """A list of nev toy events."""
    rng = np.random.default_rng(seed) if seed is not None else _RNG
    vn = {2: v2, 3: v3, 4: v4}
    return [toy_event(mult, vn, nonflow, frac_nf, fluct, rng) for _ in range(nev)]


# ------------------------------------------------------------------ observables
def qvec(phi, n):
    """Flow vector  Q_n = sum_j exp(i n phi_j)."""
    return np.sum(np.exp(1j * n * phi))


def vn_obs(events, n=2):
    """Naive 'observed' v_n = < |Q_n| / M >.  NOT unbiased: even for isotropic events it is > 0 (~ 1/sqrt(M))."""
    return np.mean([abs(qvec(e, n)) / e.size for e in events])


def vn_2pc(events, n=2):
    """v_n{2} from the 2-particle cumulant  <<cos n(phi1-phi2)>>  (all pairs, Q-vector method).
    Returns nan if the cumulant is negative (can only happen by statistical noise or anti-correlation)."""
    num = sum(abs(qvec(e, n)) ** 2 - e.size for e in events)
    den = sum(e.size * (e.size - 1) for e in events)
    c2 = num / den
    return np.sqrt(c2) if c2 > 0 else np.nan


def vn_4pc(events, n=2):
    """v_n{4} from the 4-particle cumulant c_n{4} = <4> - 2 <2>^2 (Borghini, Dinh, Ollitrault).
    Returns nan when -c_n{4} < 0.  Strongly suppresses non-flow, but the 4th root amplifies noise."""
    s2 = s4 = w2 = w4 = 0.0
    for e in events:
        M = e.size
        if M < 4:
            continue
        Qn, Q2n = qvec(e, n), qvec(e, 2 * n)
        two = abs(Qn) ** 2 - M
        four = (abs(Qn) ** 4 + abs(Q2n) ** 2 - 2 * (Q2n * np.conj(Qn) ** 2).real
                - 4 * (M - 2) * abs(Qn) ** 2 + 2 * M * (M - 3))
        s2 += two; w2 += M * (M - 1)
        s4 += four; w4 += M * (M - 1) * (M - 2) * (M - 3)
    c4 = s4 / w4 - 2 * (s2 / w2) ** 2
    return (-c4) ** 0.25 if c4 < 0 else np.nan


def _fmt(x):
    return "   n/a  " if not np.isfinite(x) else f"{x:8.4f}"


def summary(events, name="", harmonics=(2, 3), show_mult=True):
    """Print the standard table: <M>, naive v_n, v_n{2}, v_n{4}."""
    head = f"--- {name} ---" if name else "---"
    print(head + (f"   <M> = {np.mean([e.size for e in events]):.0f}, {len(events)} events" if show_mult else ""))
    print("       naive <|Qn|/M>    vn{2}     vn{4}")
    for n in harmonics:
        print(f"  n={n}   {_fmt(vn_obs(events, n))}      {_fmt(vn_2pc(events, n))}  {_fmt(vn_4pc(events, n))}")
    print("  (n/a = cumulant is negative, i.e. consistent with zero)")


# -------------------------------------------------------------- delta-phi, Fourier fit
def dphi_counts(events, nphi=180):
    """Pair counts vs Delta phi, event by event, using all events and all pairs.
    Each event's phi histogram h (nphi bins) is auto-correlated (via FFT): the number of ordered pairs
    with lag k is  sum_i h_i h_{i+k}  (self-pairs removed).  Returns an array (nev, nphi), lag order -pi..pi."""
    H = np.stack([np.histogram(e, nphi, range=(-np.pi, np.pi))[0] for e in events]).astype(float)
    C = np.fft.irfft(np.abs(np.fft.rfft(H, axis=1)) ** 2, n=nphi, axis=1)
    C[:, 0] -= H.sum(axis=1)
    k = np.arange(nphi); k = np.where(k >= nphi // 2, k - nphi, k)
    order = np.argsort(k)
    return C[:, order], k[order] * 2 * np.pi / nphi


def dphi_hist(events, nphi=180):
    """Histogram of Delta phi = phi_i - phi_j over all pairs i != j in the same event, all events."""
    C, centers = dphi_counts(events, nphi)
    return centers, C.sum(axis=0)


def fit_dphi(centers, counts, nmax=6):
    """Least-squares Fourier fit  counts = A [1 + 2 sum_n V_n cos(n dphi)].
    Returns V (index n-1 -> V_n), the pair-counting error of V (an UNDERESTIMATE of the true
    uncertainty, since pairs are correlated), and A.  For pure flow  V_n = v_n^2."""
    X = np.column_stack([np.ones_like(centers)] + [2 * np.cos(n * centers) for n in range(1, nmax + 1)])
    w = 1 / np.sqrt(np.maximum(counts, 1))
    cov = np.linalg.inv((X * w[:, None] ** 2).T @ X)
    c = cov @ (X * w[:, None] ** 2).T @ counts
    return c[1:] / c[0], np.sqrt(np.diag(cov))[1:] / c[0], c[0]


def fit_dphi_events(events, nmax=6, nsub=10, nphi=180):
    """Fourier fit of the Delta-phi distribution with a realistic error: the events are split into
    nsub sub-samples, the error is the spread of the fitted V_n between them divided by sqrt(nsub)."""
    C, centers = dphi_counts(events, nphi)
    V, _, A = fit_dphi(centers, C.sum(axis=0), nmax)
    parts = np.array_split(np.arange(len(events)), nsub)
    Vs = np.array([fit_dphi(centers, C[p].sum(axis=0), nmax)[0] for p in parts])
    return V, Vs.std(axis=0, ddof=1) / np.sqrt(nsub), A, centers, C.sum(axis=0)


def fourier_curve(x, Vs, A=1.0):
    """A * (1 + 2 sum V_n cos(n x))   for Vs = [V_1, V_2, ...]"""
    return A * (1 + 2 * sum(V * np.cos((n + 1) * x) for n, V in enumerate(Vs)))


def event_fourier(phi, nmax=4):
    """Fourier coefficients of one event: returns list of (v_n^obs, Psi_n^obs) from the Q-vectors."""
    return [(abs(qvec(phi, n)) / phi.size, np.angle(qvec(phi, n)) / n) for n in range(1, nmax + 1)]


# ----------------------------------------------------------------------- plotting
def plot_sample(events, name="", nsingle=3, nbins=24):
    """Single-event phi distributions (with Q-vector Fourier curve) and the average over all events."""
    fig, ax = plt.subplots(1, nsingle + 1, figsize=(4 * (nsingle + 1), 3.2))
    x = np.linspace(-np.pi, np.pi, 300)
    for k in range(nsingle):
        phi = events[k]; N = phi.size
        ax[k].hist(phi, nbins, range=(-np.pi, np.pi), histtype="step", lw=1.5)
        co = event_fourier(phi, 4)
        ax[k].plot(x, N / nbins * (1 + 2 * sum(v * np.cos((n + 1) * (x - p)) for n, (v, p) in enumerate(co))),
                   "k--", lw=1, label="Fourier (n<=4)")
        ax[k].set_title(f"{name} event {k} (N={N})", fontsize=9); ax[k].set_xlabel(r"$\varphi$")
    ax[0].legend(fontsize=7)
    ax[-1].hist(np.concatenate(events), nbins, range=(-np.pi, np.pi), histtype="step", lw=1.5, color="C3")
    ax[-1].set_ylim(0); ax[-1].set_title(f"{name}: sum of {len(events)} events", fontsize=9)
    ax[-1].set_xlabel(r"$\varphi$")
    plt.tight_layout(); plt.show()


def plot_dphi(events, name="", nmax=4, ax=None):
    """Pair distribution in Delta phi with Fourier fit; returns fitted V_n and its error."""
    V, dV, A, c, h = fit_dphi_events(events, nmax)
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(4.5, 3.2))
    mean = h.mean()
    ax.plot(c, h / mean, "o", ms=2.5, label="pairs")
    ax.plot(c, fourier_curve(c, V, A) / mean, "r-", lw=1.2, label=f"Fourier fit n<={nmax}")
    m = max(1.3 * np.max(np.abs(h / mean - 1)), 0.002)
    ax.set_ylim(1 - m, 1 + m)                       # zoomed: the correlation is a % effect on top of a flat background
    ax.set_xlabel(r"$\Delta\varphi$"); ax.set_ylabel("pairs / mean (zoomed)", fontsize=8)
    ax.set_title(name, fontsize=9); ax.legend(fontsize=7)
    if own:
        plt.tight_layout(); plt.show()
    return V, dV


# =====================================================================================
#  Unknown samples (Parts 1 and 3)
# =====================================================================================
def _enc(d):  return base64.b64encode(json.dumps(d).encode()).decode()
def _dec(s):  return json.loads(base64.b64decode(s).decode())

_PART1_SOL = "eyJBIjogImZsb3crZGlqZXQiLCAiQiI6ICJpc290cm9waWMiLCAiQyI6ICJmbG93IiwgIkQiOiAiaXNvdHJvcGljK2RpamV0In0="
_PART3_SOL = "eyJYIjogInBlcmlwaGVyYWwgKDYwLTcwJSkiLCAiWSI6ICJjZW50cmFsICgwLTUlKSIsICJaIjogIm1pZC1jZW50cmFsICgzMC00MCUpIn0="

_P1_CONFIG = {   # label -> kwargs for make_sample
    "isotropic":        dict(),
    "isotropic+dijet":  dict(nonflow="dijet", frac_nf=0.20),
    "flow":             dict(v2=0.06),
    "flow+dijet":       dict(v2=0.06, nonflow="dijet", frac_nf=0.20),
}


def unknown_samples_part1(nev=4000, mult=300):
    """Four samples named A-D (assignment hidden)."""
    sol = _dec(_PART1_SOL)
    return {k: make_sample(nev, mult, seed=100 + i, **_P1_CONFIG[v]) for i, (k, v) in enumerate(sol.items())}


def unknown_samples_part3(nev=4000):
    """Three Pb-Pb-like samples X, Y, Z of different centrality (assignment hidden)."""
    cfg = {"peripheral (60-70%)":  dict(mult=80,  v2=0.04, v3=0.010, nonflow="dijet", frac_nf=0.06),
           "central (0-5%)":       dict(mult=700, v2=0.030, v3=0.026, v4=0.01),
           "mid-central (30-40%)": dict(mult=300, v2=0.090, v3=0.030, v4=0.015)}
    sol = _dec(_PART3_SOL)
    return {k: make_sample(nev, seed=200 + i, **cfg[v]) for i, (k, v) in enumerate(sol.items())}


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
        print("\n  Input: flow = v2 of 0.06; dijet = 20% of particles in 5+5 clusters")


# =====================================================================================
#  Part 4: pions, kaons, protons - spectra, v2(pT) and radial flow
# =====================================================================================
def v2_of_pt(pt, v2max=0.20, pt_sat=2.0):
    """The elliptic-flow strength 'baked in' before any radial boost: linear rise, saturating at pt_sat."""
    return v2max * np.minimum(pt, pt_sat) / pt_sat


def flow_shift(phi, pt, psi, v2fun):
    """Shift azimuthal angles so that uniform phi -> 1 + 2 v2(pT) cos 2(phi - Psi). (Newton iteration)"""
    v2 = v2fun(pt)
    new = phi.copy()
    for _ in range(8):
        f = new + v2 * np.sin(2 * (new - psi)) - phi
        new -= f / (1 + 2 * v2 * np.cos(2 * (new - psi)))
    return np.angle(np.exp(1j * new))


def thermal_pt(m, T, n, rng):
    """pT of n particles from a static thermal (Boltzmann) source at midrapidity (|y|<0.5), temperature T."""
    p = np.linspace(0, 12 * T + 5 * m, 20000)
    cdf = np.cumsum(p ** 2 * np.exp(-np.sqrt(p ** 2 + m ** 2) / T)); cdf /= cdf[-1]
    pm = np.interp(rng.uniform(0, 1, n), cdf, p)
    ct = rng.uniform(-1, 1, n); s = np.sqrt(1 - ct ** 2)
    pt, pz = pm * s, pm * ct
    y = np.arcsinh(pz / np.sqrt(pt ** 2 + m ** 2))
    return pt[np.abs(y) < 0.5]


def make_particles(n=2_000_000, T=0.15, rho0=0.0, v2max=0.20, pt_sat=2.0, seed=1):
    """Pions, kaons, protons.  Steps:
       1. thermal emission at temperature T (spectra differ only by mass)
       2. elliptic flow: azimuth shifted according to v2(pT_thermal) - the SAME function for all species
          (reaction plane Psi = 0 is known in this toy)
       3. radial flow: each particle gets a transverse boost, rapidity-collinear approximation
          pT -> gamma (pT + beta mT), beta = tanh(rho), rho = rho0 * sqrt(u), u uniform in [0,1]
          (average over a disc-shaped source).  phi is kept.
    Returns {species: (pT, phi)}."""
    rng = np.random.default_rng(seed)
    out = {}
    for name, m in SPECIES.items():
        pt = thermal_pt(m, T, n, rng)
        phi = flow_shift(rng.uniform(-np.pi, np.pi, pt.size), pt, 0.0, lambda p: v2_of_pt(p, v2max, pt_sat))
        if rho0 > 0:
            beta = np.tanh(rho0 * np.sqrt(rng.uniform(0, 1, pt.size)))
            gam = 1 / np.sqrt(1 - beta ** 2)
            pt = gam * (pt + beta * np.sqrt(pt ** 2 + m ** 2))
        out[name] = (pt, phi)
    return out


def v2_in_bins(pt, phi, edges):
    """<cos 2 phi> (Psi=0) in pT intervals; returns v2 and its statistical error."""
    idx = np.digitize(pt, edges) - 1
    v, e = [], []
    for i in range(len(edges) - 1):
        c = np.cos(2 * phi[idx == i])
        v.append(c.mean() if c.size > 1 else np.nan)
        e.append(c.std() / np.sqrt(c.size) if c.size > 1 else np.nan)
    return np.array(v), np.array(e)


def blastwave_particles(n=400_000, T=0.15, rho0=0.8, rho2=0.15, seed=2):
    """Cross-check with a real (simplified) blast wave: thermal emission from a disc with transverse
    flow rapidity rho(r, phi_s) = (r/R) [rho0 + rho2 cos 2 phi_s], boosted along the radial direction.
    No Cooper-Frye flux factor, no resonance decays.  Returns {species: (pT, phi)}."""
    rng = np.random.default_rng(seed)
    out = {}
    for name, m in SPECIES.items():
        r = np.sqrt(rng.uniform(0, 1, n)); phis = rng.uniform(-np.pi, np.pi, n)
        beta = np.tanh(r * (rho0 + rho2 * np.cos(2 * phis))); gam = 1 / np.sqrt(1 - beta ** 2)
        p = np.linspace(0, 12 * T + 5 * m, 20000)
        cdf = np.cumsum(p ** 2 * np.exp(-np.sqrt(p ** 2 + m ** 2) / T)); cdf /= cdf[-1]
        pm = np.interp(rng.uniform(0, 1, n), cdf, p)
        ct = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); s = np.sqrt(1 - ct ** 2)
        px, py, pz = pm * s * np.cos(ph), pm * s * np.sin(ph), pm * ct
        E = np.sqrt(px ** 2 + py ** 2 + pz ** 2 + m ** 2)
        bx, by = beta * np.cos(phis), beta * np.sin(phis)
        bp = bx * px + by * py
        c = (gam - 1) * bp / (beta ** 2 + 1e-30) + gam * E
        pxl, pyl, El = px + c * bx, py + c * by, gam * (E + bp)
        y = 0.5 * np.log((El + pz) / (El - pz)); sel = np.abs(y) < 0.5
        out[name] = (np.hypot(pxl, pyl)[sel], np.arctan2(pyl, pxl)[sel])
    return out


# =====================================================================================
#  Ready-made plots used by notebooks 2 and 4 (students only change the settings)
# =====================================================================================
def explore(v2=0.10, v3=0.05, v4=0.0, mult=1000, nonflow="none", frac_nf=0.15, fluct=0.0,
            nev=1000, nmax=4, seed=1):
    """Generate events with the given settings and plot: one event + Fourier decomposition, the average over
    events, the Delta-phi distribution of pairs with a Fourier fit, and fitted V_n vs input v_n^2."""
    events = make_sample(nev, mult, v2, v3, v4, nonflow, frac_nf, fluct, seed=seed)
    fig, ax = plt.subplots(1, 4, figsize=(17, 3.5))
    x = np.linspace(-np.pi, np.pi, 300)

    phi = events[0]; N = phi.size
    ax[0].hist(phi, 24, range=(-np.pi, np.pi), histtype="step", lw=1.5)
    co = event_fourier(phi, nmax)
    ax[0].plot(x, N / 24 * (1 + 2 * sum(v * np.cos((n + 1) * (x - p)) for n, (v, p) in enumerate(co))), "k--", lw=1)
    ax[0].set_title(f"one event (N={N})", fontsize=9); ax[0].set_xlabel(r"$\varphi$")

    ax[1].hist(np.concatenate(events), 24, range=(-np.pi, np.pi), histtype="step", lw=1.5, color="C3")
    ax[1].set_ylim(0); ax[1].set_title(f"sum of {nev} events", fontsize=9); ax[1].set_xlabel(r"$\varphi$")

    V, dV = plot_dphi(events, "pairs", nmax=nmax, ax=ax[2])

    vin = np.array([0, v2, v3, v4, 0, 0][:nmax]) ** 2
    ns = np.arange(1, nmax + 1)
    ax[3].bar(ns - 0.2, vin, 0.4, label=r"input $v_n^2$")
    ax[3].bar(ns + 0.2, V[:nmax], 0.4, yerr=dV[:nmax], label=r"fit $V_{n\Delta}$")
    ax[3].set_xticks(ns); ax[3].set_xlabel("n"); ax[3].legend(fontsize=8)
    plt.tight_layout(); plt.show()

    print(" n   input v_n   input v_n^2   fitted V_n(Dphi)      sqrt(V_n) = v_n{2}")
    for n in ns:
        vi = [0, v2, v3, v4][n - 1] if n <= 4 else 0
        s = f"{np.sqrt(V[n - 1]):.4f}" if V[n - 1] > 0 else "  n/a "
        print(f" {n}    {vi:6.3f}     {vi ** 2:9.5f}     {V[n - 1]:9.5f} +- {dV[n - 1]:.5f}      {s}")
    return events


PT_EDGES = np.array([0.2, 0.5, 1.0, 1.5, 2.0])          # pT intervals for the integrated v2
_FINE = np.linspace(0.0, 2.0, 21)                       # bins for spectra
_FINE_V = np.linspace(0.2, 2.0, 19)                     # bins for v2(pT)


def study(P, P_ref=None, title=""):
    """Spectra, v2(pT) and v2 integrated in pT intervals for P = {species: (pT, phi)}.
    P_ref (dotted lines) is an optional reference, e.g. the same particles without radial flow."""
    mid, mid_v = 0.5 * (_FINE[1:] + _FINE[:-1]), 0.5 * (_FINE_V[1:] + _FINE_V[:-1])
    fig, ax = plt.subplots(1, 3, figsize=(16, 3.8))
    for name, (pt, phi) in P.items():
        c = COLORS[name]
        h, _ = np.histogram(pt, _FINE, density=True)
        ax[0].semilogy(mid, h, "-", color=c, label=name)
        v, e = v2_in_bins(pt, phi, _FINE_V)
        ax[1].errorbar(mid_v, v, e, fmt="o-", ms=3, color=c, label=name)
        if P_ref is not None:
            pt0, phi0 = P_ref[name]
            ax[0].semilogy(mid, np.histogram(pt0, _FINE, density=True)[0], ":", color=c)
            ax[1].plot(mid_v, v2_in_bins(pt0, phi0, _FINE_V)[0], ":", color=c)
    ax[0].set_xlabel(r"$p_T$ [GeV/c]"); ax[0].set_ylabel(r"normalised $dN/dp_T$"); ax[0].legend()
    ax[1].set_xlabel(r"$p_T$ [GeV/c]"); ax[1].set_ylabel(r"$v_2(p_T)$"); ax[1].legend()
    w = 0.25
    for k, (name, (pt, phi)) in enumerate(P.items()):
        v, e = v2_in_bins(pt, phi, PT_EDGES)
        ax[2].bar(np.arange(4) + (k - 1) * w, v, w, yerr=e, color=COLORS[name], label=name)
    ax[2].set_xticks(range(4)); ax[2].set_xticklabels([f"{a}-{b}" for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:])])
    ax[2].set_xlabel(r"$p_T$ interval [GeV/c]"); ax[2].set_ylabel(r"$v_2$ integrated in interval")
    if title:
        fig.suptitle(title)
    plt.tight_layout(); plt.show()

    print(f"{'':8s} <pT>   |" + "".join(f" v2 {a}-{b}  " for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:])))
    for label, Q in (("this setting", P), ("reference (dotted)", P_ref)):
        if Q is None:
            continue
        print(label)
        for name, (pt, phi) in Q.items():
            v, _ = v2_in_bins(pt, phi, PT_EDGES)
            print(f"  {name:7s} {pt.mean():.3f}  |" + "".join(f"   {x:6.3f}   " for x in v))
