"""Scalar AR(8) source with a real IIR all-pass phase splitter, EM and RTS smoother.

At the decimated sample rate the fixed parallel all-pass branches approximate a
90-degree phase split over 10--30 Hz. The smoother jointly infers the source and
filter states from a and b. EM estimates AR(8), q, cI, cQ, Ra and Rb.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import linalg, signal
from scipy.special import gammaln
from threadpoolctl import threadpool_limits

from test_IDcommonSig import CSV_FILE, FS, SIGNAL_COLUMN, preprocess


AR_ORDER = 8
DECIMATE = 10  # 137.5 Hz model rate gives about 4.6 samples per 30 Hz cycle.
MAX_ITER = 250
MAP_TOL_PER_SAMPLE = 1e-6
NOISE_PRIOR_MODE_FRACTION = 0.25
NOISE_PRIOR_EFFECTIVE_N_FRACTION = 0.50
PHASE_PASSBAND = (10.0, 30.0)

# Three real first-order all-pass sections in each branch, fitted to a 90-degree
# relative phase over 10--30 Hz at Fs/DECIMATE = 137.5 Hz. The model stays real.
AP_I = np.array([-0.2599607587, -0.7070314555, 0.5687671591])
AP_Q = np.array([-0.5030051278, 0.0614020990, -0.8987735570])


def cascade_allpass(coeff: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return numerator/denominator for cascaded (a+z^-1)/(1+a*z^-1)."""
    b = np.array([1.0]); a = np.array([1.0])
    for alpha in coeff:
        b = np.convolve(b, [alpha, 1.0])
        a = np.convolve(a, [1.0, alpha])
    return b, a


def phase_splitter() -> dict:
    bi, ai = cascade_allpass(AP_I)
    bq, aq = cascade_allpass(AP_Q)
    Ai, Bi, Ci, Di = signal.tf2ss(bi, ai)
    Aq, Bq, Cq, Dq = signal.tf2ss(bq, aq)
    return {"Ai": Ai, "Bi": Bi[:, 0], "Ci": Ci[0], "Di": float(Di[0, 0]),
            "Aq": Aq, "Bq": Bq[:, 0], "Cq": Cq[0], "Dq": float(Dq[0, 0]),
            "bi": bi, "ai": ai, "bq": bq, "aq": aq}


def model_matrices(phi: np.ndarray, filt: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build augmented transition, unit-q injection, and branch output rows."""
    ni, nq = filt["Ai"].shape[0], filt["Aq"].shape[0]
    d = AR_ORDER + ni + nq
    F = np.zeros((d, d))
    F[0, :AR_ORDER] = phi
    F[1:AR_ORDER, :AR_ORDER-1] = np.eye(AR_ORDER-1)
    ii = AR_ORDER
    iq = ii + ni
    F[ii:ii+ni, ii:ii+ni] = filt["Ai"]
    F[ii:ii+ni, 0] = filt["Bi"]
    F[iq:iq+nq, iq:iq+nq] = filt["Aq"]
    F[iq:iq+nq, 0] = filt["Bq"]
    G = np.zeros(d); G[0] = 1.0
    hI = np.zeros(d); hI[0] = filt["Di"]; hI[ii:ii+ni] = filt["Ci"]
    hQ = np.zeros(d); hQ[0] = filt["Dq"]; hQ[iq:iq+nq] = filt["Cq"]
    return F, G, hI, hQ


def stationary_cov(F: np.ndarray, G: np.ndarray, q: float) -> np.ndarray:
    P = linalg.solve_discrete_lyapunov(F, q * np.outer(G, G))
    return (P + P.T) * 0.5 + np.eye(len(P)) * 1e-10


def kalman_smooth(y: np.ndarray, phi: np.ndarray, q: float, cI: float,
                  cQ: float, Ra: float, Rb: float, filt: dict) -> dict:
    F, G, hI, hQ = model_matrices(phi, filt)
    Qproc = q * np.outer(G, G)
    H = np.vstack([hI, cI * hI + cQ * hQ])
    R = np.diag([Ra, Rb])
    n, d = y.shape[0], F.shape[0]
    P = stationary_cov(F, G, q)
    m = np.zeros(d)
    mp = np.zeros((n, d)); Pp = np.zeros((n, d, d))
    mf = np.zeros((n, d)); Pf = np.zeros((n, d, d))
    ll = 0.0
    for k in range(n):
        if k:
            m = F @ m
            P = F @ P @ F.T + Qproc
        mp[k], Pp[k] = m, P
        v = y[k] - H @ m
        S = H @ P @ H.T + R
        sign, logdet = np.linalg.slogdet(S)
        if sign <= 0 or not np.isfinite(logdet):
            return {"loglike": -np.inf}
        ll += -0.5 * (2*np.log(2*np.pi) + logdet + v @ np.linalg.solve(S, v))
        K = np.linalg.solve(S, H @ P).T
        m = m + K @ v
        IKH = np.eye(d) - K @ H
        P = IKH @ P @ IKH.T + K @ R @ K.T
        P = (P + P.T) * 0.5
        mf[k], Pf[k] = m, P
    # The augmented process has rank-one innovations; its state covariance is
    # ill-conditioned. Batched eigendecomposition supplies rank-aware inverses
    # without a slow per-sample pseudoinverse loop.
    Pnext = (Pp[1:] + Pp[1:].transpose(0, 2, 1)) * 0.5
    eigval, eigvec = np.linalg.eigh(Pnext)
    cutoff = np.maximum(eigval[:, -1:] * 1e-11, 1e-14)
    invval = np.where(eigval > cutoff, 1.0 / np.maximum(eigval, 1e-300), 0.0)
    Pinv = (eigvec * invval[:, None, :]) @ eigvec.transpose(0, 2, 1)
    J = np.einsum("nij,jk,nkl->nil", Pf[:-1], F.T, Pinv, optimize=True)
    ms, Ps = mf.copy(), Pf.copy()
    for k in range(n-2, -1, -1):
        ms[k] += J[k] @ (ms[k+1] - mp[k+1])
        Ps[k] += J[k] @ (Ps[k+1] - Pp[k+1]) @ J[k].T
        Ps[k] = (Ps[k] + Ps[k].T) * 0.5
    cross = np.array([Ps[k+1] @ J[k].T for k in range(n-1)])
    return {"loglike": float(ll), "mean": ms, "cov": Ps, "cross": cross,
            "F": F, "G": G, "hI": hI, "hQ": hQ}


def stable_phi(phi: np.ndarray, previous: np.ndarray) -> np.ndarray:
    def radius(v):
        F = np.zeros((AR_ORDER, AR_ORDER)); F[0] = v
        F[1:, :-1] = np.eye(AR_ORDER-1)
        return np.max(np.abs(np.linalg.eigvals(F)))
    if radius(phi) < 0.995:
        return phi
    for frac in (0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125):
        trial = previous + frac * (phi - previous)
        if radius(trial) < 0.995:
            return trial
    return previous.copy()


def inverse_gamma_logpdf(value: float, shape: float, scale: float) -> float:
    """Log density for an inverse-gamma(shape, scale) variance prior."""
    return float(shape*np.log(scale) - gammaln(shape) -
                 (shape+1)*np.log(value) - scale/value)


def fit_em(a: np.ndarray, b: np.ndarray, filt: dict) -> dict:
    a = np.asarray(a, float) - np.mean(a)
    b = np.asarray(b, float) - np.mean(b)
    y = np.column_stack([a, b]); n = len(y)
    # Each prior is scaled to its own channel variance. Parameterize the
    # inverse-gamma by its mode R0 and effective prior sample count nu:
    # alpha=nu/2-1 and beta=nu*R0/2.
    prior_n = NOISE_PRIOR_EFFECTIVE_N_FRACTION * n
    prior_mode_a = NOISE_PRIOR_MODE_FRACTION * np.var(a)
    prior_mode_b = NOISE_PRIOR_MODE_FRACTION * np.var(b)
    prior_shape = prior_n/2 - 1
    prior_scale_a = prior_n*prior_mode_a/2
    prior_scale_b = prior_n*prior_mode_b/2

    def log_prior(Ra: float, Rb: float) -> float:
        return (inverse_gamma_logpdf(Ra, prior_shape, prior_scale_a) +
                inverse_gamma_logpdf(Rb, prior_shape, prior_scale_b))

    phi = np.linalg.lstsq(np.column_stack([a[AR_ORDER-j-1:n-j-1] for j in range(AR_ORDER)]),
                          a[AR_ORDER:], rcond=None)[0]
    phi = stable_phi(phi, np.zeros_like(phi))
    q = max(np.var(a) * 0.02, 1e-10)
    cI, cQ = 1.0, 0.0
    Ra, Rb = max(np.var(a)*0.25, 1e-10), max(np.var(b)*0.5, 1e-10)
    floor = max(np.var(a), np.var(b), 1e-12) * 1e-9
    history = []; ll_history = []; converged = False; delta = np.inf
    for iteration in range(1, MAX_ITER+1):
        sm = kalman_smooth(y, phi, q, cI, cQ, Ra, Rb, filt)
        if not np.isfinite(sm["loglike"]):
            break
        ll_history.append(sm["loglike"])
        history.append(sm["loglike"] + log_prior(Ra, Rb))
        m, V, cross = sm["mean"], sm["cov"], sm["cross"]
        # AR(8) regression sufficient statistics from smoothed source-state moments.
        V0 = V[:-1, :AR_ORDER, :AR_ORDER]
        prev = m[:-1, :AR_ORDER]
        Svv = np.sum(V0 + np.einsum("ni,nj->nij", prev, prev), axis=0)
        E_xv = cross[:, 0, :AR_ORDER] + m[1:, 0, None] * prev
        Sxv = np.sum(E_xv, axis=0)
        phi_new = np.linalg.solve(Svv + floor*np.eye(AR_ORDER), Sxv)
        phi_new = stable_phi(phi_new, phi)
        Exx = np.sum(V[1:, 0, 0] + m[1:, 0]**2)
        q_new = (Exx - 2*phi_new@Sxv + phi_new@Svv@phi_new) / max(n-1, 1)
        q_new = max(float(q_new), floor)

        hI, hQ = sm["hI"], sm["hQ"]
        muI, muQ = m @ hI, m @ hQ
        varI = np.einsum("i,nij,j->n", hI, V, hI)
        varQ = np.einsum("i,nij,j->n", hQ, V, hQ)
        covIQ = np.einsum("i,nij,j->n", hI, V, hQ)
        cmat = np.array([[np.sum(muI**2 + varI), np.sum(muI*muQ + covIQ)],
                         [np.sum(muI*muQ + covIQ), np.sum(muQ**2 + varQ)]])
        cy = np.array([np.sum(b*muI), np.sum(b*muQ)])
        c_new = np.linalg.solve(cmat + floor*np.eye(2), cy)
        bmean = c_new[0]*muI + c_new[1]*muQ
        bvar = c_new[0]**2*varI + c_new[1]**2*varQ + 2*c_new[0]*c_new[1]*covIQ
        # Posterior-mode variance updates from the expected residual sums of
        # squares plus inverse-gamma pseudo-observations.
        sse_a = float(np.sum((a-muI)**2 + varI))
        sse_b = float(np.sum((b-bmean)**2 + bvar))
        Ra_new = max((sse_a + prior_n*prior_mode_a)/(n+prior_n), floor)
        Rb_new = max((sse_b + prior_n*prior_mode_b)/(n+prior_n), floor)
        delta = abs(history[-1] - history[-2])/n if len(history) > 1 else np.inf
        phi, q, cI, cQ, Ra, Rb = phi_new, q_new, float(c_new[0]), float(c_new[1]), Ra_new, Rb_new
        if delta < MAP_TOL_PER_SAMPLE:
            converged = True
            break
    sm = kalman_smooth(y, phi, q, cI, cQ, Ra, Rb, filt)
    if "mean" not in sm:
        raise RuntimeError("Kalman smoother failed to produce a valid result")
    ll_history.append(sm["loglike"])
    history.append(sm["loglike"] + log_prior(Ra, Rb))
    return {**sm, "phi": phi, "q": q, "cI": cI, "cQ": cQ, "Ra": Ra, "Rb": Rb,
            "iterations": iteration, "converged": converged, "delta": delta,
            "history": np.asarray(history), "loglike_history": np.asarray(ll_history),
            "prior_mode_a": prior_mode_a, "prior_mode_b": prior_mode_b,
            "prior_effective_n": prior_n}


def main() -> None:
    frame = pd.read_csv(CSV_FILE)
    raw = pd.to_numeric(frame[SIGNAL_COLUMN], errors="coerce").to_numpy()
    a, b = preprocess(raw)
    a = signal.decimate(a, DECIMATE, ftype="fir", zero_phase=True)
    b = signal.decimate(b, DECIMATE, ftype="fir", zero_phase=True)
    fsd = FS / DECIMATE
    filt = phase_splitter()
    fit = fit_em(a, b, filt)
    m, P = fit["mean"], fit["cov"]
    I, Q = m @ fit["hI"], m @ fit["hQ"]
    bfit = fit["cI"]*I + fit["cQ"]*Q
    sdI = np.sqrt(np.maximum(np.einsum("i,nij,j->n", fit["hI"], P, fit["hI"]), 0))
    sdQ = np.sqrt(np.maximum(np.einsum("i,nij,j->n", fit["hQ"], P, fit["hQ"]), 0))
    sdu = np.sqrt(np.maximum(P[:, 0, 0], 0))
    f, Hi = signal.freqz(filt["bi"], filt["ai"], worN=4096, fs=fsd)
    _, Hq = signal.freqz(filt["bq"], filt["aq"], worN=4096, fs=fsd)
    band = (f >= PHASE_PASSBAND[0]) & (f <= PHASE_PASSBAND[1])
    phase_error = np.angle(Hq[band] / Hi[band]) + np.pi/2
    phase_error = np.angle(np.exp(1j*phase_error))
    print(f"Data rows={len(frame):,}, Fs={FS:g} Hz; model Fs={fsd:g} Hz after decimation x{DECIMATE}.")
    print("Model: scalar real AR(8) source; fixed real parallel IIR all-pass splitter; a=I+noise, b=cI*I+cQ*Q+noise.")
    print("Preprocessing: a=10--30 Hz; b=140--160 Hz -> Hilbert envelope -> 10--30 Hz.")
    print(f"Phase split 10--30 Hz: RMS error from -90 deg={np.rad2deg(np.sqrt(np.mean(phase_error**2))):.3f} deg; max={np.rad2deg(np.max(np.abs(phase_error))):.3f} deg.")
    print("Noise priors: inverse-gamma, mode=25% of each channel variance, effective prior sample size=50% of record.")
    print(f"  prior modes: Ra={fit['prior_mode_a']:.6g}, Rb={fit['prior_mode_b']:.6g}; effective N={fit['prior_effective_n']:.0f}")
    print(f"MAP-EM iterations={fit['iterations']}, converged={fit['converged']}, |d log-posterior|/N={fit['delta']:.4g}")
    print(f"AR coefficients (lag 1..8): {np.array2string(fit['phi'], precision=5)}")
    print(f"q={fit['q']:.6g}; cI={fit['cI']:.6g}; cQ={fit['cQ']:.6g}; Ra={fit['Ra']:.6g} ({fit['Ra']/np.var(a):.3f} Var(a)); Rb={fit['Rb']:.6g} ({fit['Rb']/np.var(b):.3f} Var(b))")
    print(f"Reconstruction correlations: a vs I={np.corrcoef(a, I)[0,1]:.4f}; b vs fitted b={np.corrcoef(b, bfit)[0,1]:.4f}")
    if not fit["converged"]:
        print("WARNING: EM stopping criterion was not met within the iteration limit; treat estimates as provisional.")
    t = np.arange(len(I))/fsd
    out = Path(__file__).with_name("test_IDcommonSig_kalman_reconstruction.csv")
    pd.DataFrame({"time_seconds_from_window_start": t, "source_u": m[:,0], "source_u_smoother_sd": sdu,
                  "splitter_I": I, "splitter_Q": Q, "I_smoother_sd": sdI,
                  "Q_smoother_sd": sdQ, "a_decimated": a, "b_decimated": b,
                  "b_fitted": bfit}).to_csv(out, index=False)
    fig, ax = plt.subplots(5, 1, figsize=(12, 16), constrained_layout=True)
    show = min(len(t), round(10*fsd))
    ax[0].plot(t[:show], a[:show]/np.std(a), label="a (z score)", lw=.8)
    ax[0].plot(t[:show], b[:show]/np.std(b), label="b (z score)", lw=.8)
    ax[0].set(title="Decimated observations", xlabel="Time (s)"); ax[0].legend()
    ax[1].plot(t[:show], a[:show], label="a", alpha=.5, lw=.7)
    ax[1].plot(t[:show], I[:show], label="splitter I", lw=1)
    ax[1].plot(t[:show], Q[:show], label="splitter Q", lw=1)
    ax[1].fill_between(t[:show], I[:show]-1.96*sdI[:show], I[:show]+1.96*sdI[:show], alpha=.18, label="I 95% interval")
    ax[1].fill_between(t[:show], Q[:show]-1.96*sdQ[:show], Q[:show]+1.96*sdQ[:show], alpha=.18, label="Q 95% interval")
    ax[1].set(title="All-pass branch signals and smoothed uncertainty", xlabel="Time (s)"); ax[1].legend(ncol=2)
    ax[2].plot(t, m[:, 0], label="smoothed source u", lw=.8)
    ax[2].fill_between(t, m[:, 0]-1.96*sdu, m[:, 0]+1.96*sdu, alpha=.18,
                       label="u model-based 95% interval")
    ax[2].set(title="Full-duration latent source u", xlabel="Time (s)", ylabel="Amplitude")
    ax[2].legend(); ax[2].grid(True, alpha=.2)
    ax[3].plot(f, np.rad2deg(np.angle(Hq/Hi)), lw=1)
    ax[3].axhline(-90, color="k", ls="--", lw=.8); ax[3].set_xlim(0, fsd/2)
    ax[3].axvspan(*PHASE_PASSBAND, alpha=.12, color="green")
    ax[3].set(title="Designed I/Q branch phase difference", xlabel="Frequency (Hz)", ylabel="Q minus I phase (deg)")
    ax[3].grid(True, alpha=.25)
    ax[4].plot(np.arange(len(fit["history"])), fit["history"], "o-", ms=3)
    ax[4].set(title="MAP-EM log-posterior trace", xlabel="MAP-EM update (0 = initial parameters)", ylabel="Log-posterior (up to constant)")
    ax[4].grid(True, alpha=.25)
    plot = Path(__file__).with_name("test_IDcommonSig_kalman_results.png")
    fig.savefig(plot, dpi=160); plt.close(fig)
    print(f"Reconstruction CSV: {out}")
    print(f"Figure: {plot}")


if __name__ == "__main__":
    # Small state matrices are much faster with one BLAS thread; otherwise
    # launching a large thread pool at every sample dominates the recursion.
    with threadpool_limits(limits=1):
        main()
