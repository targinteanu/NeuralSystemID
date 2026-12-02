"""Complex-AR EM and Kalman smoothing for the phase-rotation model.

After the original preprocessing, analytic signals satisfy the fitted model
    z_a[k] = s[k] + e_a[k]
    z_b[k] = gamma*s[k] + e_b[k]
where s is a complex AR(p) process. The gain of a is fixed to one to set the
otherwise arbitrary source scale. This script reads the supplied CSV, not MAT.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import linalg, signal

from test_IDcommonSig import CSV_FILE, FS, SIGNAL_COLUMN, preprocess


DECIMATE = 20  # Original passband ends at 24 Hz; new Nyquist is 34.375 Hz.
ORDERS = (2, 4, 8)
MAX_ITER = 50
LL_TOL_PER_SAMPLE = 1e-5


def companion(phi: np.ndarray) -> np.ndarray:
    p = len(phi)
    F = np.zeros((p, p), dtype=complex)
    F[0] = phi
    if p > 1:
        F[1:, :-1] = np.eye(p - 1)
    return F


def stable(phi: np.ndarray) -> bool:
    return bool(np.max(np.abs(np.roots(np.r_[1.0, -phi]))) < 0.9999)


def make_stable(phi: np.ndarray, old: np.ndarray) -> np.ndarray:
    if stable(phi):
        return phi
    for alpha in (0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625):
        candidate = old + alpha * (phi - old)
        if stable(candidate):
            return candidate
    return old.copy()


def stationary_cov(F: np.ndarray, q: float) -> np.ndarray:
    Q = np.zeros_like(F)
    Q[0, 0] = q
    P = linalg.solve_discrete_lyapunov(F, Q)
    return (P + P.conj().T) * 0.5 + np.eye(len(F)) * 1e-12


def kalman_smooth(y1: np.ndarray, y2: np.ndarray, phi: np.ndarray,
                  gamma: complex, r1: float, r2: float, q: float) -> dict:
    """Complex Kalman filter and Rauch-Tung-Striebel smoother."""
    n, p = len(y1), len(phi)
    F = companion(phi)
    Q = np.zeros((p, p), dtype=complex)
    Q[0, 0] = q
    P0 = stationary_cov(F, q)
    m_pred = np.zeros((n, p), dtype=complex)
    P_pred = np.zeros((n, p, p), dtype=complex)
    m_filt = np.zeros((n, p), dtype=complex)
    P_filt = np.zeros((n, p, p), dtype=complex)
    loglike = 0.0

    # The two complex observations reduce exactly to one precision-weighted
    # observation because both measure state coordinate s[k].
    precision = 1.0 / r1 + abs(gamma) ** 2 / r2
    r_eff = 1.0 / precision
    y_eff = r_eff * (y1 / r1 + np.conj(gamma) * y2 / r2)
    H = np.array([1.0, gamma], dtype=complex)
    R = np.diag([r1, r2]).astype(complex)

    m, P = np.zeros(p, dtype=complex), P0
    for t in range(n):
        if t:
            m = F @ m
            P = F @ P @ F.conj().T + Q
        m_pred[t], P_pred[t] = m, P
        innovation = np.array([y1[t] - m[0], y2[t] - gamma * m[0]])
        S = P[0, 0].real * np.outer(H, H.conj()) + R
        with np.errstate(divide="ignore", invalid="ignore"):
            sign, logdet = np.linalg.slogdet(S)
        if not np.isfinite(sign) or not np.isfinite(logdet.real) or sign <= 0:
            return {"loglike": -np.inf}
        quad = np.vdot(innovation, np.linalg.solve(S, innovation)).real
        loglike += -2 * np.log(np.pi) - logdet.real - quad

        S_eff = P[0, 0].real + r_eff
        K = P[:, 0] / S_eff
        m = m + K * (y_eff[t] - m[0])
        P = P - np.outer(K, P[0, :])
        P = (P + P.conj().T) * 0.5
        m_filt[t], P_filt[t] = m, P

    # RTS backward pass; batch solve computes all smoothing gains at once.
    if n > 1:
        rhs = (P_filt[:-1] @ F.conj().T).transpose(0, 2, 1)
        J = np.linalg.solve(P_pred[1:].transpose(0, 2, 1), rhs).transpose(0, 2, 1)
    else:
        J = np.zeros((0, p, p), dtype=complex)
    m_smooth, P_smooth = m_filt.copy(), P_filt.copy()
    for t in range(n - 2, -1, -1):
        m_smooth[t] += J[t] @ (m_smooth[t + 1] - m_pred[t + 1])
        P_smooth[t] += J[t] @ (P_smooth[t + 1] - P_pred[t + 1]) @ J[t].conj().T
        P_smooth[t] = (P_smooth[t] + P_smooth[t].conj().T) * 0.5

    cross = np.zeros((max(n - 1, 0), p, p), dtype=complex)
    for t in range(1, n):
        cross[t - 1] = P_smooth[t] @ J[t - 1].conj().T
    return {"loglike": float(loglike), "mean": m_smooth, "cov": P_smooth,
            "cross": cross}


def initial_ar(y: np.ndarray, p: int) -> tuple[np.ndarray, float]:
    target = y[p:]
    design = np.column_stack([y[p - j - 1:len(y) - j - 1] for j in range(p)])
    phi = np.linalg.lstsq(design, target, rcond=None)[0]
    if not stable(phi):
        phi = make_stable(phi, np.zeros_like(phi))
    innovation = target - design @ phi
    q = max(float(np.mean(abs(innovation) ** 2)), float(np.mean(abs(y) ** 2)) * 1e-5)
    return phi, q


def fit_em(y1: np.ndarray, y2: np.ndarray, order: int) -> dict:
    """Estimate complex AR coefficients, q, gamma, and R1/R2 by EM."""
    y1 = np.asarray(y1, complex) - np.mean(y1)
    y2 = np.asarray(y2, complex) - np.mean(y2)
    phi, q = initial_ar(y1, order)
    gamma = complex(np.vdot(y1, y2) / max(np.vdot(y1, y1).real, 1e-20))
    v1, v2 = float(np.mean(abs(y1) ** 2)), float(np.mean(abs(y2) ** 2))
    r1, r2 = max(0.25 * v1, v1 * 1e-5), max(0.75 * v2, v2 * 1e-5)
    floor = max(v1, v2, 1e-12) * 1e-9
    old_ll, last_delta, converged = -np.inf, np.inf, False
    last_good_sm = None

    for iteration in range(1, MAX_ITER + 1):
        sm = kalman_smooth(y1, y2, phi, gamma, r1, r2, q)
        if not np.isfinite(sm["loglike"]):
            break
        last_good_sm = sm
        m, V, cross = sm["mean"], sm["cov"], sm["cross"]
        prev, nxt = m[:-1], m[1:]
        Eprev = V[:-1] + np.einsum("ni,nj->nij", prev, prev.conj())
        Cross = cross + np.einsum("ni,nj->nij", nxt, prev.conj())
        sum_xx = np.sum(Eprev, axis=0)
        sum_sx = np.sum(Cross[:, 0, :], axis=0)
        sum_ss = float(np.sum(V[1:, 0, 0].real + abs(nxt[:, 0]) ** 2))

        # Complex regression: s[t] = phi @ state[t-1] + innovation.
        phi_new = np.linalg.solve(sum_xx.T + np.eye(order) * floor, sum_sx.T).T
        phi_new = make_stable(phi_new, phi)
        q_new = (sum_ss - 2 * np.real(sum_sx @ phi_new.conj()) +
                 np.real(phi_new @ sum_xx @ phi_new.conj())) / (len(y1) - 1)
        q_new = max(float(q_new), floor)

        second = V[:, 0, 0].real + abs(m[:, 0]) ** 2
        gamma_new = complex(np.vdot(m[:, 0], y2) / max(np.sum(second), 1e-20))
        r1_new = np.mean(abs(y1) ** 2 - 2 * np.real(y1 * m[:, 0].conj()) + second)
        r2_new = np.mean(abs(y2) ** 2 - 2 * np.real(y2 * (gamma_new * m[:, 0]).conj()) +
                          abs(gamma_new) ** 2 * second)
        r1_new, r2_new = max(float(r1_new), floor), max(float(r2_new), floor)

        ll = sm["loglike"]
        if np.isfinite(old_ll):
            last_delta = abs(ll - old_ll) / len(y1)
        phi, q, gamma, r1, r2 = phi_new, q_new, gamma_new, r1_new, r2_new
        if last_delta < LL_TOL_PER_SAMPLE:
            converged = True
            break
        old_ll = ll

    sm = kalman_smooth(y1, y2, phi, gamma, r1, r2, q)
    if "mean" not in sm:
        if last_good_sm is None:
            raise RuntimeError(f"Kalman likelihood became invalid for AR order {order} before a valid E step")
        sm = last_good_sm
    # Complex AR coefficients and gamma each contribute two real parameters.
    n_parameters = 2 * order + 5
    bic = -2 * sm["loglike"] + n_parameters * np.log(2 * len(y1))
    return {"order": order, "phi": phi, "q": q, "gamma": gamma,
            "r1": r1, "r2": r2, "loglike": sm["loglike"], "bic": bic,
            "iterations": iteration, "converged": converged,
            "last_delta": last_delta, "mean": sm["mean"], "cov": sm["cov"]}


def main() -> None:
    frame = pd.read_csv(CSV_FILE)
    x = pd.to_numeric(frame[SIGNAL_COLUMN], errors="coerce").to_numpy()
    a, b = preprocess(x)
    # Decimate both real traces identically, then form their analytic signals.
    a_d = signal.decimate(a, DECIMATE, ftype="fir", zero_phase=True)
    b_d = signal.decimate(b, DECIMATE, ftype="fir", zero_phase=True)
    za = signal.hilbert(a_d - np.mean(a_d))
    zb = signal.hilbert(b_d - np.mean(b_d))
    fs_d = FS / DECIMATE

    fits = [fit_em(za, zb, p) for p in ORDERS]
    best = min(fits, key=lambda item: item["bic"])
    s_hat = best["mean"][:, 0]
    gamma = best["gamma"]
    resid_a, resid_b = za - s_hat, zb - gamma * s_hat
    corr_a = abs(np.vdot(s_hat, za) / np.sqrt(np.vdot(s_hat, s_hat).real * np.vdot(za, za).real))
    pred_b = gamma * s_hat
    corr_b = abs(np.vdot(pred_b, zb) / np.sqrt(np.vdot(pred_b, pred_b).real * np.vdot(zb, zb).real))
    resid_corr_a = np.vdot(resid_a[:-1], resid_a[1:]) / np.vdot(resid_a[:-1], resid_a[:-1])
    resid_corr_b = np.vdot(resid_b[:-1], resid_b[1:]) / np.vdot(resid_b[:-1], resid_b[:-1])

    print(f"Data: {len(frame):,} samples at {FS:g} Hz; fitted at {fs_d:g} Hz after decimation x{DECIMATE}.")
    print("Model: complex analytic source s[k]=sum(phi_j*s[k-j])+w[k].")
    print("Observations: z_a=s+e_a; z_b=gamma*s+e_b; gain of a fixed to 1 for scale identification.")
    print("EM noise model: circular white AR innovation and independent circular white measurement errors.")
    print("\nCandidate AR orders (lower BIC preferred; convergence status shown):")
    for fit in fits:
        print(f"  p={fit['order']:2d}: BIC={fit['bic']:.1f}, ll={fit['loglike']:.1f}, "
              f"iter={fit['iterations']}, converged={fit['converged']}, "
              f"last |dLL|/N={fit['last_delta']:.3g}")
    print(f"\nLowest-BIC candidate (not a validated selection): p={best['order']}")
    print(f"Complex AR coefficients: {np.array2string(best['phi'], precision=4)}")
    print(f"Process variance q=E|w|^2: {best['q']:.6g}")
    print(f"Measurement variances E|e|^2: R_a={best['r1']:.6g}, R_b={best['r2']:.6g}")
    print(f"Complex b gain gamma={gamma.real:.6g}{gamma.imag:+.6g}j; "
          f"scale={abs(gamma):.6g}, phase={np.angle(gamma, deg=True):.3f} degrees")
    print(f"Source/observation complex correlations: a={corr_a:.4f}, b={corr_b:.4f}")
    print(f"Residual lag-1 complex correlations: a={resid_corr_a:.4f}, b={resid_corr_b:.4f} "
          "(white-noise model expects values near zero)")
    if not best["converged"]:
        print("WARNING: EM did not converge within the iteration limit; treat parameters and uncertainty as provisional.")

    time = np.arange(len(s_hat)) / fs_d
    out_csv = Path(__file__).with_name("test_IDcommonSig_kalman_reconstruction.csv")
    pd.DataFrame({"time_seconds_from_window_start": time,
                  "source_real": s_hat.real, "source_imag": s_hat.imag,
                  "source_amplitude": abs(s_hat), "source_phase_rad": np.angle(s_hat),
                  "smoother_sd": np.sqrt(np.maximum(best["cov"][:, 0, 0].real, 0)),
                  "a_decimated": a_d[:len(s_hat)], "b_decimated": b_d[:len(s_hat)]}).to_csv(out_csv, index=False)

    fig, ax = plt.subplots(3, 1, figsize=(12, 10), constrained_layout=True)
    show = min(len(s_hat), round(10 * fs_d))
    ax[0].plot(time[:show], a_d[:show] / np.std(a_d), label="a (z score)", lw=0.8)
    ax[0].plot(time[:show], b_d[:show] / np.std(b_d), label="b (z score)", lw=0.8)
    ax[0].set(title="Decimated observations at the same sample times", xlabel="Time (s)")
    ax[0].legend()
    ax[1].plot(time[:show], a_d[:show], label="a", alpha=0.55, lw=0.7)
    ax[1].plot(time[:show], s_hat[:show].real, label="smoothed source (real part)", lw=1.0)
    sd = np.sqrt(np.maximum(best["cov"][:show, 0, 0].real, 0))
    ax[1].fill_between(time[:show], s_hat[:show].real - 1.96 * sd,
                       s_hat[:show].real + 1.96 * sd, alpha=0.2, label="approx. 95% interval")
    ax[1].set(title=f"Complex-AR EM/Kalman reconstruction, p={best['order']}", xlabel="Time (s)")
    ax[1].legend()
    ax[2].plot(time, s_hat.real, lw=0.7)
    ax[2].set(title="Smoothed source, full window", xlabel="Time (s)", ylabel="Real amplitude")
    fig_path = Path(__file__).with_name("test_IDcommonSig_kalman_results.png")
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)
    print(f"Reconstruction CSV: {out_csv}")
    print(f"Figure: {fig_path}")


if __name__ == "__main__":
    main()
