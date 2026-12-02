"""Real 2D AR(8) latent source estimated by EM and a Kalman smoother.

The latent source at sample k is u[k] = [I[k], Q[k]] (both real). Each AR(8)
lag matrix is constrained to [[alpha,-beta],[beta,alpha]], so lagged vectors
can rotate while both quadratures share the same dynamics. Measurement
model: a[k]=I[k]+noise_a; b[k]=c_I*I[k]+c_Q*Q[k]+noise_b. Thus b's gain is
sqrt(c_I^2+c_Q^2), and its phase rotation is atan2(-c_Q,c_I).
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import linalg, signal

from test_IDcommonSig import CSV_FILE, FS, SIGNAL_COLUMN, preprocess


AR_ORDER = 8
DECIMATE = 20  # 24 Hz passband remains below the 34.375 Hz Nyquist frequency.
MAX_ITER = 40
LL_TOL_PER_SAMPLE = 1e-5


def companion(B: np.ndarray) -> np.ndarray:
    """16x16 companion matrix for a 2D vector AR(8), B shape (2, 16)."""
    F = np.zeros((2 * AR_ORDER, 2 * AR_ORDER))
    F[:2] = B
    F[2:, :-2] = np.eye(2 * AR_ORDER - 2)
    return F


def project_rotational(B: np.ndarray) -> np.ndarray:
    """Project each 2x2 lag block to alpha*I + beta*[[0,-1],[1,0]]."""
    blocks = B.reshape(2, AR_ORDER, 2).transpose(1, 0, 2).copy()
    for j, M in enumerate(blocks):
        alpha = 0.5 * (M[0, 0] + M[1, 1])
        beta = 0.5 * (M[1, 0] - M[0, 1])
        blocks[j] = [[alpha, -beta], [beta, alpha]]
    return blocks.transpose(1, 0, 2).reshape(2, 2 * AR_ORDER)


def constrained_ar_mstep(sum_uv: np.ndarray, sum_vv: np.ndarray, ridge: float) -> np.ndarray:
    """Exact least-squares update for A_j=alpha_j*I+beta_j*J, all real."""
    I = np.eye(2)
    J = np.array([[0.0, -1.0], [1.0, 0.0]])
    basis = (I, J)
    normal = np.zeros((2 * AR_ORDER, 2 * AR_ORDER))
    rhs = np.zeros(2 * AR_ORDER)
    for j in range(AR_ORDER):
        sj = slice(2 * j, 2 * j + 2)
        E_u_vj = sum_uv[:, sj]  # sum E[u[t] u[t-j-1]^T]
        for di, Di in enumerate(basis):
            ii = 2 * j + di
            rhs[ii] = np.trace(Di.T @ E_u_vj)
            for ell in range(AR_ORDER):
                sl = slice(2 * ell, 2 * ell + 2)
                E_ul_uj = sum_vv[sl, sj]
                for dk, Dk in enumerate(basis):
                    kk = 2 * ell + dk
                    normal[ii, kk] = np.trace(Di.T @ Dk @ E_ul_uj)
    theta = np.linalg.solve((normal + normal.T) * 0.5 + np.eye(len(rhs)) * ridge, rhs)
    B = np.zeros((2, 2 * AR_ORDER))
    for j in range(AR_ORDER):
        alpha, beta = theta[2 * j:2 * j + 2]
        B[:, 2*j:2*j+2] = [[alpha, -beta], [beta, alpha]]
    return B


def spectral_radius(B: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(companion(B)))))


def stabilize(B_new: np.ndarray, B_old: np.ndarray) -> np.ndarray:
    B_new = project_rotational(B_new)
    if spectral_radius(B_new) < 0.995:
        return B_new
    for alpha in (0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125):
        candidate = project_rotational(B_old + alpha * (B_new - B_old))
        if spectral_radius(candidate) < 0.995:
            return candidate
    return B_old.copy()


def state_process_cov(Sigma: np.ndarray) -> np.ndarray:
    Q = np.zeros((2 * AR_ORDER, 2 * AR_ORDER))
    Q[:2, :2] = Sigma
    return Q


def stationary_cov(F: np.ndarray, Sigma: np.ndarray) -> np.ndarray:
    P = linalg.solve_discrete_lyapunov(F, state_process_cov(Sigma))
    return (P + P.T) * 0.5 + np.eye(F.shape[0]) * 1e-10


def kalman_smooth(y: np.ndarray, B: np.ndarray, Sigma: np.ndarray,
                  c: np.ndarray, r1: float, r2: float) -> dict:
    """Linear Kalman filter and RTS smoother for two scalar observations."""
    n, d = len(y), 2 * AR_ORDER
    F = companion(B)
    Q = state_process_cov(Sigma)
    P0 = stationary_cov(F, Sigma)
    H = np.zeros((2, d))
    H[0, 0] = 1.0
    H[1, :2] = c
    R = np.diag([r1, r2])
    mp = np.zeros((n, d)); Pp = np.zeros((n, d, d))
    mf = np.zeros((n, d)); Pf = np.zeros((n, d, d))
    ll = 0.0
    m, P = np.zeros(d), P0

    for t in range(n):
        if t:
            m = F @ m
            P = F @ P @ F.T + Q
        mp[t], Pp[t] = m, P
        innovation = y[t] - H @ m
        S = H @ P @ H.T + R
        sign, logdet = np.linalg.slogdet(S)
        if not np.isfinite(sign) or sign <= 0 or not np.isfinite(logdet):
            return {"loglike": -np.inf}
        ll += -0.5 * (2 * np.log(2 * np.pi) + logdet +
                      innovation @ np.linalg.solve(S, innovation))
        K = np.linalg.solve(S, H @ P).T
        m = m + K @ innovation
        P = P - K @ H @ P
        P = (P + P.T) * 0.5
        mf[t], Pf[t] = m, P

    if n > 1:
        rhs = (Pf[:-1] @ F.T).transpose(0, 2, 1)
        J = np.linalg.solve(Pp[1:].transpose(0, 2, 1), rhs).transpose(0, 2, 1)
    else:
        J = np.zeros((0, d, d))
    ms, Ps = mf.copy(), Pf.copy()
    for t in range(n - 2, -1, -1):
        ms[t] += J[t] @ (ms[t + 1] - mp[t + 1])
        Ps[t] += J[t] @ (Ps[t + 1] - Pp[t + 1]) @ J[t].T
        Ps[t] = (Ps[t] + Ps[t].T) * 0.5
    cross = np.zeros((n - 1, d, d))
    for t in range(1, n):
        cross[t - 1] = Ps[t] @ J[t - 1].T
    return {"loglike": float(ll), "mean": ms, "cov": Ps, "cross": cross}


def initial_parameters(y1: np.ndarray, y2: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    n, p = len(y1), AR_ORDER
    # Initialize Q from the part of b not linearly explained by a; this is only
    # an EM starting point, not an assumption that this residual is the source.
    g0 = float(np.dot(y1, y2) / max(np.dot(y1, y1), 1e-20))
    q0 = y2 - g0 * y1
    q0 *= np.std(y1) / max(np.std(q0), 1e-12)
    u = np.column_stack([y1, q0])
    target = u[p:]
    design = np.column_stack([u[p - j - 1:len(u) - j - 1] for j in range(p)])
    sum_uv = target.T @ design
    sum_vv = design.T @ design
    B = constrained_ar_mstep(sum_uv, sum_vv, 1e-10)
    if spectral_radius(B) >= 0.995:
        B = stabilize(B, np.zeros_like(B))
    residual = target - design @ B.T
    q0 = float(np.trace(residual.T @ residual / len(residual)) / 2)
    Sigma = np.eye(2) * (q0 + max(np.var(y1), np.var(y2), 1e-12) * 1e-6)
    c = np.linalg.lstsq(u, y2, rcond=None)[0]
    r1 = max(0.25 * np.var(y1), np.var(y1) * 1e-5)
    r2 = max(0.75 * np.var(y2), np.var(y2) * 1e-5)
    return B, Sigma, c, float(r1), float(r2)


def fit_em(y1: np.ndarray, y2: np.ndarray) -> dict:
    """EM updates the vector AR(8), process covariance, b projection, and R."""
    y1 = np.asarray(y1, float) - np.mean(y1)
    y2 = np.asarray(y2, float) - np.mean(y2)
    y = np.column_stack([y1, y2])
    B, Sigma, c, r1, r2 = initial_parameters(y1, y2)
    floor = max(np.var(y1), np.var(y2), 1e-12) * 1e-9
    old_ll, last_delta, converged = -np.inf, np.inf, False
    last_good = None
    loglike_history = []

    for iteration in range(1, MAX_ITER + 1):
        sm = kalman_smooth(y, B, Sigma, c, r1, r2)
        if not np.isfinite(sm["loglike"]):
            break
        last_good = sm
        loglike_history.append(float(sm["loglike"]))
        m, V, cross = sm["mean"], sm["cov"], sm["cross"]
        prev, nxt = m[:-1], m[1:]
        Eprev = V[:-1] + np.einsum("ni,nj->nij", prev, prev)
        Cross = cross + np.einsum("ni,nj->nij", nxt, prev)
        # u[t] is the first two coordinates; v[t-1] is the first 16.
        sum_vv = np.sum(Eprev, axis=0)
        sum_uv = np.sum(Cross[:, :2, :], axis=0)
        B_new = constrained_ar_mstep(sum_uv, sum_vv, floor)
        B_new = stabilize(B_new, B)
        sum_uu = np.sum(V[1:, :2, :2] +
                        np.einsum("ni,nj->nij", nxt[:, :2], nxt[:, :2]), axis=0)
        residual_cov = (sum_uu - B_new @ sum_uv.T - sum_uv @ B_new.T +
                        B_new @ sum_vv @ B_new.T) / (len(y1) - 1)
        q_new = max(float(np.trace(residual_cov) / 2), floor)
        Sigma_new = np.eye(2) * q_new

        second_u = V[:, :2, :2] + np.einsum("ni,nj->nij", m[:, :2], m[:, :2])
        sum_uu_all = np.sum(second_u, axis=0)
        sum_bu = np.sum(y2[:, None] * m[:, :2], axis=0)
        c_new = np.linalg.solve(sum_uu_all + np.eye(2) * floor, sum_bu)
        r1_new = np.mean(y1 ** 2 - 2 * y1 * m[:, 0] + second_u[:, 0, 0])
        c_u = m[:, :2] @ c_new
        c_second_c = np.einsum("i,nij,j->n", c_new, second_u, c_new)
        r2_new = np.mean(y2 ** 2 - 2 * y2 * c_u + c_second_c)
        r1_new, r2_new = max(float(r1_new), floor), max(float(r2_new), floor)

        ll = sm["loglike"]
        if np.isfinite(old_ll):
            last_delta = abs(ll - old_ll) / len(y1)
        B, Sigma, c, r1, r2 = B_new, Sigma_new, c_new, r1_new, r2_new
        if last_delta < LL_TOL_PER_SAMPLE:
            converged = True
            break
        old_ll = ll

    sm = kalman_smooth(y, B, Sigma, c, r1, r2)
    if "mean" not in sm:
        if last_good is None:
            raise RuntimeError("Kalman likelihood became invalid before a valid E step")
        sm = last_good
    loglike_history.append(float(sm["loglike"]))
    return {"B": B, "Sigma": Sigma, "c": c, "r1": r1, "r2": r2,
            "loglike": sm["loglike"], "mean": sm["mean"], "cov": sm["cov"],
            "iterations": iteration, "converged": converged,
            "last_delta": last_delta, "radius": spectral_radius(B),
            "loglike_history": np.asarray(loglike_history)}


def main() -> None:
    df = pd.read_csv(CSV_FILE)
    x = pd.to_numeric(df[SIGNAL_COLUMN], errors="coerce").to_numpy()
    a, b = preprocess(x)
    a_d = signal.decimate(a, DECIMATE, ftype="fir", zero_phase=True)
    b_d = signal.decimate(b, DECIMATE, ftype="fir", zero_phase=True)
    fs_d = FS / DECIMATE
    fit = fit_em(a_d, b_d)
    m, V, c = fit["mean"], fit["cov"], fit["c"]
    I, Q = m[:, 0], m[:, 1]
    b_hat = c[0] * I + c[1] * Q
    ra, rb = a_d - I, b_d - b_hat
    corr_a = np.corrcoef(a_d, I)[0, 1]
    corr_b = np.corrcoef(b_d, b_hat)[0, 1]
    phase = np.degrees(np.arctan2(-c[1], c[0]))
    gain = np.hypot(c[0], c[1])
    lag1_a = np.corrcoef(ra[:-1], ra[1:])[0, 1]
    lag1_b = np.corrcoef(rb[:-1], rb[1:])[0, 1]

    print(f"Data: {len(df):,} samples at {FS:g} Hz; fitted at {fs_d:g} Hz after decimation x{DECIMATE}.")
    print("Latent source: real vector u[k]=[I[k], Q[k]] with rotationally constrained vector AR(8).")
    print("Observations: a=I+noise; b=cI*I+cQ*Q+noise. EM estimates AR matrices, process covariance, cI/cQ, and measurement variances.")
    print(f"EM: iterations={fit['iterations']}, converged={fit['converged']}, "
          f"last |dLL|/N={fit['last_delta']:.3g}; transition spectral radius={fit['radius']:.5f}")
    print("AR(8) coefficient matrices A1..A8:")
    print(np.array2string(fit["B"].reshape(2, AR_ORDER, 2).transpose(1, 0, 2), precision=4))
    print(f"Isotropic process covariance Q =\n{fit['Sigma']}")
    print(f"Measurement variances: R_a={fit['r1']:.6g}, R_b={fit['r2']:.6g}")
    print(f"  relative to observed channel variance: a={fit['r1']/np.var(a_d):.4f}, "
          f"b={fit['r2']/np.var(b_d):.4g}")
    print(f"b observation vector [cI,cQ]=[{c[0]:.6g}, {c[1]:.6g}]")
    print(f"Estimated b scale={gain:.6g}, phase rotation={phase:.3f} degrees")
    print(f"Reconstruction correlations: a vs I={corr_a:.4f}, b vs fitted projection={corr_b:.4f}")
    print(f"Residual lag-1 correlations: a={lag1_a:.4f}, b={lag1_b:.4f} (white measurement errors should be near zero)")
    if not fit["converged"]:
        print("WARNING: EM did not converge within the iteration limit; parameter estimates and uncertainty are provisional.")

    t = np.arange(len(I)) / fs_d
    sdI = np.sqrt(np.maximum(V[:, 0, 0], 0))
    sdQ = np.sqrt(np.maximum(V[:, 1, 1], 0))
    output_csv = Path(__file__).with_name("test_IDcommonSig_kalman_reconstruction.csv")
    pd.DataFrame({"time_seconds_from_window_start": t, "I_in_phase": I,
                  "Q_quadrature": Q, "amplitude": np.hypot(I, Q),
                  "phase_rad": np.arctan2(Q, I), "I_smoother_sd": sdI,
                  "Q_smoother_sd": sdQ, "a_decimated": a_d,
                  "b_decimated": b_d, "b_fitted": b_hat}).to_csv(output_csv, index=False)

    fig, ax = plt.subplots(4, 1, figsize=(12, 13), constrained_layout=True)
    show = min(len(I), round(10 * fs_d))
    ax[0].plot(t[:show], a_d[:show] / np.std(a_d), label="a (z score)", lw=0.8)
    ax[0].plot(t[:show], b_d[:show] / np.std(b_d), label="b (z score)", lw=0.8)
    ax[0].set(title="Decimated observations at the same sample times", xlabel="Time (s)")
    ax[0].legend()
    ax[1].plot(t[:show], a_d[:show], label="a", alpha=0.6, lw=0.7)
    ax[1].plot(t[:show], I[:show], label="smoothed I component", lw=1.0)
    ax[1].plot(t[:show], Q[:show], label="smoothed Q component", lw=1.0)
    ax[1].fill_between(t[:show], I[:show] - 1.96 * sdI[:show],
                       I[:show] + 1.96 * sdI[:show], alpha=0.2,
                       label="I model-based 95% interval")
    ax[1].fill_between(t[:show], Q[:show] - 1.96 * sdQ[:show],
                       Q[:show] + 1.96 * sdQ[:show], alpha=0.2,
                       label="Q model-based 95% interval")
    ax[1].set(title="EM/Kalman source reconstruction (fixed AR order 8)", xlabel="Time (s)")
    ax[1].legend()
    ax[2].plot(t, I, label="I", lw=0.7)
    ax[2].plot(t, Q, label="Q", lw=0.7)
    ax[2].set(title="Smoothed in-phase and quadrature components", xlabel="Time (s)", ylabel="Amplitude")
    ax[2].legend()
    ax[3].plot(np.arange(len(fit["loglike_history"])), fit["loglike_history"], "o-", ms=3)
    ax[3].set(title="EM observed log-likelihood trace", xlabel="EM update (0 = initial parameters)",
              ylabel="Log-likelihood $\\ell_k$")
    ax[3].grid(True, alpha=0.25)
    plot_path = Path(__file__).with_name("test_IDcommonSig_kalman_results.png")
    fig.savefig(plot_path, dpi=160)
    plt.close(fig)
    print(f"Reconstruction CSV: {output_csv}")
    print(f"Figure: {plot_path}")


if __name__ == "__main__":
    main()
