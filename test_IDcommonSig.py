"""Python translation and real-data analysis for test_IDcommonSig.m.

This reads the CSV export of the already-trimmed MATLAB table.  The sample
rate is supplied explicitly because the exported Time column is rounded to
whole seconds.  Run with: python3 test_IDcommonSig.py
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import signal


CSV_FILE = Path(
    "/Users/torenarginteanu/Desktop/Data_PD/PD26N007/SavedTable1375HzLT.csv"
)
FS = 1375.0
SIGNAL_COLUMN = "CLFP_AP_T___Central"
MAX_LAG_SECONDS = 0.25


def matlab_fir_filtfilt(x: np.ndarray, fs: float) -> tuple[np.ndarray, np.ndarray]:
    """Reproduce fir1/filtfilt and envelope/filtfilt from the MATLAB starter."""
    x = np.asarray(x, dtype=float)
    # MATLAB fir1(order, [f1 f2]/(Fs/2)) creates order+1 taps, Hamming window.
    h50 = signal.firwin(1024, [45.0, 55.0], pass_zero=False, fs=fs, window="hamming")
    h_low = signal.firwin(2048, [2.0, 24.0], pass_zero=False, fs=fs, window="hamming")
    a = signal.filtfilt(h_low, [1.0], x)
    band_50 = signal.filtfilt(h50, [1.0], x)
    b = np.abs(signal.hilbert(band_50))
    b = signal.filtfilt(h_low, [1.0], b)
    return a, b


def _aligned(x: np.ndarray, y: np.ndarray, lag: int) -> tuple[np.ndarray, np.ndarray]:
    """Positive lag means y is delayed; return x(t), y(t+lag)."""
    if lag > 0:
        return x[:-lag], y[lag:]
    if lag < 0:
        return x[-lag:], y[:lag]
    return x, y


def estimate_lag(x: np.ndarray, y: np.ndarray, fs: float,
                 max_lag_seconds: float) -> tuple[int, np.ndarray, np.ndarray]:
    """Choose integer lag maximizing absolute overlap-normalized correlation."""
    n = min(len(x), len(y))
    x, y = np.asarray(x[:n], float), np.asarray(y[:n], float)
    max_lag = min(round(max_lag_seconds * fs), n // 4)
    lags = np.arange(-max_lag, max_lag + 1)
    scores = np.empty(lags.size)
    for i, lag in enumerate(lags):
        xx, yy = _aligned(x, y, int(lag))
        xx = xx - xx.mean()
        yy = yy - yy.mean()
        scores[i] = abs(np.dot(xx, yy)) / np.sqrt(np.dot(xx, xx) * np.dot(yy, yy))
    lag = int(lags[np.argmax(scores)])
    xa, ya = _aligned(x, y, lag)
    return lag, xa, ya


def gain_estimators(x: np.ndarray, y: np.ndarray, fs: float) -> dict[str, float]:
    """Compare regression, orthogonal TLS, and lag-covariance gain estimates."""
    x0, y0 = x - x.mean(), y - y.mean()
    ols = float(np.dot(x0, y0) / np.dot(x0, x0))
    # TLS line through the cloud's major axis. Ordinary TLS assumes equal,
    # isotropic errors in x and y units, which is unlikely to hold here.
    _, _, vh = np.linalg.svd(np.column_stack([x0, y0]), full_matrices=False)
    tls = float(vh[0, 1] / vh[0, 0]) if abs(vh[0, 0]) > 1e-12 else np.nan
    # For a(t)=s(t)+noise and b(t)=g*s(t)+independent white noise,
    # R_ab(k)=g R_s(k), R_bb(k)=g^2 R_s(k), k != 0. This avoids OLS
    # attenuation under that noise model, but is not assumption-free.
    kmax = min(max(2, round(0.1 * fs)), len(x) // 4)
    rab, rbb = [], []
    for k in range(1, kmax + 1):
        rab.append(np.mean((x[:-k] - x.mean()) * (y[k:] - y.mean())))
        rbb.append(np.mean((y[:-k] - y.mean()) * (y[k:] - y.mean())))
    rab, rbb = np.asarray(rab), np.asarray(rbb)
    lag_cov = float(np.dot(rab, rbb) / np.dot(rab, rab)) if np.dot(rab, rab) > 1e-20 else np.nan
    return {"OLS": ols, "TLS": tls, "lag-covariance": lag_cov}


def analyze_pair(a: np.ndarray, b: np.ndarray, fs: float,
                 max_lag_seconds: float = MAX_LAG_SECONDS) -> dict:
    a, b = np.asarray(a, float).ravel(), np.asarray(b, float).ravel()
    n = min(len(a), len(b))
    valid = np.isfinite(a[:n]) & np.isfinite(b[:n])
    a, b = a[:n][valid], b[:n][valid]
    a, b = a - a.mean(), b - b.mean()

    lag, xa, yb = estimate_lag(a, b, fs, max_lag_seconds)
    corr = float(np.corrcoef(xa, yb)[0, 1])
    gains = gain_estimators(xa, yb, fs)
    # Report the direct-unit OLS line as a descriptive fit. Do not use the
    # lag-covariance estimate to rescale the trace unless its white-noise model
    # is credible (the real-data diagnostics below show when it is not).
    gain = gains["OLS"]

    # A joint rank-one/PCA estimate. Sign and scale of the component are arbitrary.
    z = np.column_stack([(xa - xa.mean()) / xa.std(), (yb - yb.mean()) / yb.std()])
    eigval, eigvec = np.linalg.eigh(np.cov(z, rowvar=False))
    pca = z @ eigvec[:, -1]
    pca_fraction = float(eigval[-1] / eigval.sum())

    # Exploratory rank-one trace from unit-variance channels. Since the raw
    # estimated gain is poorly determined when r is near zero, do not rescale
    # b by a fitted slope in this trace.
    za_real = (xa - xa.mean()) / xa.std()
    zb_real = (yb - yb.mean()) / yb.std()
    if corr < 0:
        zb_real = -zb_real
    fused = 0.5 * (za_real + zb_real)

    # Hilbert analytic signal and complex least squares. This is useful for a
    # narrow-band phase rotation; for a broadband delay, the coefficient varies
    # with frequency and a single complex scalar is the wrong model.
    za, zb = signal.hilbert(xa), signal.hilbert(yb)
    gamma = np.vdot(za, zb) / np.vdot(za, za)

    # Welch coherence and cross spectrum (SciPy CSD is conj(X)*Y, so a delay
    # in b produces negative phase slope in frequency).
    nperseg = min(8192, max(256, 2 ** int(np.floor(np.log2(len(xa) // 4)))))
    noverlap = nperseg // 2
    f, coh = signal.coherence(xa, yb, fs=fs, nperseg=nperseg, noverlap=noverlap)
    fcsd, pxy = signal.csd(xa, yb, fs=fs, nperseg=nperseg, noverlap=noverlap)
    phase = np.unwrap(np.angle(pxy))

    residual = yb - gain * xa
    residual_ratio = float(np.var(residual) / max(np.var(yb), np.finfo(float).eps))
    # In a one-dimensional pair, CCA's canonical correlation is simply |r|.
    cca_r = abs(corr)

    return {
        "lag_samples": lag,
        "lag_seconds": lag / fs,
        "x_aligned": xa,
        "y_aligned": yb,
        "gain_estimators": gains,
        "gain_used": gain,
        "aligned_correlation": corr,
        "scaled_b": zb_real,
        "fused": fused,
        "pca": pca,
        "pca_fraction": pca_fraction,
        "complex_gain": gamma,
        "freq": f,
        "coherence": coh,
        "cross_spectrum": pxy,
        "phase": phase,
        "residual_ratio": residual_ratio,
        "cca_correlation": cca_r,
    }


def contiguous_ranges(mask: np.ndarray, f: np.ndarray) -> list[tuple[float, float]]:
    inds = np.flatnonzero(mask)
    if not inds.size:
        return []
    groups = np.split(inds, np.flatnonzero(np.diff(inds) > 1) + 1)
    return [(float(f[g[0]]), float(f[g[-1]])) for g in groups]


def plot_results(t: np.ndarray, a: np.ndarray, b: np.ndarray, out: dict,
                 fs: float, path: Path) -> None:
    fig, ax = plt.subplots(5, 1, figsize=(12, 14), constrained_layout=True)
    # Show 10 seconds for legibility; entire 120 s is used in analysis.
    shown = min(len(a), round(10 * fs))
    tt = np.arange(shown) / fs
    ax[0].plot(tt, (a[:shown] - np.mean(a)) / np.std(a), lw=0.7,
               label="a: 2–24 Hz filtered (z score)")
    ax[0].plot(tt, (b[:shown] - np.mean(b)) / np.std(b), lw=0.7,
               label="b: 50 Hz envelope, then 2–24 Hz (z score)")
    ax[0].set(title="Original measurements, standardized for comparison (first 10 s)",
              xlabel="Time from window start (s)")
    ax[0].legend(loc="upper right")
    m = min(len(out["x_aligned"]), round(10 * fs))
    za = (out["x_aligned"] - np.mean(out["x_aligned"])) / np.std(out["x_aligned"])
    ax[1].plot(np.arange(m) / fs, za[:m], label="aligned a (z score)", lw=0.7)
    ax[1].plot(np.arange(m) / fs, out["scaled_b"][:m], label="aligned b (z score, sign matched)", lw=0.7)
    ax[1].plot(np.arange(m) / fs, out["fused"][:m], label="rank-one joint trace", lw=0.9)
    ax[1].set(title="Aligned traces; common-component evidence is weak", xlabel="Aligned time (s)")
    ax[1].legend(loc="upper right")
    ax[2].plot(out["freq"], out["coherence"], lw=1)
    ax[2].set(xlim=(0, min(100, fs / 2)), ylim=(0, 1),
              xlabel="Frequency (Hz)", ylabel="Magnitude-squared coherence",
              title="Frequency-specific shared information")
    ax[2].grid(True, alpha=0.25)
    keep = (out["freq"] >= 1) & (out["freq"] <= min(100, fs / 2))
    ax[3].plot(out["freq"][keep], 10*np.log10(np.maximum(np.abs(out["cross_spectrum"][keep]), 1e-30)))
    ax[3].set(xlabel="Frequency (Hz)", ylabel="Cross-spectrum magnitude (dB)",
              title="Cross-spectrum magnitude")
    ax[3].grid(True, alpha=0.25)
    phase_keep = keep & (out["coherence"] >= 0.1)
    ax[4].scatter(out["freq"][phase_keep], np.rad2deg(out["phase"][phase_keep]), s=12)
    ax[4].set(xlabel="Frequency (Hz)", ylabel="Unwrapped phase (degrees)",
              title="Cross-spectral phase: interpret only where coherence is substantial")
    ax[4].grid(True, alpha=0.25)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> None:
    if not CSV_FILE.exists():
        raise FileNotFoundError(f"CSV not found: {CSV_FILE}")
    df = pd.read_csv(CSV_FILE)
    if SIGNAL_COLUMN not in df:
        raise KeyError(f"Column {SIGNAL_COLUMN!r} not found; columns are {list(df.columns)}")
    x = pd.to_numeric(df[SIGNAL_COLUMN], errors="coerce").to_numpy()
    a, b = matlab_fir_filtfilt(x, FS)
    out = analyze_pair(a, b, FS)

    # Check if the weak whole-record result hides time-local relationships.
    # The selected lag should be reasonably stable across windows if a single
    # fixed delay explains the full recording.
    window_n = round(10 * FS)
    local = []
    for start in range(0, len(a) - window_n + 1, window_n):
        stop = start + window_n
        local_lag, local_a, local_b = estimate_lag(
            a[start:stop], b[start:stop], FS, MAX_LAG_SECONDS
        )
        local.append((start / FS, local_lag / FS,
                      float(np.corrcoef(local_a, local_b)[0, 1])))

    # Since b is an amplitude envelope while a is a signed waveform, also
    # compare b with the 2-4 Hz amplitude modulation of a. This is a different,
    # nonlinear hypothesis from a delayed/scaled-copy model.
    band_2_4 = signal.firwin(2048, [2.0, 4.0], pass_zero=False, fs=FS, window="hamming")
    a_envelope_2_4 = signal.filtfilt(band_2_4, [1.0], np.abs(signal.hilbert(a)))
    b_2_4 = signal.filtfilt(band_2_4, [1.0], b)
    env_out = analyze_pair(a_envelope_2_4, b_2_4, FS, max_lag_seconds=0.5)

    print(f"CSV: {CSV_FILE}")
    print(f"Rows: {len(df):,}; Fs used: {FS:g} Hz; duration: {len(df)/FS:.3f} s")
    print("Preprocessing reproduced: a=2–24 Hz FIR; b=45–55 Hz FIR -> Hilbert envelope -> 2–24 Hz FIR")
    print(f"Estimated integer lag (b relative to a): {out['lag_samples']} samples ({1000*out['lag_seconds']:.3f} ms)")
    print(f"Aligned Pearson correlation: {out['aligned_correlation']:.5f}")
    print("10-second window cross-correlation (start, best lag, signed r):")
    for start, lag, r in local:
        print(f"  {start:5.0f} s  {1000*lag:8.2f} ms  {r:+.4f}")
    print("Gain estimates b versus a (these can disagree under model violations):")
    for name, value in out["gain_estimators"].items():
        print(f"  {name:16s} {value: .6g}")
    print(f"OLS residual variance ratio after b ≈ g*a: {out['residual_ratio']:.5f}")
    print("The lag-covariance gain assumes independent white channel noise; treat it as invalid if it disagrees sharply with OLS/TLS.")
    print(f"PCA first-component variance fraction: {out['pca_fraction']:.5f}")
    print("Alternative envelope-to-envelope check (2–4 Hz band):")
    print(f"  b versus envelope(a): lag {1000*env_out['lag_seconds']:.3f} ms, "
          f"r={env_out['aligned_correlation']:.5f}")
    env_band = (env_out["freq"] >= 2) & (env_out["freq"] <= 4)
    if env_band.any():
        print(f"  mean coherence 2–4 Hz={np.mean(env_out['coherence'][env_band]):.5f}; "
              f"max={np.max(env_out['coherence'][env_band]):.5f}")
    print(f"CCA correlation (equals |aligned r| for scalar channels): {out['cca_correlation']:.5f}")
    gamma = out["complex_gain"]
    print(f"Hilbert complex LS coefficient after alignment: {gamma.real:.6g} {gamma.imag:+.6g}j")
    print(f"  magnitude {abs(gamma):.6g}; phase {np.angle(gamma, deg=True):.3f} degrees")
    in_band = (out["freq"] >= 2) & (out["freq"] <= 24)
    if in_band.any():
        band_idx = np.flatnonzero(in_band)[np.argmax(out["coherence"][in_band])]
        print(f"2–24 Hz coherence: mean {np.mean(out['coherence'][in_band]):.5f}; "
              f"max {out['coherence'][band_idx]:.5f} at {out['freq'][band_idx]:.3f} Hz")
    for threshold in (0.5, 0.8):
        ranges = contiguous_ranges(out["coherence"] >= threshold, out["freq"])
        print(f"Coherence >= {threshold:.1f} bands (Hz): {ranges[:12]}" +
              (" ..." if len(ranges) > 12 else ""))
    print("Cross-spectral phase is shown only for coherence >= 0.1; a pure delay would produce an approximately linear phase there.")

    # The two measurements are not both direct sensors of the same waveform:
    # b is a 50 Hz amplitude envelope. Accordingly, this plot is a diagnostic,
    # not an assertion that the fitted latent signal is physically meaningful.
    figpath = Path(__file__).with_name("test_IDcommonSig_results.png")
    plot_results(np.arange(len(x)) / FS, a, b, out, FS, figpath)
    print(f"Plot written to: {figpath}")
    print("The rank-one PCA trace is exploratory; a first-component fraction near 0.5 means little shared linear structure.")


if __name__ == "__main__":
    main()
