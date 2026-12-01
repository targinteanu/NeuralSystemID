"""Analyze the CSV export used by test_IDcommonSig.m.

The phase-shift model here is a complex rotation at zero time offset:
    analytic_b[n] ~= gamma * analytic_a[n]
No sample/time lag is estimated or applied. Run with python3 test_IDcommonSig.py.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import signal


CSV_FILE = Path("/Users/torenarginteanu/Desktop/Data_PD/PD26N007/SavedTable1375HzLT.csv")
FS = 1375.0  # CSV timestamps are rounded; use the supplied sample rate.
SIGNAL_COLUMN = "CLFP_AP_T___Central"


def preprocess(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Reproduce fir1/filtfilt plus envelope from the MATLAB starter."""
    h50 = signal.firwin(1024, [45, 55], pass_zero=False, fs=FS, window="hamming")
    h24 = signal.firwin(2048, [2, 24], pass_zero=False, fs=FS, window="hamming")
    h03 = signal.firwin(2048, [2, 4], pass_zero=False, fs=FS, window="hamming")
    a = signal.filtfilt(h03, [1.0], x)
    x50 = signal.filtfilt(h50, [1.0], x)
    b = signal.filtfilt(h03, [1.0], np.abs(signal.hilbert(x50)))
    return a, b


def real_tls_slope(a: np.ndarray, b: np.ndarray) -> float:
    """Orthogonal line fit; assumes equal, isotropic noise in the two units."""
    z = np.column_stack([a - a.mean(), b - b.mean()])
    _, _, vh = np.linalg.svd(z, full_matrices=False)
    direction = vh[0]
    return float(direction[1] / direction[0])


def complex_tls_slope(za: np.ndarray, zb: np.ndarray) -> complex:
    """Complex TLS for zb ~= gamma*za; same equal-noise limitation as TLS."""
    z = np.column_stack([za - za.mean(), zb - zb.mean()])
    _, _, vh = np.linalg.svd(z, full_matrices=False)
    direction = vh.conj().T[:, 0]
    # The Hermitian SVD convention conjugates the complex line slope.
    return complex(np.conj(direction[1] / direction[0]))


def analyze(a: np.ndarray, b: np.ndarray, fs: float) -> dict:
    n = min(a.size, b.size)
    good = np.isfinite(a[:n]) & np.isfinite(b[:n])
    a = np.asarray(a[:n][good], float)
    b = np.asarray(b[:n][good], float)
    ac, bc = a - a.mean(), b - b.mean()

    # Real-valued, zero-offset fits.
    r = float(np.corrcoef(ac, bc)[0, 1])
    ols = float(np.dot(ac, bc) / np.dot(ac, ac))
    tls = real_tls_slope(a, b)
    real_resid_ratio = float(np.var(bc - ols * ac) / max(np.var(bc), np.finfo(float).eps))

    # Hilbert analytic signals encode same-frequency phase as complex rotation.
    za, zb = signal.hilbert(ac), signal.hilbert(bc)
    gamma = complex(np.vdot(za, zb) / np.vdot(za, za))
    gamma_tls = complex_tls_slope(za, zb)
    complex_resid = zb - gamma * za
    complex_r2 = float(1 - np.sum(np.abs(complex_resid) ** 2) /
                       max(np.sum(np.abs(zb - zb.mean()) ** 2), np.finfo(float).eps))
    complex_corr = float(abs(np.vdot(za, zb)) /
                         np.sqrt(np.vdot(za, za).real * np.vdot(zb, zb).real))

    # Complex PCA is a joint rank-one latent estimate. Normalize channels first
    # so the larger-units channel does not dominate solely by amplitude.
    z = np.column_stack([za / np.sqrt(np.mean(abs(za) ** 2)),
                         zb / np.sqrt(np.mean(abs(zb) ** 2))])
    covariance = z.conj().T @ z / len(z)
    eigval, eigvec = np.linalg.eigh(covariance)
    pc = z @ eigvec[:, -1]
    pc_fraction = float(eigval[-1].real / eigval.sum().real)

    # CCA on two scalar samples at zero offset is just their absolute correlation.
    cca = abs(r)

    # Frequency-resolved phase/coherence: a frequency-independent phase
    # rotation should appear as roughly constant cross-spectral phase where
    # coherence is meaningful. No phase slope is converted to a time delay.
    nperseg = min(8192, max(256, 2 ** int(np.floor(np.log2(len(a) // 4)))))
    f, coherence = signal.coherence(ac, bc, fs=fs, nperseg=nperseg,
                                    noverlap=nperseg // 2)
    fcsd, cross = signal.csd(ac, bc, fs=fs, nperseg=nperseg,
                             noverlap=nperseg // 2)
    phase = np.angle(cross)
    return locals()


def plot(a: np.ndarray, b: np.ndarray, result: dict, path: Path) -> None:
    fs = result["fs"]
    f, coherence, cross, phase = (result[k] for k in ("f", "coherence", "cross", "phase"))
    fig, ax = plt.subplots(4, 1, figsize=(12, 12), constrained_layout=True)
    nshow = min(len(a), round(10 * fs))
    t = np.arange(nshow) / fs
    az = (a[:nshow] - a.mean()) / a.std()
    bz = (b[:nshow] - b.mean()) / b.std()
    ax[0].plot(t, az, lw=0.7, label="a (z score)")
    ax[0].plot(t, bz, lw=0.7, label="b (z score)")
    ax[0].set(title="Original processed traces at the same sample times", xlabel="Time (s)")
    ax[0].legend()

    band = (f >= 2) & (f <= 4)
    ax[1].plot(f[band], coherence[band])
    ax[1].set(xlabel="Frequency (Hz)", ylabel="Magnitude-squared coherence",
              ylim=(0, 1), title="Coherence in the common 2–4 Hz filter band")
    ax[1].grid(True, alpha=0.25)
    ax[2].plot(f[band], 10 * np.log10(np.maximum(abs(cross[band]), 1e-30)))
    ax[2].set(xlabel="Frequency (Hz)", ylabel="Cross-spectrum magnitude (dB)",
              title="Cross-spectrum magnitude")
    ax[2].grid(True, alpha=0.25)
    reliable = band & (coherence >= 0.1)
    ax[3].scatter(f[reliable], np.rad2deg(phase[reliable]), s=12)
    ax[3].set(xlabel="Frequency (Hz)", ylabel="Cross-spectral phase (degrees)",
              title="Phase rotation by frequency (shown only where coherence ≥ 0.1)")
    ax[3].grid(True, alpha=0.25)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main() -> None:
    if not CSV_FILE.exists():
        raise FileNotFoundError(CSV_FILE)
    frame = pd.read_csv(CSV_FILE)
    x = pd.to_numeric(frame[SIGNAL_COLUMN], errors="coerce").to_numpy()
    a, b = preprocess(x)
    result = analyze(a, b, FS)
    result["fs"] = FS

    gamma = result["gamma"]
    print(f"CSV rows={len(frame):,}; Fs={FS:g} Hz; duration={len(frame)/FS:.3f} s")
    print("Preprocessing: a=2–4 Hz; b=45–55 Hz -> Hilbert envelope -> 2–4 Hz")
    print("All comparisons below use the original same-sample alignment; no time lag is estimated.")
    print(f"Zero-offset real correlation: {result['r']:.5f}")
    print(f"Real OLS/TLS gains b ~= g*a: {result['ols']:.6g} / {result['tls']:.6g}")
    print(f"Real OLS residual variance ratio: {result['real_resid_ratio']:.5f}")
    print("TLS assumes equal isotropic noise in the measured units; unknown unequal noise can bias it.")
    print("Complex Hilbert LS gamma (b analytic ~= gamma * a analytic): "
          f"{gamma.real:.6g} {gamma.imag:+.6g}j")
    print(f"  amplitude scale={abs(gamma):.6g}; phase rotation={np.angle(gamma, deg=True):.3f} degrees")
    print(f"Complex TLS gamma={result['gamma_tls'].real:.6g} "
          f"{result['gamma_tls'].imag:+.6g}j (equal-noise assumption)")
    print(f"Complex fit R^2={result['complex_r2']:.5f}; normalized complex correlation={result['complex_corr']:.5f}")
    print(f"Complex PCA first-component fraction={result['pc_fraction']:.5f}")
    print(f"Scalar CCA at zero offset={result['cca']:.5f} (same as |real correlation| here)")

    band = (result["f"] >= 2) & (result["f"] <= 4)
    coh = result["coherence"]
    peak = np.flatnonzero(band)[np.argmax(coh[band])]
    print(f"2–4 Hz coherence: mean={np.mean(coh[band]):.5f}; "
          f"max={coh[peak]:.5f} at {result['f'][peak]:.3f} Hz")
    print(f"Cross-spectral phase at that peak-coherence frequency="
          f"{np.angle(result['cross'][peak], deg=True):.3f} degrees")
    phase_bins = band & (coh >= 0.1)
    if np.any(phase_bins):
        weights = coh[phase_bins]
        phase_vector = np.sum(weights * np.exp(1j * np.angle(result["cross"][phase_bins])))
        concentration = abs(phase_vector) / np.sum(weights)
        print(f"For {phase_bins.sum()} bins with coherence >= 0.1, "
              f"weighted circular phase={np.angle(phase_vector, deg=True):.2f} degrees; "
              f"phase concentration={concentration:.3f} (1 is constant phase)")
    print("Interpret phase only where coherence is appreciable; do not read low-coherence phase as a stable rotation.")

    output = Path(__file__).with_name("test_IDcommonSig_results.png")
    plot(a, b, result, output)
    print(f"Plot written to: {output}")


if __name__ == "__main__":
    main()
