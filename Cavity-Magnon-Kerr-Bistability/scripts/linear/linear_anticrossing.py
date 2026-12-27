"""Experiment G1: linear cavity--magnon avoided crossing and mode composition.

Usage (from repository root):
    python -m scripts.linear.linear_anticrossing

Frequency convention:
    All frequency-like inputs below are ordinary frequencies f = omega/(2*pi)
    in MHz. Therefore g_bar = g_m/(2*pi), kappa_bar = kappa/(2*pi), etc.
    f_c is set to zero as a REFERENCE (the plot is f - f_c); it does not
    assign any absolute microwave cavity frequency.

The values g_bar=41 MHz, kappa_bar=3.8 MHz, gamma_bar=17.5 MHz and
reference detuning delta_bar=149 MHz are drawn from the project's 2018
PRL reading notes (Literature_Notes_01). The curves are MODEL predictions,
not digitized measurements or a full quantitative reproduction of Fig. 1.
"""

from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = ROOT / "figures" / "linear"
DATA_DIR = ROOT / "data" / "processed" / "linear"

# Parameters: ordinary frequency values in MHz (omega / (2*pi)).
G_BAR = 41.0
KAPPA_BAR = 3.8
GAMMA_BAR = 17.5
F_C = 0.0  # Relative frequency origin, not absolute cavity frequency.
DELTA_REF = 149.0  # (omega_c - omega_m)/(2*pi), MHz.
DELTA_MIN = -250.0
DELTA_MAX = +250.0
N_POINTS = 1001


def analytic_modes(delta_bar):
    """Return bare fm, LP/UP frequencies, and LP/UP magnon weights."""
    delta_bar = np.asarray(delta_bar, dtype=float)
    f_m = F_C - delta_bar
    splitting = np.sqrt(delta_bar**2 + 4.0 * G_BAR**2)
    lp = 0.5 * (F_C + f_m - splitting)
    up = 0.5 * (F_C + f_m + splitting)
    magnon_lp = 0.5 * (1.0 + delta_bar / splitting)
    magnon_up = 1.0 - magnon_lp
    return f_m, lp, up, magnon_lp, magnon_up


def eig_modes(delta_bar, with_damping=False):
    """Independently diagonalize Hermitian or damped 2x2 mode matrices."""
    delta_bar = np.atleast_1d(np.asarray(delta_bar, dtype=float))
    f_m = F_C - delta_bar
    ham = np.zeros((len(delta_bar), 2, 2), dtype=np.complex128)
    ham[:, 0, 0] = F_C - (0.5j * KAPPA_BAR if with_damping else 0.0)
    ham[:, 1, 1] = f_m - (0.5j * GAMMA_BAR if with_damping else 0.0)
    ham[:, 0, 1] = G_BAR
    ham[:, 1, 0] = G_BAR
    vals = np.linalg.eigvals(ham)
    ids = np.argsort(vals.real, axis=1)
    return np.take_along_axis(vals, ids, axis=1)


def write_csv(path, header, arrays):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(zip(*arrays))


def validate(delta, lp, up, mag_lp, mag_up, damped):
    direct = eig_modes(delta, with_damping=False)
    max_err = float(np.max(np.abs(direct.real - np.column_stack((lp, up)))))
    if max_err > 1e-10:
        raise AssertionError(f"Analytic/eigenvalue disagreement: {max_err}")

    idx = int(np.argmin(np.abs(delta)))
    if abs(float(delta[idx])) > 1e-12:
        raise AssertionError("Resonance not included in the numerical grid")
    split = float(up[idx] - lp[idx])
    if not np.isclose(split, 2 * G_BAR, rtol=0, atol=1e-10):
        raise AssertionError("Resonant splitting mismatch")
    if np.max(np.abs(mag_lp + mag_up - 1.0)) > 1e-12:
        raise AssertionError("Hopfield weights do not sum to 1")

    linewidth_at_res = -2.0 * damped[idx].imag
    expectation = (KAPPA_BAR + GAMMA_BAR) / 2.0
    if not np.allclose(linewidth_at_res, expectation, atol=1e-10):
        raise AssertionError("Resonance linewidth mismatch")

    return max_err, split, linewidth_at_res


def figure_anticrossing(delta, fm, lp, up, mag_lp, mag_up):
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.8))
    a, b = axs
    a.plot(delta, lp, label="LP (hybrid)", lw=2.1)
    a.plot(delta, up, label="UP (hybrid)", lw=2.1)
    a.plot(delta, np.zeros_like(delta), "k--", alpha=0.55, lw=1.0, label="Bare cavity")
    a.plot(delta, fm, "k:", alpha=0.7, lw=1.2, label="Bare magnon")
    a.axvline(0, ls="--", color="gray", alpha=0.45)
    a.set_xlabel(r"Bare detuning $(\omega_c-\omega_m)/2\pi$ (MHz)")
    a.set_ylabel(r"Relative eigenfrequency $(\omega-\omega_c)/2\pi$ (MHz)")
    a.set_title("Coherent coupling: avoided crossing")
    a.grid(alpha=0.2)
    a.legend(fontsize=8, loc="best")

    b.plot(delta, mag_lp, label="LP: magnon fraction", lw=2.1)
    b.plot(delta, mag_up, label="UP: magnon fraction", lw=2.1)
    b.axvline(0, ls="--", color="gray", alpha=0.55)
    b.axvline(DELTA_REF, ls=":", color="black", alpha=0.55,
              label=r"Reference $\Delta_0/2\pi=149$ MHz")
    b.set_xlabel(r"Bare detuning $(\omega_c-\omega_m)/2\pi$ (MHz)")
    b.set_ylabel("Magnon Hopfield weight")
    b.set_ylim(-0.05, 1.05)
    b.set_title("Polariton composition (no damping)")
    b.grid(alpha=0.2)
    b.legend(fontsize=8, loc="best")

    fig.suptitle("Experiment G1: LP/UP frequencies and hybrid composition", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "g1_linear_anticrossing.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out


def figure_damped(delta, lp, up, damped):
    d_lp = damped[:, 0]
    d_up = damped[:, 1]
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 4.8))
    a, b = axs
    a.plot(delta, d_lp.real, label="LP (with damping)", lw=2)
    a.plot(delta, d_up.real, label="UP (with damping)", lw=2)
    a.plot(delta, lp, "k--", alpha=0.35, label="Hermitian LP/UP", lw=1.2)
    a.plot(delta, up, "k--", alpha=0.35, lw=1.2)
    a.axvline(0, ls=":", color="gray")
    a.set_xlabel(r"Bare detuning $(\omega_c-\omega_m)/2\pi$ (MHz)")
    a.set_ylabel(r"Relative $\operatorname{Re}(\tilde\omega-\omega_c)/2\pi$ (MHz)")
    a.set_title("Real parts of damped eigenfrequencies")
    a.grid(alpha=0.2)
    a.legend(fontsize=8)

    a_lp_width = -2.0 * d_lp.imag
    a_up_width = -2.0 * d_up.imag
    b.plot(delta, a_lp_width, label="LP linewidth", lw=2)
    b.plot(delta, a_up_width, label="UP linewidth", lw=2)
    b.axhline((KAPPA_BAR + GAMMA_BAR) / 2.0, ls=":", color="gray",
              label="Resonance: 10.65 MHz")
    b.axvline(0, ls="--", color="gray", alpha=0.5)
    b.set_xlabel(r"Bare detuning $(\omega_c-\omega_m)/2\pi$ (MHz)")
    b.set_ylabel(r"Effective linewidth $-2\operatorname{Im}(\tilde\omega)/2\pi$ (MHz)")
    b.set_title("Mode linewidths from complex eigenvalues")
    b.grid(alpha=0.2)
    b.legend(fontsize=8)
    fig.suptitle("Experiment G1: Including cavity and magnon losses", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "g1_linear_damped_modes.png"
    fig.savefig(out, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    delta = np.linspace(DELTA_MIN, DELTA_MAX, N_POINTS)
    fm, lp, up, mag_lp, mag_up = analytic_modes(delta)
    damped = eig_modes(delta, with_damping=True)
    max_err, split, at_res_width = validate(delta, lp, up, mag_lp, mag_up, damped)

    write_csv(DATA_DIR / "g1_linear_modes.csv",
              ["delta_c_minus_m_MHz", "bare_cavity_offset_MHz", "bare_magnon_offset_MHz",
               "LP_offset_MHz", "UP_offset_MHz", "LP_magnon_weight", "UP_magnon_weight"],
              [delta, np.zeros_like(delta), fm, lp, up, mag_lp, mag_up])
    write_csv(DATA_DIR / "g1_damped_modes.csv",
              ["delta_c_minus_m_MHz", "LP_real_offset_MHz", "UP_real_offset_MHz",
               "LP_full_linewidth_MHz", "UP_full_linewidth_MHz"],
              [delta, damped[:, 0].real, damped[:, 1].real,
               -2 * damped[:, 0].imag, -2 * damped[:, 1].imag])

    f1 = figure_anticrossing(delta, fm, lp, up, mag_lp, mag_up)
    f2 = figure_damped(delta, lp, up, damped)
    _, lpr, upr, mag_lpr, mag_upr = analytic_modes(np.array([DELTA_REF]))
    damping_split = float(damped[len(delta)//2, 1].real - damped[len(delta)//2, 0].real)

    print("=" * 66)
    print("Experiment G1: linear cavity-magnon anticrossing")
    print("=" * 66)
    print(f"g_m/(2pi)={G_BAR:.3f} MHz; kappa/(2pi)={KAPPA_BAR:.3f} MHz; gamma_m/(2pi)={GAMMA_BAR:.3f} MHz")
    print("The vertical axis uses f-f_c; absolute f_c is NOT assigned.")
    print(f"Hermitian minimum gap at resonance: {split:.6f} MHz (expected {2*G_BAR:.6f})")
    print(f"Damped real-frequency gap at resonance: {damping_split:.6f} MHz")
    print(f"Resonance full linewidths [LP, UP]: {at_res_width[0]:.6f}, {at_res_width[1]:.6f} MHz")
    print(f"At bare detuning +{DELTA_REF:.0f} MHz: LP magnon weight={mag_lpr[0]:.6f}; UP magnon weight={mag_upr[0]:.6f}")
    print(f"Independent diagonalization maximal absolute error: {max_err:.3e} MHz")
    print(f"CSV: {DATA_DIR / 'g1_linear_modes.csv'}")
    print(f"CSV: {DATA_DIR / 'g1_damped_modes.csv'}")
    print(f"Figure: {f1}")
    print(f"Figure: {f2}")
    print("Experiment G1 completed successfully.")


if __name__ == "__main__":
    main()
