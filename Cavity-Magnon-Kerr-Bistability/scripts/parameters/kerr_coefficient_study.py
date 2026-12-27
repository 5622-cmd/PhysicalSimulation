"""Experiment F1: Kerr sign, magnitude, and bistability under detuning changes.

Run from the repository root:

    python -m scripts.parameters.kerr_coefficient_study

This file adds only new F1 outputs; it does not modify the A--E4 scripts,
data, figures, or reports. All model values are dimensionless examples.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from scripts.bistability_steady_state import (
    Parameters,
    classify_stability,
    effective_parameters,
    fold_points,
    jacobian,
    positive_real_roots,
    reconstruct_amplitudes,
    response_function,
    write_csv,
)


BASE = Parameters()
K_VALUES = (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0)
REFERENCE_POWER = 0.363854346837
X_GRID = np.linspace(0.0, 3.2, 1001)

ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = ROOT / "data" / "processed" / "parameter_study"
FIGURE_DIR = ROOT / "figures" / "parameter_study"


def mirrored_parameters(base: Parameters) -> Parameters:
    """Reflect Delta_eff about zero while retaining cavity parameters.

    Delta_eff = delta_m - g_m**2 * delta_c / D_c.
    The required physical magnon detuning is therefore *not* just -delta_m.
    """
    delta_eff, _ = effective_parameters(base)
    denominator = base.delta_c**2 + (base.kappa / 2.0) ** 2
    cavity_shift = base.g_m**2 * base.delta_c / denominator
    return replace(base, delta_m=-delta_eff + cavity_shift)


def stationary_residual(x: float, power: float, params: Parameters) -> float:
    """Check reconstructed (A,B) against both original complex equations."""
    A, B = reconstruct_amplitudes(x, power, params)
    drive = np.sqrt(power)
    rhs_a = -(params.kappa / 2 + 1j * params.delta_c) * A - 1j * params.g_m * B
    rhs_b = (
        -(params.gamma_m / 2 + 1j * (params.delta_m + 2 * params.K * abs(B) ** 2)) * B
        - 1j * params.g_m * A
        - 1j * drive
    )
    return float(max(abs(rhs_a), abs(rhs_b)))


def make_cases() -> list[tuple[str, Parameters]]:
    mirrored = mirrored_parameters(BASE)
    fully_reversed = replace(
        BASE, delta_c=-BASE.delta_c, delta_m=-BASE.delta_m
    )
    return [
        ("original_negative_detuning", replace(BASE, K=K))
        for K in K_VALUES
    ] + [
        ("mirrored_positive_detuning", replace(mirrored, K=K))
        for K in K_VALUES
    ] + [
        ("full_detuning_reversal", replace(fully_reversed, K=K))
        for K in K_VALUES
    ]


def compute_data() -> tuple[list[dict], list[dict], list[dict]]:
    summary_rows: list[dict] = []
    curve_rows: list[dict] = []
    stability_rows: list[dict] = []

    for case_name, params in make_cases():
        delta_eff, gamma_eff = effective_parameters(params)
        fold_condition = (
            params.K != 0.0
            and params.K * delta_eff < 0.0
            and 4 * delta_eff**2 > 3 * gamma_eff**2
        )
        folds = fold_points(params) if fold_condition else None

        roots_ref = positive_real_roots(REFERENCE_POWER, params)
        for x in roots_ref:
            # The response relation and BOTH original steady-state ODEs must agree.
            error = abs(response_function(x, params) - REFERENCE_POWER)
            residual = stationary_residual(x, REFERENCE_POWER, params)
            if error > 1e-10 or residual > 1e-10:
                raise AssertionError(
                    f"Steady-state reconstruction failed: {case_name}, K={params.K}, "
                    f"response error={error}, ODE residual={residual}"
                )

        midpoint_status = "not_applicable"
        if folds is not None:
            midpoint_power = (folds["power_min"] + folds["power_max"]) / 2.0
            roots_mid = positive_real_roots(midpoint_power, params)
            if len(roots_mid) != 3:
                raise AssertionError(f"Expected three roots: {case_name}, K={params.K}")
            statuses = []
            for idx, x in enumerate(roots_mid):
                A, B = reconstruct_amplitudes(x, midpoint_power, params)
                status, eigs = classify_stability(A, B, params)
                statuses.append(status)
                stability_rows.append({
                    "case": case_name,
                    "delta_m": params.delta_m,
                    "delta_eff": delta_eff,
                    "K": params.K,
                    "power_midpoint": midpoint_power,
                    "branch": ("low", "middle", "high")[idx],
                    "occupation": x,
                    "max_real_eigenvalue": float(max(eigs.real)),
                    "stability": status,
                    "ode_residual": stationary_residual(x, midpoint_power, params),
                })
            midpoint_status = "/".join(statuses)

        summary_rows.append({
            "case": case_name,
            "delta_m": params.delta_m,
            "delta_eff": delta_eff,
            "gamma_eff": gamma_eff,
            "K": params.K,
            "two_positive_folds": fold_condition,
            "x_fold_max": None if folds is None else folds["x_fold_1"],
            "x_fold_min": None if folds is None else folds["x_fold_2"],
            "power_max": None if folds is None else folds["power_max"],
            "power_min": None if folds is None else folds["power_min"],
            "bistable_power_width": None if folds is None else folds["power_max"] - folds["power_min"],
            "root_count_at_reference_power": len(roots_ref),
            "midpoint_jacobian_status_low_middle_high": midpoint_status,
        })
        for x in X_GRID:
            curve_rows.append({
                "case": case_name,
                "delta_eff": delta_eff,
                "K": params.K,
                "occupation": float(x),
                "drive_power": float(response_function(float(x), params)),
            })

    return summary_rows, curve_rows, stability_rows


def validate_sign_symmetry() -> None:
    """The reduced occupation response is invariant under (K,Delta)->(-K,-Delta)."""
    mirrored = mirrored_parameters(BASE)
    original_delta, original_gamma = effective_parameters(BASE)
    mirror_delta, mirror_gamma = effective_parameters(mirrored)
    assert np.isclose(original_delta, -mirror_delta, atol=2e-14)
    assert np.isclose(original_gamma, mirror_gamma, atol=2e-14)

    for abs_k in (0.5, 1.0, 2.0):
        positive = replace(BASE, K=abs_k)
        negative = replace(mirrored, K=-abs_k)
        fully_reversed = replace(
            BASE, delta_c=-BASE.delta_c, delta_m=-BASE.delta_m, K=-abs_k
        )
        for x in (0.0, 0.2, 1.0, 2.5):
            assert np.isclose(
                response_function(x, positive),
                response_function(x, negative),
                atol=1e-12,
            )
            assert np.isclose(
                response_function(x, positive),
                response_function(x, fully_reversed),
                atol=1e-12,
            )
        folds_pos = fold_points(positive)
        folds_neg = fold_points(negative)
        for key in ("x_fold_1", "x_fold_2", "power_max", "power_min"):
            assert np.isclose(folds_pos[key], folds_neg[key], atol=1e-12)
        # Full detuning + Kerr reversal also preserves all Jacobian eigenvalues.
        drive_power = (folds_pos["power_min"] + folds_pos["power_max"]) / 2
        for x in positive_real_roots(drive_power, positive):
            A_pos, B_pos = reconstruct_amplitudes(x, drive_power, positive)
            A_neg, B_neg = reconstruct_amplitudes(x, drive_power, fully_reversed)
            assert np.isclose(A_neg, np.conjugate(A_pos), atol=1e-12)
            assert np.isclose(B_neg, -np.conjugate(B_pos), atol=1e-12)
            spectrum_pos = np.linalg.eigvals(jacobian(A_pos, B_pos, positive))
            spectrum_neg = np.linalg.eigvals(jacobian(A_neg, B_neg, fully_reversed))
            assert np.allclose(np.sort(spectrum_pos.real), np.sort(spectrum_neg.real), atol=1e-10)
            assert np.allclose(np.sort(spectrum_pos.imag), np.sort(spectrum_neg.imag), atol=1e-10)


def plot_results(summary: list[dict], output_path: Path) -> None:
    cmap = plt.get_cmap("coolwarm")
    colors = {K: cmap((K + 2) / 4) for K in K_VALUES}
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.3), constrained_layout=True)

    for ax, case_name, title in (
        (axes[0, 0], "original_negative_detuning", "Fixed negative effective detuning"),
        (axes[0, 1], "mirrored_positive_detuning", "Mirrored positive effective detuning"),
    ):
        for K in K_VALUES:
            matching = next(
                row for row in summary if row["case"] == case_name and row["K"] == K
            )
            # Vectorized expression follows precisely the imported model function.
            delta_eff = matching["delta_eff"]
            gamma_eff = matching["gamma_eff"]
            powers = X_GRID * ((delta_eff + 2 * K * X_GRID) ** 2 + (gamma_eff / 2) ** 2)
            ax.plot(
                X_GRID, powers, color=colors[K],
                linestyle="--" if K < 0 else "-",
                linewidth=1.8 if K != 0 else 2.4,
                label=f"K = {K:g}",
            )
            if K == (1.0 if case_name == "original_negative_detuning" else -1.0):
                ax.scatter(
                    [matching["x_fold_max"], matching["x_fold_min"]],
                    [matching["power_max"], matching["power_min"]],
                    color=colors[K], edgecolor="black", s=35, zorder=5,
                )
        ax.set_xlim(0, 3.2)
        ax.set_ylim(0, 1.65)
        ax.set_xlabel("Magnon occupation  x = |B|²")
        ax.set_ylabel("Drive power  P = |Omega_d|²")
        ax.set_title(title)
        ax.grid(alpha=0.25)
        ax.legend(ncol=2, fontsize=8)

    # For matched signs, the folds follow exact 1/|K| scaling at fixed Delta_eff.
    k_magnitudes = [0.5, 1.0, 2.0]
    pmax = []
    pmin = []
    xmax = []
    xmin = []
    for K in k_magnitudes:
        row = next(
            row for row in summary
            if row["case"] == "original_negative_detuning" and row["K"] == K
        )
        pmax.append(row["power_max"])
        pmin.append(row["power_min"])
        xmax.append(row["x_fold_max"])
        xmin.append(row["x_fold_min"])

    ax = axes[1, 0]
    ax.plot(k_magnitudes, pmax, "o-", label="Local maximum power (Fold 1)")
    ax.plot(k_magnitudes, pmin, "s-", label="Local minimum power (Fold 2)")
    ax.set_title("Fold powers vs Kerr magnitude (matched signs)")
    ax.set_xlabel("|K|")
    ax.set_ylabel("Drive power P at fold")
    ax.set_xticks(k_magnitudes)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)

    ax = axes[1, 1]
    ax.plot(k_magnitudes, xmax, "o-", label="Fold 1 occupation")
    ax.plot(k_magnitudes, xmin, "s-", label="Fold 2 occupation")
    ax.set_title("Fold occupations vs Kerr magnitude (matched signs)")
    ax.set_xlabel("|K|")
    ax.set_ylabel("Magnon occupation x at fold")
    ax.set_xticks(k_magnitudes)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=9)

    fig.suptitle("Experiment F1: Kerr sign, strength and steady-state folds", fontsize=15)
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_stability_comparison(output_path: Path) -> tuple[list[dict], list[dict]]:
    """Inspect whether identical cubic S-curves imply identical two-mode stability."""
    configs = [
        ("Original: K=+1, Delta_eff<0", BASE),
        ("Effective detuning mirrored: K=-1", replace(mirrored_parameters(BASE), K=-1.0)),
        ("Both detunings reversed: K=-1", replace(
            BASE, delta_c=-BASE.delta_c, delta_m=-BASE.delta_m, K=-1.0
        )),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), sharex=True, sharey=True,
                             constrained_layout=True)
    rows: list[dict] = []
    crossing_rows: list[dict] = []
    branch_colors = ("tab:blue", "tab:orange", "tab:green")
    branch_names = ("low", "middle", "high")
    for ax, (title, params) in zip(axes, configs):
        folds = fold_points(params)
        powers = np.linspace(
            folds["power_min"] + 0.001 * (folds["power_max"] - folds["power_min"]),
            folds["power_max"] - 0.001 * (folds["power_max"] - folds["power_min"]),
            301,
        )
        spectra = {branch: [] for branch in branch_names}
        for power in powers:
            roots = positive_real_roots(float(power), params)
            if len(roots) != 3:
                raise AssertionError(f"Expected 3 roots for power {power}, config {title}")
            for idx, x in enumerate(roots):
                A, B = reconstruct_amplitudes(x, float(power), params)
                eigenvalues = np.linalg.eigvals(jacobian(A, B, params))
                dominant = eigenvalues[np.argmax(eigenvalues.real)]
                branch = branch_names[idx]
                spectra[branch].append(float(dominant.real))
                rows.append({
                    "configuration": title,
                    "drive_power": float(power),
                    "branch": branch,
                    "occupation": float(x),
                    "max_real_eigenvalue": float(dominant.real),
                    "dominant_eigenvalue_imag": float(dominant.imag),
                })
        for branch, color in zip(branch_names, branch_colors):
            ax.plot(powers, spectra[branch], color=color, label=branch, linewidth=1.7)
        if title.startswith("Effective detuning mirrored"):
            high_real = np.asarray(spectra["high"])
            index_pairs = np.flatnonzero(high_real[:-1] * high_real[1:] < 0)
            if len(index_pairs) != 1:
                raise AssertionError("Expected exactly one high-branch stability crossing")

            def dominant_high_eigenvalue(power: float) -> complex:
                high_x = positive_real_roots(power, params)[-1]
                A, B = reconstruct_amplitudes(high_x, power, params)
                eigenvalues = np.linalg.eigvals(jacobian(A, B, params))
                return complex(eigenvalues[np.argmax(eigenvalues.real)])

            idx = int(index_pairs[0])
            threshold = brentq(
                lambda p: dominant_high_eigenvalue(p).real,
                float(powers[idx]), float(powers[idx + 1]), xtol=1e-13,
            )
            eigenvalue_at_threshold = dominant_high_eigenvalue(threshold)
            crossing_rows.append({
                "configuration": title,
                "K": params.K,
                "drive_power_at_linear_instability": threshold,
                "critical_eigenvalue_real": eigenvalue_at_threshold.real,
                "critical_eigenvalue_imag": eigenvalue_at_threshold.imag,
                "interpretation": "oscillatory linear-instability threshold; nonlinear Hopf type not yet verified",
            })
            ax.axvline(threshold, color="purple", linestyle=":", linewidth=1.5,
                       label=f"crossing P={threshold:.4f}")
        ax.axhline(0, color="black", linestyle="--", linewidth=1)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Drive power P")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    axes[0].set_ylabel("Max Re(Jacobian eigenvalues)")
    fig.suptitle("Experiment F1: Three roots do not always imply two stable branches")
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return rows, crossing_rows


def main() -> None:
    print("=" * 64)
    print("Experiment F1: Kerr-coefficient dependence")
    print("Dimensionless two-mode cavity-magnon mean-field model")
    print("=" * 64)

    validate_sign_symmetry()
    summary, curves, stability = compute_data()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    summary_path = DATA_DIR / "f1_kerr_summary.csv"
    curves_path = DATA_DIR / "f1_kerr_response_curves.csv"
    stability_path = DATA_DIR / "f1_kerr_midpoint_stability.csv"
    figure_path = FIGURE_DIR / "f1_kerr_coefficient_study.png"
    spectra_path = DATA_DIR / "f1_kerr_stability_curves.csv"
    crossing_path = DATA_DIR / "f1_kerr_linear_instability.csv"
    stability_figure_path = FIGURE_DIR / "f1_kerr_stability_comparison.png"
    write_csv(summary_path, summary)
    write_csv(curves_path, curves)
    write_csv(stability_path, stability)
    plot_results(summary, figure_path)
    spectral_rows, crossing_rows = plot_stability_comparison(stability_figure_path)
    write_csv(spectra_path, spectral_rows)
    write_csv(crossing_path, crossing_rows)

    original_delta, _ = effective_parameters(BASE)
    mirror_params = mirrored_parameters(BASE)
    mirror_delta, _ = effective_parameters(mirror_params)
    print(f"Original: delta_m={BASE.delta_m:.12f}, Delta_eff={original_delta:.12f}")
    print(f"Mirrored: delta_m={mirror_params.delta_m:.12f}, Delta_eff={mirror_delta:.12f}")
    print("(The mirrored delta_m includes the cavity-induced detuning shift.)")
    print()
    for row in summary:
        if row["K"] not in (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
            continue
        fold_info = (
            f"Pmin={row['power_min']:.9f}, Pmax={row['power_max']:.9f}"
            if row["two_positive_folds"] else "no two positive folds"
        )
        print(f"{row['case']}, K={row['K']:+4g}: {fold_info}; "
              f"roots at reference P={row['root_count_at_reference_power']}; "
              f"midpoint stability={row['midpoint_jacobian_status_low_middle_high']}")
    print()
    print("Symmetry check: (Delta_eff,K) reversal preserves the cubic response.")
    print("Full detuning + Kerr reversal additionally preserves full Jacobian eigenvalues.")
    print("WARNING: the effective-only mirror can have an unstable HIGH branch.")
    print("Three cubic roots are not sufficient to claim dynamical bistability.")
    for row in crossing_rows:
        print(f"Effective-only mirror, high-branch linear-instability threshold: "
              f"P={row['drive_power_at_linear_instability']:.12f}, "
              f"|Im(lambda)|={abs(row['critical_eigenvalue_imag']):.9f}")
    print("This is an oscillatory linear crossing, not a completed nonlinear Hopf analysis.")
    print(f"CSV summary: {summary_path}")
    print(f"CSV curves: {curves_path}")
    print(f"CSV stability: {stability_path}")
    print(f"CSV stability curves: {spectra_path}")
    print(f"CSV linear-instability threshold: {crossing_path}")
    print(f"Figure: {figure_path}")
    print(f"Stability figure: {stability_figure_path}")
    print("Experiment F1 completed successfully.")


if __name__ == "__main__":
    main()
