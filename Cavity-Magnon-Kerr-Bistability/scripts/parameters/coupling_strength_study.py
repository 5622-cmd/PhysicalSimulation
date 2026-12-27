"""Experiment F3: coupling-strength effects on Kerr steady-state bistability.

Run from the repository root:

    python -m scripts.parameters.coupling_strength_study

Two controlled scans are compared:
  1. FIXED_BARE: delta_c and delta_m fixed while g_m changes.
  2. FIXED_EFFECTIVE: delta_m adjusted to hold Delta_eff fixed as g_m changes.

At every sampled (g_m, drive power), all nonnegative steady roots are
reconstructed and tested with the full 4x4 real Jacobian. These are LOCAL
LINEAR stability results; this program does not run time-dependent sweeps.
All model values are dimensionless, not measurements of a particular YIG.

Only new f3_* files are written. Earlier experiments remain untouched.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import numpy as np

from scripts.bistability_steady_state import (
    Parameters,
    effective_parameters,
    fold_points,
    jacobian,
    positive_real_roots,
    reconstruct_amplitudes,
    write_csv,
)


BASE = Parameters()
REFERENCE_DELTA_EFF = effective_parameters(BASE)[0]
REFERENCE_POWER = 0.363854346837
STABILITY_TOLERANCE = 1e-8

MODE_FIXED_BARE = "fixed_bare_detuning"
MODE_FIXED_EFFECTIVE = "compensated_effective_detuning"

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "processed" / "parameter_study"
FIGURE_DIR = PROJECT_ROOT / "figures" / "parameter_study"


@dataclass(frozen=True)
class Sweep:
    name: str
    coupling_values: np.ndarray
    drive_powers: np.ndarray
    label: str


SWEEPS = (
    Sweep(
        name=MODE_FIXED_BARE,
        coupling_values=np.linspace(0.0, 2.0, 121),
        drive_powers=np.linspace(0.0, 5.3, 251),
        label="Original magnon detuning fixed",
    ),
    Sweep(
        name=MODE_FIXED_EFFECTIVE,
        coupling_values=np.linspace(0.0, 4.8, 161),
        drive_powers=np.linspace(0.0, 1.85, 251),
        label="Effective detuning compensated",
    ),
)


def cavity_denominator() -> float:
    return BASE.delta_c**2 + (BASE.kappa / 2.0) ** 2


def compensated_magnon_detuning(g_m: float) -> float:
    """Choose bare delta_m so Delta_eff stays at its F1/F2 reference value."""
    cavity_shift = g_m**2 * BASE.delta_c / cavity_denominator()
    return REFERENCE_DELTA_EFF + cavity_shift


def parameters_at_g(mode: str, g_m: float) -> Parameters:
    if mode == MODE_FIXED_BARE:
        delta_m = BASE.delta_m
    elif mode == MODE_FIXED_EFFECTIVE:
        delta_m = compensated_magnon_detuning(g_m)
    else:
        raise ValueError(f"Unknown coupling-control mode: {mode}")
    return replace(BASE, delta_m=float(delta_m), g_m=float(g_m))


def physical_folds(params: Parameters) -> dict | None:
    delta_eff, gamma_eff = effective_parameters(params)
    if params.K == 0 or params.K * delta_eff >= 0:
        return None
    if 4.0 * delta_eff**2 <= 3.0 * gamma_eff**2:
        return None
    return fold_points(params)


def compensated_cusp_g() -> float:
    """Exact collision of the two folds for fixed effective detuning."""
    critical_gamma = 2 * abs(REFERENCE_DELTA_EFF) / np.sqrt(3.0)
    numerator = (critical_gamma - BASE.gamma_m) * cavity_denominator()
    if numerator < 0:
        raise ValueError("No positive critical g for these reference parameters")
    return float(np.sqrt(numerator / BASE.kappa))


def count_roots_and_stable(params: Parameters, power: float) -> tuple[int, int, int]:
    occupations = positive_real_roots(power, params)
    if not occupations:
        raise AssertionError(f"No nonnegative root at P={power}")
    n_stable = 0
    n_marginal = 0
    for x in occupations:
        A, B = reconstruct_amplitudes(x, power, params)
        eigs = np.linalg.eigvals(jacobian(A, B, params))
        dominant_real = float(max(eigs.real))
        if dominant_real < -STABILITY_TOLERANCE:
            n_stable += 1
        elif abs(dominant_real) <= STABILITY_TOLERANCE:
            n_marginal += 1
    return len(occupations), n_stable, n_marginal


def validate_reference_and_cusp() -> None:
    for mode in (MODE_FIXED_BARE, MODE_FIXED_EFFECTIVE):
        params = parameters_at_g(mode, BASE.g_m)
        if abs(params.delta_m - BASE.delta_m) > 1e-12:
            raise AssertionError(f"Reference bare detuning mismatch: {mode}")
        if count_roots_and_stable(params, REFERENCE_POWER)[:2] != (3, 2):
            raise AssertionError(f"Reference states mismatch: {mode}")
    g_critical = compensated_cusp_g()
    if physical_folds(parameters_at_g(MODE_FIXED_EFFECTIVE, g_critical - 0.01)) is None:
        raise AssertionError("Expected two folds below compensated critical g")
    if physical_folds(parameters_at_g(MODE_FIXED_EFFECTIVE, g_critical + 0.01)) is not None:
        raise AssertionError("Unexpected folds above compensated critical g")


def calculate_maps(grid_path: Path) -> tuple[dict[str, dict], list[dict]]:
    maps: dict[str, dict] = {}
    summaries: list[dict] = []
    with grid_path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow((
            "scan_mode", "g_m", "delta_m", "delta_eff", "gamma_eff",
            "drive_power", "number_of_roots", "number_of_stable_equilibria",
            "number_of_marginal_roots", "in_analytic_three_root_interval",
        ))
        for sweep in SWEEPS:
            print(f"Scanning {sweep.name}: {len(sweep.coupling_values)} couplings x "
                  f"{len(sweep.drive_powers)} drive powers...", flush=True)
            shape = (len(sweep.drive_powers), len(sweep.coupling_values))
            roots_map = np.zeros(shape, dtype=np.uint8)
            stable_map = np.zeros(shape, dtype=np.uint8)
            marginal_map = np.zeros(shape, dtype=np.uint8)

            for j, g_m in enumerate(sweep.coupling_values):
                params = parameters_at_g(sweep.name, float(g_m))
                delta_eff, gamma_eff = effective_parameters(params)
                folds = physical_folds(params)

                for i, power in enumerate(sweep.drive_powers):
                    n_roots, n_stable, n_marginal = count_roots_and_stable(
                        params, float(power)
                    )
                    if n_roots not in (1, 2, 3):
                        raise AssertionError("Unexpected number of cubic roots")
                    in_three_root_window = (
                        folds is not None
                        and folds["power_min"] < power < folds["power_max"]
                    )
                    if (n_roots == 3) != in_three_root_window:
                        distance_to_fold = (
                            min(abs(power - folds["power_min"]),
                                abs(power - folds["power_max"]))
                            if folds is not None else float("inf")
                        )
                        # Exact fold samples may be represented as 1 or 2 roots.
                        if distance_to_fold > 1e-8:
                            raise AssertionError(
                                f"Cubic/fold mismatch: {sweep.name}, g={g_m}, P={power}"
                            )
                    roots_map[i, j] = n_roots
                    stable_map[i, j] = n_stable
                    marginal_map[i, j] = n_marginal
                    writer.writerow((
                        sweep.name, f"{g_m:.12g}", f"{params.delta_m:.12g}",
                        f"{delta_eff:.12g}", f"{gamma_eff:.12g}",
                        f"{power:.12g}", n_roots, n_stable, n_marginal,
                        int(in_three_root_window),
                    ))

                three_root = roots_map[:, j] == 3
                two_stable = three_root & (stable_map[:, j] >= 2)
                sampled_stable_powers = sweep.drive_powers[two_stable]
                sample_count = int(three_root.sum())
                stable_count = int(two_stable.sum())
                summaries.append({
                    "scan_mode": sweep.name,
                    "g_m": float(g_m),
                    "delta_m": params.delta_m,
                    "delta_eff": delta_eff,
                    "gamma_eff": gamma_eff,
                    "analytic_two_positive_folds": folds is not None,
                    "analytic_power_fold_min": None if folds is None else folds["power_min"],
                    "analytic_power_fold_max": None if folds is None else folds["power_max"],
                    "analytic_power_window_width": (
                        0.0 if folds is None else folds["power_max"] - folds["power_min"]
                    ),
                    "sampled_three_root_power_points": sample_count,
                    "sampled_two_stable_power_points": stable_count,
                    "sampled_two_stable_fraction": (
                        None if sample_count == 0 else stable_count / sample_count
                    ),
                    "sampled_two_stable_min_power": (
                        None if stable_count == 0 else float(sampled_stable_powers.min())
                    ),
                    "sampled_two_stable_max_power": (
                        None if stable_count == 0 else float(sampled_stable_powers.max())
                    ),
                    "sampled_zero_stable_power_points": int((stable_map[:, j] == 0).sum()),
                })
            maps[sweep.name] = {
                "roots": roots_map,
                "stable": stable_map,
                "marginal": marginal_map,
                "g_values": sweep.coupling_values,
                "powers": sweep.drive_powers,
            }
    return maps, summaries


def fold_arrays(mode: str, gs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    lower = np.full(gs.shape, np.nan)
    upper = np.full(gs.shape, np.nan)
    for i, g in enumerate(gs):
        folds = physical_folds(parameters_at_g(mode, float(g)))
        if folds is not None:
            lower[i] = folds["power_min"]
            upper[i] = folds["power_max"]
    return lower, upper


def plot_fold_windows(path: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), constrained_layout=True)
    g_bare = np.linspace(0, 2.0, 350)
    g_comp = np.linspace(0, 4.8, 500)
    gcrit = compensated_cusp_g()

    bare_delta = np.array([effective_parameters(parameters_at_g(MODE_FIXED_BARE, g))[0]
                           for g in g_bare])
    comp_delta = np.array([effective_parameters(parameters_at_g(MODE_FIXED_EFFECTIVE, g))[0]
                           for g in g_comp])
    bare_gamma = np.array([effective_parameters(parameters_at_g(MODE_FIXED_BARE, g))[1]
                           for g in g_bare])
    comp_gamma = np.array([effective_parameters(parameters_at_g(MODE_FIXED_EFFECTIVE, g))[1]
                           for g in g_comp])

    ax = axes[0, 0]
    ax.plot(g_bare, bare_delta, color="tab:blue", label="Bare detunings fixed")
    ax.plot(g_comp, comp_delta, color="tab:orange", label="Delta_eff compensated")
    ax.scatter([BASE.g_m], [REFERENCE_DELTA_EFF], s=42, c="black", zorder=5)
    ax.set_title("Effective detuning changes with coupling")
    ax.set_xlabel("Coupling g_m")
    ax.set_ylabel("Effective detuning Delta_eff")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.25)

    ax = axes[0, 1]
    ax.plot(g_comp, comp_gamma, color="tab:green", label="Gamma_eff (both controls)")
    ax.axhline(2 * abs(REFERENCE_DELTA_EFF) / np.sqrt(3), color="tab:red",
               linestyle="--", label="Cusp linewidth at fixed Delta_eff")
    ax.axvline(gcrit, color="black", linestyle=":", label=f"g_critical={gcrit:.4f}")
    ax.set_title("Coupling increases effective damping")
    ax.set_xlabel("Coupling g_m")
    ax.set_ylabel("Effective linewidth Gamma_eff")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    for ax, mode, gs, title, color in (
        (axes[1, 0], MODE_FIXED_BARE, g_bare,
         "Fixed original magnon detuning", "tab:blue"),
        (axes[1, 1], MODE_FIXED_EFFECTIVE, g_comp,
         "Compensated effective detuning", "tab:orange"),
    ):
        low, high = fold_arrays(mode, gs)
        valid = np.isfinite(low)
        ax.fill_between(gs, low, high, where=valid, color=color, alpha=0.18,
                        label="Three-positive-root power interval")
        ax.plot(gs, low, color=color, label="Fold 2: local minimum power")
        ax.plot(gs, high, color=color, linestyle="--",
                label="Fold 1: local maximum power")
        ax.scatter([BASE.g_m], [REFERENCE_POWER], color="black", marker="*", s=90,
                   label="Original reference", zorder=6)
        if mode == MODE_FIXED_EFFECTIVE:
            ax.axvline(gcrit, color="black", linestyle=":",
                       label=f"Fold merger: g={gcrit:.4f}")
        ax.set_title(title)
        ax.set_xlabel("Coupling g_m")
        ax.set_ylabel("Drive power P")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    fig.suptitle("Experiment F3: Coupling changes detuning, damping and fold windows",
                 fontsize=15)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_coupling_maps(maps: dict[str, dict], path: Path) -> None:
    root_cmap = ListedColormap(["#eeeeee", "#f6c56e", "#8468b4"])
    root_norm = BoundaryNorm([0.5, 1.5, 2.5, 3.5], root_cmap.N)
    stable_cmap = ListedColormap(["#d95959", "#eeeeee", "#419f82", "#1c5783"])
    stable_norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], stable_cmap.N)
    fig, axes = plt.subplots(2, 2, figsize=(14.5, 9.4), constrained_layout=True)
    im_roots = None
    im_stable = None

    for col, sweep in enumerate(SWEEPS):
        gs = sweep.coupling_values
        powers = sweep.drive_powers
        dg = float(gs[1] - gs[0])
        dp = float(powers[1] - powers[0])
        extent = (float(gs[0] - dg / 2), float(gs[-1] + dg / 2),
                  float(powers[0] - dp / 2), float(powers[-1] + dp / 2))
        data = maps[sweep.name]
        ax = axes[0, col]
        im_roots = ax.imshow(data["roots"], origin="lower", extent=extent,
                             aspect="auto", interpolation="nearest",
                             cmap=root_cmap, norm=root_norm)
        ax.set_title(f"Nonnegative steady roots: {sweep.label}", fontsize=11)
        ax = axes[1, col]
        im_stable = ax.imshow(data["stable"], origin="lower", extent=extent,
                              aspect="auto", interpolation="nearest",
                              cmap=stable_cmap, norm=stable_norm)
        ax.set_title(f"Stable equilibria: {sweep.label}", fontsize=11)

        smooth_g = np.linspace(float(gs[0]), float(gs[-1]), 700)
        pmin, pmax = fold_arrays(sweep.name, smooth_g)
        for row in range(2):
            ax = axes[row, col]
            ax.plot(smooth_g, pmin, color="black", linestyle=":", linewidth=1.2)
            ax.plot(smooth_g, pmax, color="black", linestyle=":", linewidth=1.2)
            ax.scatter([BASE.g_m], [REFERENCE_POWER], marker="*", s=110,
                       facecolor="yellow", edgecolor="black", zorder=5)
            ax.set_xlim(float(gs[0]), float(gs[-1]))
            ax.set_ylim(float(powers[0]), float(powers[-1]))
            ax.set_ylabel("Drive power P")
            ax.grid(alpha=0.10)
        axes[1, col].set_xlabel("Coupling strength g_m")
        if sweep.name == MODE_FIXED_EFFECTIVE:
            gcrit = compensated_cusp_g()
            for row in range(2):
                axes[row, col].axvline(gcrit, color="tab:red", linestyle="--",
                                       linewidth=1.0, alpha=0.8)

    fig.colorbar(im_roots, ax=list(axes[0, :]), ticks=[1, 2, 3],
                 label="Number of nonnegative steady roots", shrink=0.85)
    fig.colorbar(im_stable, ax=list(axes[1, :]), ticks=[0, 1, 2, 3],
                 label="Number of linearly stable equilibria", shrink=0.85)
    fig.suptitle("Experiment F3: Coupling-drive root and Jacobian stability maps",
                 fontsize=15)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    print("=" * 70)
    print("Experiment F3: cavity-magnon coupling-strength study")
    print("Fixed bare detuning versus compensated effective detuning")
    print("=" * 70)
    validate_reference_and_cusp()

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    grid_path = DATA_DIR / "f3_coupling_grid.csv"
    summary_path = DATA_DIR / "f3_coupling_summary.csv"
    folds_figure = FIGURE_DIR / "f3_coupling_fold_windows.png"
    maps_figure = FIGURE_DIR / "f3_coupling_phase_maps.png"

    maps, rows = calculate_maps(grid_path)
    write_csv(summary_path, rows)
    plot_fold_windows(folds_figure)
    plot_coupling_maps(maps, maps_figure)

    print(f"Compensated-detuning fold merger at g={compensated_cusp_g():.12f}")
    print(f"Fixed original detunings have two folds over g in [0, 2].")
    for sweep in SWEEPS:
        data = maps[sweep.name]
        print(f"{sweep.name}: cells={data['roots'].size}, "
              f"three roots={np.count_nonzero(data['roots'] == 3)}, "
              f"two stable={np.count_nonzero(data['stable'] >= 2)}, "
              f"zero stable={np.count_nonzero(data['stable'] == 0)}")
    print("Reference F1/F2 steady states reproduced; analytic folds verified.")
    print("Stability describes ONLY local linear stability of fixed points.")
    print(f"Grid CSV: {grid_path}")
    print(f"Summary CSV: {summary_path}")
    print(f"Fold figure: {folds_figure}")
    print(f"Phase-map figure: {maps_figure}")
    print("Experiment F3 completed successfully.")


if __name__ == "__main__":
    main()
