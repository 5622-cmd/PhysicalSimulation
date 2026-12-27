"""Experiment F2: detuning-drive maps of steady roots and linear stability.

Run from the repository root:

    python -m scripts.parameters.detuning_drive_phase_map

This is a STATIC parameter scan. At each (Delta_eff, drive power), it solves
the steady-state cubic and checks every steady state with the FULL 4x4 real
two-mode Jacobian. It does not integrate the time-dependent ODE or establish
the existence/absence of non-equilibrium attractors.

Only new files named f2_* are written. Parameters are dimensionless examples.
"""

from __future__ import annotations

from dataclasses import replace
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import numpy as np

from scripts.bistability_steady_state import (
    Parameters,
    effective_parameters,
    fold_points,
    positive_real_roots,
    reconstruct_amplitudes,
    jacobian,
    write_csv,
)


BASE = Parameters()
K_VALUES = (1.0, -1.0)
DELTA_VALUES = np.linspace(-2.6, 2.6, 161)
POWER_VALUES = np.linspace(0.0, 1.8, 241)
LINEAR_STABILITY_TOLERANCE = 1e-8
REFERENCE_POWER = 0.363854346837

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "processed" / "parameter_study"
FIGURE_DIR = PROJECT_ROOT / "figures" / "parameter_study"


def magnon_detuning_for_effective(delta_eff: float) -> float:
    """Only delta_m varies; the cavity detuning and all other rates stay fixed."""
    cavity_d = BASE.delta_c**2 + (BASE.kappa / 2) ** 2
    cavity_shift = BASE.g_m**2 * BASE.delta_c / cavity_d
    return delta_eff + cavity_shift


def classify_point(delta_eff: float, power: float, K: float) -> tuple[int, int, int]:
    """Count nonnegative cubic roots, stable equilibria, and marginal roots."""
    params = replace(
        BASE, delta_m=magnon_detuning_for_effective(delta_eff), K=K
    )
    roots = positive_real_roots(power, params)
    if not roots:
        raise AssertionError(f"No nonnegative root for power={power}, delta={delta_eff}")
    stable = 0
    marginal = 0
    for x in roots:
        A, B = reconstruct_amplitudes(x, power, params)
        eigenvalues = np.linalg.eigvals(jacobian(A, B, params))
        max_real = float(max(eigenvalues.real))
        if max_real < -LINEAR_STABILITY_TOLERANCE:
            stable += 1
        elif abs(max_real) <= LINEAR_STABILITY_TOLERANCE:
            marginal += 1
    return len(roots), stable, marginal


def exact_folds(delta_eff: float, K: float) -> dict | None:
    params = replace(BASE, delta_m=magnon_detuning_for_effective(delta_eff), K=K)
    gamma_eff = effective_parameters(params)[1]
    if K * delta_eff >= 0 or 4 * delta_eff**2 <= 3 * gamma_eff**2:
        return None
    return fold_points(params)


def validate_reference_points() -> None:
    """Reproduce the already validated F1 original and effective-mirror tests."""
    base_delta = effective_parameters(BASE)[0]
    cases = (
        (base_delta, 1.0, (3, 2)),
        (-base_delta, -1.0, (3, 1)),
        (0.0, 1.0, (1, 1)),
        (0.0, -1.0, (1, 1)),
    )
    for delta_eff, K, expected in cases:
        actual = classify_point(delta_eff, REFERENCE_POWER, K)
        if actual[:2] != expected:
            raise AssertionError(
                f"F1 reference mismatch: Delta_eff={delta_eff}, K={K}, "
                f"expected {expected}, obtained {actual}"
            )


def compute_maps(csv_path: Path) -> tuple[dict[float, dict], list[dict]]:
    maps: dict[float, dict] = {}
    summary_rows: list[dict] = []
    with csv_path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.writer(file)
        writer.writerow((
            "K", "delta_eff", "delta_m", "drive_power", "number_of_roots",
            "number_of_stable_equilibria", "number_of_marginal_roots",
            "in_analytic_three_root_interval",
        ))

        for K in K_VALUES:
            print(f"Scanning K={K:+g}  ({len(DELTA_VALUES)} detunings x "
                  f"{len(POWER_VALUES)} drive points)...", flush=True)
            roots_map = np.zeros((len(POWER_VALUES), len(DELTA_VALUES)), dtype=np.uint8)
            stable_map = np.zeros_like(roots_map)
            marginal_map = np.zeros_like(roots_map)

            for j, delta_eff in enumerate(DELTA_VALUES):
                params = replace(BASE, delta_m=magnon_detuning_for_effective(float(delta_eff)), K=K)
                folds = exact_folds(float(delta_eff), K)
                for i, power in enumerate(POWER_VALUES):
                    # Reuse the parameters for this detuning to avoid repeated setup.
                    x_roots = positive_real_roots(float(power), params)
                    count_stable = 0
                    count_marginal = 0
                    for x in x_roots:
                        A, B = reconstruct_amplitudes(x, float(power), params)
                        eig = np.linalg.eigvals(jacobian(A, B, params))
                        dominant_real = float(max(eig.real))
                        if dominant_real < -LINEAR_STABILITY_TOLERANCE:
                            count_stable += 1
                        elif abs(dominant_real) <= LINEAR_STABILITY_TOLERANCE:
                            count_marginal += 1

                    count_roots = len(x_roots)
                    if count_roots not in (1, 2, 3):
                        raise AssertionError(f"Unexpected root count: {count_roots}")
                    analytic_triple = (
                        folds is not None
                        and folds["power_min"] < power < folds["power_max"]
                    )
                    if (count_roots == 3) != analytic_triple:
                        # At a fold a double root can be numerically represented
                        # as one/two distinct roots; the sampled grid rarely hits it.
                        boundary_distance = (
                            min(abs(power - folds["power_min"]),
                                abs(power - folds["power_max"]))
                            if folds is not None else float("inf")
                        )
                        if boundary_distance > 1e-8:
                            raise AssertionError(
                                f"Analytical/numerical root-count disagreement at "
                                f"K={K}, Delta={delta_eff}, P={power}"
                            )

                    roots_map[i, j] = count_roots
                    stable_map[i, j] = count_stable
                    marginal_map[i, j] = count_marginal
                    writer.writerow((
                        K, f"{delta_eff:.12g}", f"{params.delta_m:.12g}",
                        f"{power:.12g}", count_roots, count_stable,
                        count_marginal, int(analytic_triple),
                    ))

                # The power width is sampled; keep analytical boundaries separate.
                three_roots = roots_map[:, j] == 3
                two_stable = three_roots & (stable_map[:, j] >= 2)
                sample_count = int(three_roots.sum())
                stable_sample_count = int(two_stable.sum())
                stable_powers = POWER_VALUES[two_stable]
                summary_rows.append({
                    "K": K,
                    "delta_eff": float(delta_eff),
                    "delta_m": params.delta_m,
                    "analytic_fold_power_min": None if folds is None else folds["power_min"],
                    "analytic_fold_power_max": None if folds is None else folds["power_max"],
                    "analytic_three_root_width": 0.0 if folds is None else folds["power_max"] - folds["power_min"],
                    "sampled_three_root_power_points": sample_count,
                    "sampled_two_stable_power_points": stable_sample_count,
                    "sampled_stable_fraction_of_three_root_points": (
                        None if sample_count == 0 else stable_sample_count / sample_count
                    ),
                    "sampled_two_stable_power_min": (
                        None if stable_sample_count == 0 else float(stable_powers.min())
                    ),
                    "sampled_two_stable_power_max": (
                        None if stable_sample_count == 0 else float(stable_powers.max())
                    ),
                    "sampled_zero_stable_power_points": int((stable_map[:, j] == 0).sum()),
                })
            maps[K] = {"roots": roots_map, "stable": stable_map,
                       "marginal": marginal_map}
    return maps, summary_rows


def draw_fold_boundaries(ax: plt.Axes, K: float) -> None:
    delta_dense = np.linspace(float(DELTA_VALUES[0]), float(DELTA_VALUES[-1]), 800)
    positive_delta = []
    pmins = []
    pmaxs = []
    for delta_eff in delta_dense:
        folds = exact_folds(float(delta_eff), K)
        if folds is not None:
            positive_delta.append(delta_eff)
            pmins.append(folds["power_min"])
            pmaxs.append(folds["power_max"])
    ax.plot(positive_delta, pmins, color="black", linestyle=":", linewidth=1.2)
    ax.plot(positive_delta, pmaxs, color="black", linestyle=":", linewidth=1.2)


def plot_phase_maps(maps: dict[float, dict], path: Path) -> None:
    root_cmap = ListedColormap(["#eeeeee", "#f1c56b", "#8364b7"])
    root_norm = BoundaryNorm([0.5, 1.5, 2.5, 3.5], root_cmap.N)
    stable_cmap = ListedColormap(["#d85c59", "#eeeeee", "#419f82", "#194e7d"])
    stable_norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], stable_cmap.N)

    fig, axes = plt.subplots(2, 2, figsize=(14.3, 9.7), constrained_layout=True,
                             sharex=True, sharey=True)
    delta_step = DELTA_VALUES[1] - DELTA_VALUES[0]
    power_step = POWER_VALUES[1] - POWER_VALUES[0]
    extent = (
        DELTA_VALUES[0] - delta_step / 2, DELTA_VALUES[-1] + delta_step / 2,
        POWER_VALUES[0] - power_step / 2, POWER_VALUES[-1] + power_step / 2,
    )
    image_root = None
    image_stable = None
    for col, K in enumerate(K_VALUES):
        ax = axes[0, col]
        image_root = ax.imshow(maps[K]["roots"], extent=extent, origin="lower",
                               interpolation="nearest", aspect="auto",
                               cmap=root_cmap, norm=root_norm)
        ax.set_title(f"Number of real nonnegative steady roots,  K={K:+g}")
        ax = axes[1, col]
        image_stable = ax.imshow(maps[K]["stable"], extent=extent, origin="lower",
                                 interpolation="nearest", aspect="auto",
                                 cmap=stable_cmap, norm=stable_norm)
        ax.set_title(f"Number of linearly stable equilibria,  K={K:+g}")
        for row in range(2):
            axes[row, col].axvline(0, color="#444444", lw=0.7, alpha=0.55)
            draw_fold_boundaries(axes[row, col], K)
            # F1 reference points: original (K>0) and effective-only mirror (K<0).
            marker_delta = effective_parameters(BASE)[0] * (1 if K > 0 else -1)
            axes[row, col].plot([marker_delta], [REFERENCE_POWER], "*", ms=12,
                                markerfacecolor="yellow", markeredgecolor="black")
            axes[row, col].grid(alpha=0.1, linewidth=0.5)
        axes[1, col].set_xlabel("Effective detuning  Delta_eff")
    for ax in axes[:, 0]:
        ax.set_ylabel("Drive power  P = |Omega_d|²")
    for ax in axes.ravel():
        ax.set_xlim(float(DELTA_VALUES[0]), float(DELTA_VALUES[-1]))
        ax.set_ylim(float(POWER_VALUES[0]), float(POWER_VALUES[-1]))

    fig.colorbar(image_root, ax=list(axes[0, :]), ticks=[1, 2, 3],
                 label="Number of nonnegative steady roots", shrink=0.82)
    fig.colorbar(image_stable, ax=list(axes[1, :]), ticks=[0, 1, 2, 3],
                 label="Number of stable equilibria", shrink=0.82)
    fig.suptitle("Experiment F2: Detuning-drive steady-state and stability maps", fontsize=15)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_stable_fraction(summary_rows: list[dict], path: Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.9), constrained_layout=True)
    for K, color, label in (
        (1.0, "tab:blue", "K=+1, negative detuning"),
        (-1.0, "tab:orange", "K=-1, positive detuning"),
    ):
        rows = [row for row in summary_rows if row["K"] == K
                and K * row["delta_eff"] < 0]
        rows.sort(key=lambda row: abs(row["delta_eff"]))
        abscissa = [abs(row["delta_eff"]) for row in rows]
        static_width = [row["analytic_three_root_width"] for row in rows]
        sampled_width = [
            row["sampled_two_stable_power_points"]
            * (POWER_VALUES[1] - POWER_VALUES[0]) for row in rows
        ]
        fraction = [
            (np.nan if row["sampled_stable_fraction_of_three_root_points"] is None
             else row["sampled_stable_fraction_of_three_root_points"])
            for row in rows
        ]
        ax1.plot(abscissa, static_width, linestyle="--", linewidth=1.5,
                 color=color, alpha=0.55, label=f"{label} (analytic 3-root width)")
        ax1.plot(abscissa, sampled_width, color=color, linewidth=1.8,
                 label=f"{label} (sampled 2-stable width)")
        ax2.plot(abscissa, fraction, color=color, linewidth=2, label=label)

    ax1.set_title("Parameter windows (power range limited to 0--1.8)")
    ax1.set_xlabel("|Delta_eff|, with K * Delta_eff < 0")
    ax1.set_ylabel("Drive-power width")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=7)
    ax2.set_title("Stable fraction of sampled three-root points")
    ax2.set_xlabel("|Delta_eff|, with K * Delta_eff < 0")
    ax2.set_ylabel("Fraction with two stable equilibria")
    ax2.set_ylim(-0.03, 1.03)
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=8)
    fig.suptitle("Experiment F2: Three real roots vs two linearly stable equilibria")
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    print("=" * 66)
    print("Experiment F2: detuning-drive phase map")
    print("Static steady roots + full two-mode Jacobian stability")
    print("=" * 66)
    validate_reference_points()
    gamma_eff = effective_parameters(BASE)[1]
    print(f"Analytical cusp condition: K * Delta_eff < 0 and "
          f"|Delta_eff| > {np.sqrt(3) * gamma_eff / 2:.9f}")
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    grid_path = DATA_DIR / "f2_detuning_drive_grid.csv"
    summary_path = DATA_DIR / "f2_detuning_summary.csv"
    phase_figure_path = FIGURE_DIR / "f2_detuning_drive_phase_map.png"
    fraction_figure_path = FIGURE_DIR / "f2_stable_fraction_vs_detuning.png"

    maps, summary_rows = compute_maps(grid_path)
    write_csv(summary_path, summary_rows)
    plot_phase_maps(maps, phase_figure_path)
    plot_stable_fraction(summary_rows, fraction_figure_path)

    for K in K_VALUES:
        roots = maps[K]["roots"]
        stable = maps[K]["stable"]
        print(f"K={K:+g}: sampled cells={roots.size}, three roots="
              f"{np.count_nonzero(roots == 3)}, two stable="
              f"{np.count_nonzero(stable >= 2)}, zero stable="
              f"{np.count_nonzero(stable == 0)}")
    print("Reference checks passed: original and F1 effective-only mirror.")
    print("Analytical fold boundaries agree with numerical cubic root counts.")
    print("Three roots do not necessarily mean two stable equilibria.")
    print("Stability = LOCAL LINEAR stability of equilibria, not global dynamics.")
    print(f"Grid CSV: {grid_path}")
    print(f"Summary CSV: {summary_path}")
    print(f"Phase map: {phase_figure_path}")
    print(f"Stable-fraction plot: {fraction_figure_path}")
    print("Experiment F2 completed successfully.")


if __name__ == "__main__":
    main()
