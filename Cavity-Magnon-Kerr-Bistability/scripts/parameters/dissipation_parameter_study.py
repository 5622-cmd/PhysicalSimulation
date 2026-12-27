"""Experiment F4: magnon and cavity loss versus Kerr bistability.

Run at repository root:

    python -m scripts.parameters.dissipation_parameter_study

Control A: scan intrinsic magnon damping gamma_m, with original parameters.
Control B: scan cavity damping kappa at a SELECTED stronger coupling g_m=3.
           This strong-coupling case exposes loss-induced reentrance; it is
           deliberately distinct from the original reference g_m=0.5.

For each (loss, power), all nonnegative cubic roots are reconstructed and
tested against the complete real 4x4 Jacobian. Stability is LOCAL and LINEAR;
no claims about global attractors or time-domain behavior are made here.

All parameters are dimensionless demonstration values, not YIG measurements.
Only new f4_* files are written; previous experiments are not modified.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, replace
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import numpy as np
from scipy.optimize import brentq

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
MODE_MAGNON = "intrinsic_magnon_loss"
MODE_CAVITY = "cavity_loss_strong_coupling"
STRONG_G = 3.0
REFERENCE_POWER = 0.363854346837
STABILITY_TOL = 1e-8

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "processed" / "parameter_study"
FIGURES = ROOT / "figures" / "parameter_study"


@dataclass(frozen=True)
class Sweep:
    mode: str
    values: np.ndarray
    powers: np.ndarray
    parameter_label: str
    panel_label: str


SWEEPS = (
    Sweep(MODE_MAGNON, np.linspace(0.02, 2.9, 145),
          np.linspace(0.0, 1.8, 251), "gamma_m",
          "Intrinsic magnon loss (original g_m = 0.5)"),
    Sweep(MODE_CAVITY, np.linspace(0.2, 20.0, 201),
          np.linspace(0.0, 22.0, 301), "kappa",
          "Cavity loss (selected strong g_m = 3)"),
)

ZOOM = Sweep(MODE_CAVITY, np.linspace(12.5, 20.0, 151),
             np.linspace(0.75, 2.5, 301), "kappa",
             "Cavity loss reentrance (zoom)")


def parameter_set(mode: str, value: float) -> Parameters:
    if mode == MODE_MAGNON:
        return replace(BASE, gamma_m=float(value))
    if mode == MODE_CAVITY:
        return replace(BASE, g_m=STRONG_G, kappa=float(value))
    raise ValueError(f"Unknown F4 mode: {mode}")


def physical_folds(params: Parameters) -> dict | None:
    delta, gamma = effective_parameters(params)
    if params.K * delta >= 0 or 4 * delta**2 <= 3 * gamma**2:
        return None
    return fold_points(params)


def fold_curve(mode: str, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    low = np.full(len(values), np.nan, dtype=float)
    high = np.full(len(values), np.nan, dtype=float)
    for idx, value in enumerate(values):
        folds = physical_folds(parameter_set(mode, float(value)))
        if folds is not None:
            low[idx] = folds["power_min"]
            high[idx] = folds["power_max"]
    return low, high


def magnon_loss_critical() -> float:
    delta, gamma_eff = effective_parameters(BASE)
    cavity_contribution = gamma_eff - BASE.gamma_m
    return float(2 * abs(delta) / np.sqrt(3) - cavity_contribution)


def cavity_discriminant(kappa: float) -> float:
    delta, gamma = effective_parameters(parameter_set(MODE_CAVITY, kappa))
    return float(4 * delta**2 - 3 * gamma**2)


def cavity_loss_critical_points() -> list[float]:
    """Numerical roots of the exact analytic cusp discriminant."""
    values = np.linspace(0.2, 20.0, 2001)
    values_of_disc = [cavity_discriminant(float(v)) for v in values]
    roots = []
    for a, b, fa, fb in zip(values[:-1], values[1:],
                            values_of_disc[:-1], values_of_disc[1:]):
        if fa * fb < 0:
            roots.append(float(brentq(cavity_discriminant, float(a), float(b))))
    return roots


def roots_and_stability(params: Parameters, power: float) -> tuple[int, int, int]:
    roots = positive_real_roots(power, params)
    if not roots:
        raise AssertionError(f"No physical steady root at P={power}")
    stable = 0
    marginal = 0
    for x in roots:
        A, B = reconstruct_amplitudes(x, power, params)
        dominant = float(max(np.linalg.eigvals(jacobian(A, B, params)).real))
        if dominant < -STABILITY_TOL:
            stable += 1
        elif abs(dominant) <= STABILITY_TOL:
            marginal += 1
    return len(roots), stable, marginal


def initial_validation() -> tuple[float, list[float]]:
    if roots_and_stability(BASE, REFERENCE_POWER)[:2] != (3, 2):
        raise AssertionError("Original A-C/F1-F3 reference was not reproduced")
    gamma_cusp = magnon_loss_critical()
    cavity_cusps = cavity_loss_critical_points()
    if not 2.4 < gamma_cusp < 2.5:
        raise AssertionError("Unexpected magnon-loss fold threshold")
    if len(cavity_cusps) != 2 or not (4.3 < cavity_cusps[0] < 4.4
                                     and 12.6 < cavity_cusps[1] < 12.8):
        raise AssertionError("Expected two cavity-loss cusp crossings")

    for k, expected_three in ((3.0, True), (8.0, False), (16.0, True)):
        params = parameter_set(MODE_CAVITY, k)
        folds = physical_folds(params)
        if (folds is not None) != expected_three:
            raise AssertionError(f"Incorrect reentrance fold check at kappa={k}")
        if folds is not None:
            mid = (folds["power_min"] + folds["power_max"]) / 2
            if roots_and_stability(params, mid)[:2] != (3, 2):
                raise AssertionError(f"Reentrant fixed points unstable at kappa={k}")
    return gamma_cusp, cavity_cusps


def calculate_sweep(sweep: Sweep, output_path: Path) -> tuple[dict, list[dict]]:
    print(f"Scanning {sweep.mode}: {len(sweep.values)} loss values x "
          f"{len(sweep.powers)} drive powers", flush=True)
    shape = (len(sweep.powers), len(sweep.values))
    roots_grid = np.zeros(shape, dtype=np.uint8)
    stable_grid = np.zeros(shape, dtype=np.uint8)
    marginal_grid = np.zeros(shape, dtype=np.uint8)
    summaries = []
    with output_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("mode", "varied_parameter", "parameter_value", "g_m",
                         "delta_c", "delta_m", "kappa", "gamma_m", "K",
                         "delta_eff", "gamma_eff", "drive_power",
                         "number_of_roots", "number_of_stable_equilibria",
                         "number_of_marginal_roots", "inside_analytic_three_root_region"))
        for j, value in enumerate(sweep.values):
            params = parameter_set(sweep.mode, float(value))
            delta, gamma = effective_parameters(params)
            folds = physical_folds(params)
            for i, power in enumerate(sweep.powers):
                n_roots, n_stable, n_marginal = roots_and_stability(params, float(power))
                in_interval = (folds is not None and
                               folds["power_min"] < power < folds["power_max"])
                if (n_roots == 3) != in_interval:
                    distance = (min(abs(power - folds["power_min"]),
                                    abs(power - folds["power_max"]))
                                if folds is not None else float("inf"))
                    if distance > 2e-7:
                        raise AssertionError(f"Fold/root inconsistency: {sweep.mode}, "
                                             f"value={value}, P={power}")
                roots_grid[i, j] = n_roots
                stable_grid[i, j] = n_stable
                marginal_grid[i, j] = n_marginal
                writer.writerow((sweep.mode, sweep.parameter_label, f"{value:.12g}",
                                 params.g_m, params.delta_c, f"{params.delta_m:.12g}",
                                 f"{params.kappa:.12g}", f"{params.gamma_m:.12g}",
                                 params.K, f"{delta:.12g}", f"{gamma:.12g}",
                                 f"{power:.12g}", n_roots, n_stable, n_marginal,
                                 int(in_interval)))
            in_three = roots_grid[:, j] == 3
            in_two_stable = in_three & (stable_grid[:, j] == 2)
            if folds is None:
                midpoint_roots, midpoint_stable = "", ""
            else:
                mid = (folds["power_min"] + folds["power_max"]) / 2
                midpoint_roots, midpoint_stable, _ = roots_and_stability(params, mid)
            summaries.append({
                "mode": sweep.mode,
                "varied_parameter": sweep.parameter_label,
                "parameter_value": float(value),
                "g_m": params.g_m,
                "kappa": params.kappa,
                "gamma_m": params.gamma_m,
                "delta_eff": delta,
                "gamma_eff": gamma,
                "analytic_two_folds": folds is not None,
                "fold_min_drive_power": "" if folds is None else folds["power_min"],
                "fold_max_drive_power": "" if folds is None else folds["power_max"],
                "fold_power_width": 0.0 if folds is None else (folds["power_max"] - folds["power_min"]),
                "three_root_drive_samples": int(in_three.sum()),
                "two_stable_drive_samples": int(in_two_stable.sum()),
                "zero_stable_drive_samples": int((stable_grid[:, j] == 0).sum()),
                "midpoint_number_of_roots": midpoint_roots,
                "midpoint_number_of_stable_equilibria": midpoint_stable,
            })
    return {
        "roots": roots_grid,
        "stable": stable_grid,
        "marginal": marginal_grid,
        "values": sweep.values,
        "powers": sweep.powers,
    }, summaries


def plot_folds(path: Path, gamma_critical: float, kappa_cusps: list[float]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.2), constrained_layout=True)
    gamma_values = np.linspace(0.02, 2.9, 501)
    kappa_values = np.linspace(0.2, 20, 1001)

    gamma_pars = [effective_parameters(parameter_set(MODE_MAGNON, float(v)))
                  for v in gamma_values]
    gamma_delta, gamma_linewidth = np.array(gamma_pars).T
    kappa_pars = [effective_parameters(parameter_set(MODE_CAVITY, float(v)))
                  for v in kappa_values]
    kappa_delta, kappa_linewidth = np.array(kappa_pars).T

    ax = axes[0, 0]
    ax.plot(gamma_values, gamma_linewidth, color="tab:green", label="Gamma_eff")
    ax.axhline(2 * abs(gamma_delta[0]) / np.sqrt(3), color="tab:red", ls="--",
               label="Cusp threshold (fixed Delta_eff)")
    ax.axvline(gamma_critical, color="black", ls=":",
               label=f"gamma_critical={gamma_critical:.4f}")
    ax.set_title("Magnon damping increases total linewidth")
    ax.set_xlabel("Intrinsic magnon damping gamma_m")
    ax.set_ylabel("Effective linewidth Gamma_eff")
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    ax.plot(kappa_values, kappa_linewidth, color="tab:green", label="Gamma_eff")
    ax.plot(kappa_values, 2 * abs(kappa_delta) / np.sqrt(3), color="tab:red", ls="--",
            label="Threshold: 2 |Delta_eff| / sqrt(3)")
    ax.plot(kappa_values, -kappa_delta, color="tab:blue", ls="-.",
            label="|Delta_eff|")
    for x in kappa_cusps:
        ax.axvline(x, color="black", ls=":", alpha=0.8)
    ax.set_title("Cavity loss affects both detuning and linewidth (g_m=3)")
    ax.set_xlabel("Cavity damping kappa")
    ax.set_ylabel("Effective parameters")
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    lower, upper = fold_curve(MODE_MAGNON, gamma_values)
    valid = np.isfinite(lower)
    ax.fill_between(gamma_values, lower, upper, where=valid,
                    color="tab:blue", alpha=0.20, label="Three-root drive interval")
    ax.plot(gamma_values, lower, color="tab:blue", label="Fold minimum P")
    ax.plot(gamma_values, upper, color="tab:blue", ls="--", label="Fold maximum P")
    ax.axvline(gamma_critical, color="black", ls=":", label="Fold merger")
    ax.scatter([BASE.gamma_m], [REFERENCE_POWER], color="black", marker="*", s=100,
               label="Original reference")
    ax.set_title("Increasing magnon loss destroys the fold window")
    ax.set_xlabel("Intrinsic magnon damping gamma_m")
    ax.set_ylabel("Drive power P")
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    lower, upper = fold_curve(MODE_CAVITY, kappa_values)
    valid = np.isfinite(lower)
    ax.fill_between(kappa_values, lower, upper, where=valid,
                    color="tab:orange", alpha=0.25, label="Three-root drive interval")
    ax.plot(kappa_values, lower, color="tab:orange", label="Fold minimum P")
    ax.plot(kappa_values, upper, color="tab:orange", ls="--", label="Fold maximum P")
    for x in kappa_cusps:
        ax.axvline(x, color="black", ls=":", alpha=0.8)
    ax.set_title("Loss-induced disappearance and reentrance (g_m=3)")
    ax.set_xlabel("Cavity damping kappa")
    ax.set_ylabel("Drive power P")
    ax.set_ylim(0, 22)
    ax.legend(fontsize=8)
    for ax in axes.flat:
        ax.grid(alpha=0.23)
    fig.suptitle("Experiment F4: Intrinsic and cavity damping act differently", fontsize=15)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_maps(maps: dict[str, dict], path: Path, kappa_cusps: list[float]) -> None:
    root_cmap = ListedColormap(["#eeeeee", "#f6c56e", "#8268b4"])
    root_norm = BoundaryNorm([0.5, 1.5, 2.5, 3.5], root_cmap.N)
    stable_cmap = ListedColormap(["#d95959", "#eeeeee", "#409f82", "#205c8c"])
    stable_norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], stable_cmap.N)
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.1), constrained_layout=True)
    root_image = stable_image = None

    for col, sweep in enumerate(SWEEPS):
        gs, powers = sweep.values, sweep.powers
        dx = (gs[-1] - gs[0]) / (len(gs) - 1)
        dp = (powers[-1] - powers[0]) / (len(powers) - 1)
        extent = (float(gs[0] - dx / 2), float(gs[-1] + dx / 2),
                  float(powers[0] - dp / 2), float(powers[-1] + dp / 2))
        arr = maps[sweep.mode]
        root_image = axes[0, col].imshow(arr["roots"], origin="lower", extent=extent,
                                         aspect="auto", interpolation="nearest",
                                         cmap=root_cmap, norm=root_norm)
        stable_image = axes[1, col].imshow(arr["stable"], origin="lower", extent=extent,
                                           aspect="auto", interpolation="nearest",
                                           cmap=stable_cmap, norm=stable_norm)
        smooth = np.linspace(float(gs[0]), float(gs[-1]), 1001)
        lower, upper = fold_curve(sweep.mode, smooth)
        for row in range(2):
            ax = axes[row, col]
            ax.plot(smooth, lower, "k:", linewidth=1.1)
            ax.plot(smooth, upper, "k:", linewidth=1.1)
            ax.set_xlim(float(gs[0]), float(gs[-1]))
            ax.set_ylim(float(powers[0]), float(powers[-1]))
            ax.set_ylabel("Drive power P")
            ax.grid(alpha=0.1)
            if sweep.mode == MODE_CAVITY:
                for cp in kappa_cusps:
                    ax.axvline(cp, color="tab:red", ls="--", alpha=.75, linewidth=1.0)
            else:
                ax.scatter([BASE.gamma_m], [REFERENCE_POWER], color="yellow",
                           edgecolors="black", marker="*", s=110, zorder=5)
        axes[0, col].set_title(f"Nonnegative roots: {sweep.panel_label}", fontsize=10)
        axes[1, col].set_title(f"Linearly stable fixed points: {sweep.panel_label}", fontsize=10)
        axes[1, col].set_xlabel(sweep.parameter_label)

    fig.colorbar(root_image, ax=list(axes[0, :]), ticks=[1, 2, 3],
                 label="Nonnegative steady roots", shrink=.86)
    fig.colorbar(stable_image, ax=list(axes[1, :]), ticks=[0, 1, 2, 3],
                 label="Linearly stable fixed points", shrink=.86)
    fig.suptitle("Experiment F4: Loss-drive root and full-Jacobian stability maps", fontsize=15)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def plot_zoom(zoom_map: dict, path: Path, kappa_cusps: list[float]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.7, 5.2), constrained_layout=True)
    vals, powers = ZOOM.values, ZOOM.powers
    dx = vals[1] - vals[0]
    dp = powers[1] - powers[0]
    extent = (float(vals[0] - dx / 2), float(vals[-1] + dx / 2),
              float(powers[0] - dp / 2), float(powers[-1] + dp / 2))
    root_map = ListedColormap(["#eeeeee", "#f6c56e", "#8268b4"])
    stable_map = ListedColormap(["#d95959", "#eeeeee", "#409f82", "#205c8c"])
    axes[0].imshow(zoom_map["roots"], origin="lower", extent=extent, aspect="auto",
                   cmap=root_map, norm=BoundaryNorm([.5, 1.5, 2.5, 3.5], root_map.N))
    axes[1].imshow(zoom_map["stable"], origin="lower", extent=extent, aspect="auto",
                   cmap=stable_map, norm=BoundaryNorm([-.5, .5, 1.5, 2.5, 3.5], stable_map.N))
    fine = np.linspace(12.5, 20, 801)
    low, high = fold_curve(MODE_CAVITY, fine)
    for ax in axes:
        ax.plot(fine, low, "k:", lw=1.2)
        ax.plot(fine, high, "k:", lw=1.2)
        ax.axvline(kappa_cusps[1], color="tab:red", ls="--", lw=1.2,
                   label=f"Second cusp: kappa={kappa_cusps[1]:.4f}")
        ax.set_xlim(12.5, 20)
        ax.set_ylim(.75, 2.5)
        ax.set_xlabel("Cavity damping kappa (g_m = 3)")
        ax.set_ylabel("Drive power P")
        ax.grid(alpha=.1)
        ax.legend(fontsize=9)
    axes[0].set_title("Three-root region reappears")
    axes[1].set_title("Two linearly stable fixed points reappear")
    fig.suptitle("Experiment F4: High-resolution view of loss-induced reentrance", fontsize=14)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    print("=" * 72)
    print("Experiment F4: dissipative parameter dependence")
    print("Intrinsic magnon damping versus cavity damping")
    print("=" * 72)
    gamma_cusp, kappa_cusps = initial_validation()
    print(f"Analytic magnon-loss cusp gamma_m={gamma_cusp:.12f}")
    print(f"Strong-coupling cavity-loss cusps: kappa={kappa_cusps[0]:.12f}, "
          f"kappa={kappa_cusps[1]:.12f}")

    DATA.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    zoom_path = DATA / "f4_loss_reentrant_zoom_grid.csv"
    summary_path = DATA / "f4_loss_summary.csv"

    # Grid rows are streamed in order to avoid keeping the entire CSV in memory.
    maps: dict[str, dict] = {}
    summaries = []
    for sweep in SWEEPS:
        # Unique per-control scratch output prevents overwriting existing results.
        unique_path = DATA / f"f4_{sweep.mode}_grid.csv"
        data, rows = calculate_sweep(sweep, unique_path)
        maps[sweep.mode] = data
        summaries.extend(rows)
    zoom_data, _ = calculate_sweep(ZOOM, zoom_path)
    write_csv(summary_path, summaries)
    plot_folds(FIGURES / "f4_loss_fold_windows.png", gamma_cusp, kappa_cusps)
    plot_maps(maps, FIGURES / "f4_loss_phase_maps.png", kappa_cusps)
    plot_zoom(zoom_data, FIGURES / "f4_kappa_reentrance_zoom.png", kappa_cusps)

    for sweep in SWEEPS:
        data = maps[sweep.mode]
        print(f"{sweep.mode}: cells={data['roots'].size}, "
              f"three roots={np.count_nonzero(data['roots'] == 3)}, "
              f"two stable={np.count_nonzero(data['stable'] == 2)}, "
              f"zero stable={np.count_nonzero(data['stable'] == 0)}")
    print(f"Fine reentrant zoom: {zoom_data['roots'].size} cells, "
          f"three roots={np.count_nonzero(zoom_data['roots'] == 3)}")
    print("Analytic fold boundaries and full-Jacobian local stability checked.")
    print("NOTE: g_m=3 in the kappa scan is a deliberate stronger-coupling test.")
    print("NOTE: these are LOCAL LINEAR stabilities only, not global attractors.")
    print(f"Summary CSV: {summary_path}")
    print(f"Gamma grid CSV: {DATA / ('f4_' + MODE_MAGNON + '_grid.csv')}")
    print(f"Kappa grid CSV: {DATA / ('f4_' + MODE_CAVITY + '_grid.csv')}")
    print(f"Zoom CSV: {zoom_path}")
    for image in ("f4_loss_fold_windows.png", "f4_loss_phase_maps.png",
                  "f4_kappa_reentrance_zoom.png"):
        print(f"Figure: {FIGURES / image}")
    print("Experiment F4 completed successfully.")


if __name__ == "__main__":
    main()
