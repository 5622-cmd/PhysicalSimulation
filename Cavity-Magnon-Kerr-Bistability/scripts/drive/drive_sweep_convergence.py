"""Experiment E4: numerical convergence check for the T=4000 E3 sweep.

Run from the repository root:
    python -m scripts.drive.drive_sweep_convergence

The existing E1--E3 CSV files, figures and scripts are never overwritten.
This first check separates ODE integration accuracy from output resolution.
"""

from pathlib import Path
import csv

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from scripts.drive.drive_sweep_rate_study import (
    BASE_DATA_DIR,
    FOLD_1_POWER,
    FOLD_2_POWER,
    FIGURE_DIR,
    P_MIN,
    make_rhs,
    maximum_slope_jump,
)


# 1. Compare one representative E3 sweep without changing model parameters.
T_SWEEP = 4000.0
P_COMPARE = 0.363854346837
CASES = (
    ("same_settings", 1e-8, 1e-10, 0.5, 0.25),
    ("tighter_tolerance", 1e-10, 1e-12, 0.5, 0.25),
    ("smaller_max_step", 1e-8, 1e-10, 0.1, 0.25),
    ("finer_output", 1e-8, 1e-10, 0.5, 0.125),
)

PROJECT_ROOT = Path(__file__).resolve().parents[2]
OUTPUT_DIR = PROJECT_ROOT / "data" / "processed" / "drive_sweep" / "convergence"
SUMMARY_FILE = OUTPUT_DIR / "e4_convergence_summary.csv"
FIGURE_FILE = FIGURE_DIR / "drive_sweep_convergence.png"


def load_original_sweep(direction):
    """Load E3's saved sweep; do not regenerate or modify its CSV."""
    path = BASE_DATA_DIR / f"T_{int(T_SWEEP)}" / f"{direction}_sweep.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing reference file: {path}")
    data = np.genfromtxt(path, delimiter=",", names=True)
    return data["drive_power"], data["magnon_occupation"]


def run_one_sweep(direction, initial_state, rtol, atol, max_step, output_dt):
    """Integrate the same full two-mode equation used by Experiment E3."""
    n_output = int(round(T_SWEEP / output_dt)) + 1
    times = np.linspace(0.0, T_SWEEP, n_output)
    rhs, power_at_time = make_rhs(direction, T_SWEEP)

    solution = solve_ivp(
        rhs,
        (0.0, T_SWEEP),
        initial_state,
        method="RK45",
        t_eval=times,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
    )
    if not solution.success:
        raise RuntimeError(f"{direction} integration failed: {solution.message}")

    power = np.asarray([power_at_time(t) for t in solution.t])
    occupation = solution.y[2] ** 2 + solution.y[3] ** 2
    if not np.isfinite(occupation).all():
        raise RuntimeError(f"Non-finite occupation in the {direction} sweep")
    if direction == "up" and not np.all(np.diff(power) > 0):
        raise RuntimeError("The upward drive-power array is not increasing")
    if direction == "down" and not np.all(np.diff(power) < 0):
        raise RuntimeError("The downward drive-power array is not decreasing")

    return power, occupation, solution.y[:, -1].copy()


def marker(power, occupation, direction):
    fold_power = FOLD_1_POWER if direction == "up" else FOLD_2_POWER
    jump_power, _ = maximum_slope_jump(power, occupation, direction, fold_power)
    return jump_power


def occupation_at_power(power, occupation, direction, target=P_COMPARE):
    if direction == "down":
        power, occupation = power[::-1], occupation[::-1]
    return float(np.interp(target, power, occupation))


def main():
    # 2. E3's saved data provide the original numerical reference.
    ref_up = load_original_sweep("up")
    ref_down = load_original_sweep("down")
    ref_jump_up = marker(*ref_up, "up")
    ref_jump_down = marker(*ref_down, "down")
    ref_n_up = occupation_at_power(*ref_up, "up")
    ref_n_down = occupation_at_power(*ref_down, "down")

    print("Experiment E4: independent numerical convergence checks")
    print(f"Reference: E3, T={T_SWEEP:g}")
    print(f"Reference jump markers: up={ref_jump_up:.9f}, down={ref_jump_down:.9f}")

    rows = []
    curves = {"E3 saved": (ref_up, ref_down)}

    # 3. Change tolerance, maximum step or output interval, one at a time.
    for label, rtol, atol, max_step, output_dt in CASES:
        p_up, n_up, final_up_state = run_one_sweep(
            "up", np.zeros(4), rtol, atol, max_step, output_dt
        )
        p_down, n_down, final_down_state = run_one_sweep(
            "down", final_up_state, rtol, atol, max_step, output_dt
        )

        jump_up = marker(p_up, n_up, "up")
        jump_down = marker(p_down, n_down, "down")
        n_up_mid = occupation_at_power(p_up, n_up, "up")
        n_down_mid = occupation_at_power(p_down, n_down, "down")

        rows.append({
            "case": label,
            "rtol": rtol,
            "atol": atol,
            "max_step": max_step,
            "output_dt": output_dt,
            "up_jump_power": jump_up,
            "down_jump_power": jump_down,
            "delta_up_jump_vs_saved_E3": jump_up - ref_jump_up,
            "delta_down_jump_vs_saved_E3": jump_down - ref_jump_down,
            "up_occupation_at_reference_power": n_up_mid,
            "down_occupation_at_reference_power": n_down_mid,
            "delta_up_occupation_vs_saved_E3": n_up_mid - ref_n_up,
            "delta_down_occupation_vs_saved_E3": n_down_mid - ref_n_down,
            "up_final_occupation": float(np.sum(final_up_state[2:4] ** 2)),
            "down_final_occupation": float(np.sum(final_down_state[2:4] ** 2)),
        })
        curves[label] = ((p_up, n_up), (p_down, n_down))
        print(
            f"{label:>20}: up={jump_up:.9f} "
            f"(change {jump_up - ref_jump_up:+.2e}), "
            f"down={jump_down:.9f} "
            f"(change {jump_down - ref_jump_down:+.2e})"
        )

    # 4. Record a compact table, keeping all E3 outputs intact.
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    with SUMMARY_FILE.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # 5. Zoom in on the two fold regions to inspect the dynamical jumps.
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax_up, ax_down) = plt.subplots(1, 2, figsize=(12, 5))
    for label, ((pu, nu), (pd, nd)) in curves.items():
        ax_up.plot(pu, nu, linewidth=1.1, label=label)
        ax_down.plot(pd, nd, linewidth=1.1, label=label)
    ax_up.axvline(FOLD_1_POWER, color="black", linestyle=":", label="Static Fold 1")
    ax_down.axvline(FOLD_2_POWER, color="black", linestyle=":", label="Static Fold 2")
    ax_up.set(xlim=(0.695, 0.74), xlabel=r"Drive power $P=|\Omega_d|^2$",
              ylabel=r"Magnon occupation $|B|^2$", title="Upward jump (zoom)")
    ax_down.set(xlim=(P_MIN, 0.04), xlabel=r"Drive power $P=|\Omega_d|^2$",
                title="Downward jump (zoom)")
    for ax in (ax_up, ax_down):
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("Experiment E4: Numerical Convergence at T=4000")
    fig.tight_layout()
    fig.savefig(FIGURE_FILE, dpi=250, bbox_inches="tight")
    plt.close(fig)

    print(f"CSV: {SUMMARY_FILE}")
    print(f"Figure: {FIGURE_FILE}")
    print("Max-slope markers remain operational finite-rate definitions.")


if __name__ == "__main__":
    main()
