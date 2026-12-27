"""Experiment E4b: convergence of the long E3 sweeps (T=8000, 16000).

Run from the project root:
    python -m scripts.drive.drive_sweep_convergence_long

Only new E4b summary and figure files are written. Existing E1--E4 outputs
remain untouched. The model, sweep range, and operational jump definition
are exactly the ones used by Experiment E3.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from scripts.drive.drive_sweep_rate_study import (
    BASE_DATA_DIR,
    FIGURE_DIR,
    FOLD_1_POWER,
    FOLD_2_POWER,
    make_rhs,
    maximum_slope_jump,
)


# 1. Compare the two remaining E3 durations, changing one setting at a time.
DURATIONS = (8000.0, 16000.0)
P_COMPARE = 0.363854346837
CASES = (
    ("same_settings", 1e-8, 1e-10, 0.5, 0.25),
    ("tighter_tolerance", 1e-10, 1e-12, 0.5, 0.25),
    ("smaller_max_step", 1e-8, 1e-10, 0.1, 0.25),
    ("finer_output", 1e-8, 1e-10, 0.5, 0.125),
)

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SUMMARY_PATH = (
    PROJECT_ROOT / "data" / "processed" / "drive_sweep" / "convergence"
    / "e4_long_sweeps_summary.csv"
)
FIGURE_PATH = FIGURE_DIR / "drive_sweep_convergence_long.png"


def load_saved_e3(duration, direction):
    path = BASE_DATA_DIR / f"T_{int(duration)}" / f"{direction}_sweep.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing E3 reference: {path}")
    data = np.genfromtxt(path, delimiter=",", names=True)
    return np.asarray(data["drive_power"]), np.asarray(data["magnon_occupation"])


def integrate(direction, duration, initial_state, settings):
    rtol, atol, max_step, output_dt = settings
    n_points = int(round(duration / output_dt)) + 1
    times = np.linspace(0.0, duration, n_points)
    rhs, drive_power = make_rhs(direction, duration)

    solution = solve_ivp(
        rhs,
        (0.0, duration),
        np.asarray(initial_state, dtype=float),
        method="RK45",
        t_eval=times,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
    )
    if not solution.success:
        raise RuntimeError(f"T={duration:g} {direction}: {solution.message}")

    power = np.asarray([drive_power(t) for t in solution.t])
    occupation = solution.y[2] ** 2 + solution.y[3] ** 2
    if not np.all(np.isfinite(occupation)):
        raise RuntimeError("The computed magnon occupation contains NaN/Inf")
    expected_sign = 1.0 if direction == "up" else -1.0
    if not np.all(expected_sign * np.diff(power) > 0):
        raise RuntimeError("Drive power is not strictly monotonic")

    return power, occupation, solution.y[:, 0].copy(), solution.y[:, -1].copy()


def jump_marker(power, occupation, direction):
    fold = FOLD_1_POWER if direction == "up" else FOLD_2_POWER
    jump, _slope = maximum_slope_jump(power, occupation, direction, fold)
    return jump


def occupation_at_common_power(power, occupation, direction):
    if direction == "down":
        power, occupation = power[::-1], occupation[::-1]
    return float(np.interp(P_COMPARE, power, occupation))


def main():
    rows = []
    curves = {}

    print("=" * 72, flush=True)
    print("Experiment E4b: convergence at T=8000 and T=16000", flush=True)
    print("Comparing each case with the existing E3 trajectories", flush=True)

    for duration in DURATIONS:
        # 2. The original E3 CSV files are treated as read-only references.
        ref_up = load_saved_e3(duration, "up")
        ref_down = load_saved_e3(duration, "down")
        ref_up_jump = jump_marker(*ref_up, "up")
        ref_down_jump = jump_marker(*ref_down, "down")
        ref_up_mid = occupation_at_common_power(*ref_up, "up")
        ref_down_mid = occupation_at_common_power(*ref_down, "down")

        curves[duration] = {"E3 saved": (ref_up, ref_down)}
        print(f"\nT={duration:g}: reference up={ref_up_jump:.9f}, "
              f"down={ref_down_jump:.9f}", flush=True)

        for label, rtol, atol, max_step, output_dt in CASES:
            settings = (rtol, atol, max_step, output_dt)
            p_up, n_up, _up_start, up_finish = integrate(
                "up", duration, np.zeros(4), settings
            )
            p_down, n_down, down_start, _down_finish = integrate(
                "down", duration, up_finish, settings
            )
            join_error = float(np.max(np.abs(down_start - up_finish)))
            up_jump = jump_marker(p_up, n_up, "up")
            down_jump = jump_marker(p_down, n_down, "down")
            up_change = up_jump - ref_up_jump
            down_change = down_jump - ref_down_jump

            rows.append({
                "sweep_duration": duration,
                "case": label,
                "rtol": rtol,
                "atol": atol,
                "max_step": max_step,
                "output_dt": output_dt,
                "up_jump_power": up_jump,
                "down_jump_power": down_jump,
                "up_change_vs_saved_E3": up_change,
                "down_change_vs_saved_E3": down_change,
                "up_change_over_dynamic_delay": abs(up_change) / abs(
                    ref_up_jump - FOLD_1_POWER
                ),
                "down_change_over_dynamic_delay": abs(down_change) / abs(
                    FOLD_2_POWER - ref_down_jump
                ),
                "up_occupation_change_at_common_power": (
                    occupation_at_common_power(p_up, n_up, "up") - ref_up_mid
                ),
                "down_occupation_change_at_common_power": (
                    occupation_at_common_power(p_down, n_down, "down") - ref_down_mid
                ),
                "up_down_state_join_error": join_error,
            })
            curves[duration][label] = ((p_up, n_up), (p_down, n_down))
            print(f"  {label:>19}: up={up_jump:.9f} ({up_change:+.2e}), "
                  f"down={down_jump:.9f} ({down_change:+.2e})", flush=True)

    # 3. Save only new E4b results; the E4 T=4000 file is preserved.
    SUMMARY_PATH.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY_PATH.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    # 4. Inspect the two fold neighborhoods at both durations.
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex="col")
    for row_index, duration in enumerate(DURATIONS):
        for label, (up, down) in curves[duration].items():
            axes[row_index, 0].plot(up[0], up[1], linewidth=1.0, label=label)
            axes[row_index, 1].plot(down[0], down[1], linewidth=1.0, label=label)
        axes[row_index, 0].axvline(FOLD_1_POWER, color="black", linestyle=":")
        axes[row_index, 1].axvline(FOLD_2_POWER, color="black", linestyle=":")
        axes[row_index, 0].set_xlim(0.7, 0.73)
        axes[row_index, 1].set_xlim(0.0, 0.027)
        axes[row_index, 0].set_ylabel(f"T={int(duration)}\nMagnon occupation $|B|^2$")
        axes[row_index, 0].grid(alpha=0.3)
        axes[row_index, 1].grid(alpha=0.3)
    axes[0, 0].set_title("Upward dynamic jump")
    axes[0, 1].set_title("Downward dynamic jump")
    axes[0, 0].legend(fontsize=8)
    axes[1, 0].set_xlabel(r"Drive power $P=|\Omega_d|^2$")
    axes[1, 1].set_xlabel(r"Drive power $P=|\Omega_d|^2$")
    fig.suptitle("Experiment E4b: Long-Sweep Numerical Convergence")
    fig.tight_layout()
    fig.savefig(FIGURE_PATH, dpi=250, bbox_inches="tight")
    plt.close(fig)

    largest_relative_shift = max(
        max(row["up_change_over_dynamic_delay"],
            row["down_change_over_dynamic_delay"])
        for row in rows
    )
    print("\nE4b completed successfully.", flush=True)
    print(f"Largest marker sensitivity / dynamic delay: "
          f"{largest_relative_shift:.3%}", flush=True)
    print(f"CSV: {SUMMARY_PATH}", flush=True)
    print(f"Figure: {FIGURE_PATH}", flush=True)
    print("Jump markers remain operational, maximum-slope definitions.", flush=True)


if __name__ == "__main__":
    main()
