"""Experiment E3: sweep-rate dependence of dynamic Kerr hysteresis.

Run from the project root:
    python -m scripts.drive.drive_sweep_rate_study

The script performs paired upward/downward sweeps for three total sweep
 durations. Each downward sweep starts from the complete four-dimensional
final state of its matching upward sweep. Existing E1/E2 files are read-only
and are not overwritten.

All parameters are dimensionless demonstration values.
"""

from pathlib import Path
import csv

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from scripts.time_evolution import PARAMS, mean_field_rhs


# ---------------------------------------------------------------------------
# 1. Model and sweep settings
# ---------------------------------------------------------------------------
P_MIN = 0.0
P_MAX = 0.8
SWEEP_DURATIONS = (4000.0, 8000.0, 16000.0)
OUTPUT_INTERVAL = 0.25  # retain E1/E2 output resolution at every sweep rate
RTOL = 1e-8
ATOL = 1e-10
MAX_STEP = 0.5

# Static fold data obtained independently in Experiment C.
FOLD_1_POWER = 0.7135862367
FOLD_1_OCCUPATION = 0.3554173680
FOLD_2_POWER = 0.0141224570
FOLD_2_OCCUPATION = 1.0599672474

PROJECT_ROOT = Path(__file__).resolve().parents[2]
BASE_DATA_DIR = PROJECT_ROOT / "data" / "processed" / "drive_sweep" / "rate_study"
FIGURE_DIR = PROJECT_ROOT / "figures" / "drive"


# ---------------------------------------------------------------------------
# 2. Full two-mode equations with a time-dependent drive power
# ---------------------------------------------------------------------------
def drive_power_up(t, duration):
    fraction = np.clip(t / duration, 0.0, 1.0)
    return P_MIN + (P_MAX - P_MIN) * fraction


def drive_power_down(t, duration):
    fraction = np.clip(t / duration, 0.0, 1.0)
    return P_MAX + (P_MIN - P_MAX) * fraction


def make_rhs(direction, duration):
    if direction == "up":
        power_function = lambda t: drive_power_up(t, duration)
    elif direction == "down":
        power_function = lambda t: drive_power_down(t, duration)
    else:
        raise ValueError("direction must be 'up' or 'down'")

    def rhs(t, state):
        power = max(float(power_function(t)), 0.0)
        drive_amplitude = np.sqrt(power)
        return mean_field_rhs(t, state, PARAMS, drive_amplitude)

    return rhs, power_function


def integrate_sweep(direction, duration, initial_state):
    rhs, power_function = make_rhs(direction, duration)
    n_output = int(round(duration / OUTPUT_INTERVAL)) + 1
    times = np.linspace(0.0, duration, n_output)

    solution = solve_ivp(
        rhs,
        (0.0, duration),
        np.asarray(initial_state, dtype=float),
        method="RK45",
        t_eval=times,
        rtol=RTOL,
        atol=ATOL,
        max_step=MAX_STEP,
    )
    if not solution.success:
        raise RuntimeError(
            f"{direction} sweep failed for duration {duration}: {solution.message}"
        )

    ar, ai, br, bi = solution.y
    power = np.asarray([power_function(t) for t in solution.t])
    occupation = br**2 + bi**2
    amplitudes = np.sqrt(np.maximum(power, 0.0))

    if not np.all(np.isfinite(occupation)):
        raise RuntimeError(
            f"Non-finite occupation in {direction} sweep, duration {duration}."
        )

    data = np.column_stack(
        (solution.t, power, amplitudes, ar, ai, br, bi, occupation)
    )
    return data, np.array([ar[-1], ai[-1], br[-1], bi[-1]], dtype=float)


# ---------------------------------------------------------------------------
# 3. Save and reloadable data format
# ---------------------------------------------------------------------------
CSV_HEADER = (
    "time,drive_power,drive_amplitude,A_real,A_imag,B_real,B_imag,"
    "magnon_occupation"
)


def save_sweep_csv(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(
        path,
        data,
        delimiter=",",
        header=CSV_HEADER,
        comments="",
        fmt="%.12e",
    )


# ---------------------------------------------------------------------------
# 4. Operational dynamic-jump marker
# ---------------------------------------------------------------------------
def maximum_slope_jump(power, occupation, direction, fold_power):
    """Locate the sharp transition using the maximum dn_m/dP after a fold.

    For an upward sweep, search only at P >= P_fold1. For a downward sweep,
    search only at P <= P_fold2. The power coordinate is monotonic in either
    dataset; np.gradient(occupation, power) therefore gives dn_m/dP for both
    scan directions. This is an operational marker for comparing sweep rates,
    not a unique, rate-independent definition of a bifurcation point.
    """
    power = np.asarray(power, dtype=float)
    occupation = np.asarray(occupation, dtype=float)
    slope = np.gradient(occupation, power)

    if direction == "up":
        eligible = np.flatnonzero(power >= fold_power)
    elif direction == "down":
        eligible = np.flatnonzero(power <= fold_power)
    else:
        raise ValueError("direction must be 'up' or 'down'")

    if eligible.size < 3:
        raise RuntimeError(f"Not enough {direction}-sweep points near the fold.")

    local_index = eligible[np.argmax(slope[eligible])]
    if not np.isfinite(slope[local_index]):
        raise RuntimeError(f"Non-finite slope in {direction} sweep.")

    return float(power[local_index]), float(slope[local_index])


# ---------------------------------------------------------------------------
# 5. Static response curve for plotting
# ---------------------------------------------------------------------------
def static_response():
    dc = PARAMS["delta_c"]
    dm = PARAMS["delta_m"]
    g = PARAMS["g_m"]
    kappa = PARAMS["kappa"]
    gamma = PARAMS["gamma_m"]
    K = PARAMS["K"]

    d_c = dc**2 + (kappa / 2.0) ** 2
    delta_eff = dm - g**2 * dc / d_c
    gamma_eff = gamma + g**2 * kappa / d_c

    x = np.linspace(0.0, 2.0, 8001)
    power = x * (
        (delta_eff + 2.0 * K * x) ** 2 + (gamma_eff / 2.0) ** 2
    )
    mask = (power >= P_MIN) & (power <= P_MAX)
    return power[mask], x[mask]


def occupation_from_data(data):
    return data[:, 7]


def power_from_data(data):
    return data[:, 1]


# ---------------------------------------------------------------------------
# 6. Main rate-study workflow
# ---------------------------------------------------------------------------
def main():
    BASE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 72)
    print("Experiment E3: Sweep-rate dependence of dynamic Kerr hysteresis")
    print("=" * 72)
    print(f"Power range: {P_MIN:.3f} -> {P_MAX:.3f} -> {P_MIN:.3f}")
    print(f"Sweep durations: {SWEEP_DURATIONS}")
    print(f"Output interval: {OUTPUT_INTERVAL}")
    print("Down-sweep initial state: matching upward-sweep final 4D state")
    print("=" * 72)

    results = []
    trajectories = {}

    for duration in SWEEP_DURATIONS:
        rate = (P_MAX - P_MIN) / duration
        duration_label = f"T_{int(duration)}"
        output_dir = BASE_DATA_DIR / duration_label
        output_dir.mkdir(parents=True, exist_ok=True)

        print(f"\n[{duration_label}] dP/dt magnitude = {rate:.8e}")

        # Up sweep: begin from the vacuum state.
        up_data, up_final_state = integrate_sweep(
            "up", duration, np.zeros(4, dtype=float)
        )
        up_path = output_dir / "up_sweep.csv"
        save_sweep_csv(up_path, up_data)

        # Down sweep: preserve all four complex-amplitude components.
        down_data, down_final_state = integrate_sweep(
            "down", duration, up_final_state
        )
        down_path = output_dir / "down_sweep.csv"
        save_sweep_csv(down_path, down_data)

        p_up = power_from_data(up_data)
        n_up = occupation_from_data(up_data)
        p_down = power_from_data(down_data)
        n_down = occupation_from_data(down_data)

        p_up_jump, up_max_slope = maximum_slope_jump(
            p_up, n_up, "up", FOLD_1_POWER
        )
        p_down_jump, down_max_slope = maximum_slope_jump(
            p_down, n_down, "down", FOLD_2_POWER
        )

        up_final_occupation = float(n_up[-1])
        down_initial_occupation = float(n_down[0])
        down_final_occupation = float(n_down[-1])
        state_join_error = float(
            np.max(np.abs(up_final_state - down_data[0, 3:7]))
        )

        result = {
            "sweep_duration": duration,
            "power_sweep_rate": rate,
            "output_samples_per_sweep": len(up_data),
            "upward_jump_power_max_slope": p_up_jump,
            "upward_max_dn_dP": up_max_slope,
            "upward_delay_from_fold1": p_up_jump - FOLD_1_POWER,
            "downward_jump_power_max_slope": p_down_jump,
            "downward_max_dn_dP": down_max_slope,
            "downward_delay_below_fold2": FOLD_2_POWER - p_down_jump,
            "upward_final_occupation": up_final_occupation,
            "downward_initial_occupation": down_initial_occupation,
            "downward_final_occupation": down_final_occupation,
            "up_down_state_join_max_abs_error": state_join_error,
        }
        results.append(result)
        trajectories[duration] = (up_data, down_data)

        print(f"  Up final occupation:       {up_final_occupation:.12f}")
        print(f"  Down initial occupation:   {down_initial_occupation:.12f}")
        print(f"  Upward max-slope marker:   P = {p_up_jump:.9f}")
        print(f"  Upward max dn/dP:          {up_max_slope:.6e}")
        print(f"  Fold 1 static power:       P = {FOLD_1_POWER:.9f}")
        print(f"  Downward max-slope marker: P = {p_down_jump:.9f}")
        print(f"  Downward max dn/dP:        {down_max_slope:.6e}")
        print(f"  Fold 2 static power:       P = {FOLD_2_POWER:.9f}")
        print(f"  Down final occupation:     {down_final_occupation:.12e}")
        print(f"  Up/down state join error:  {state_join_error:.3e}")
        print(f"  Saved: {up_path}")
        print(f"  Saved: {down_path}")

    # Save summary table.
    summary_path = BASE_DATA_DIR / "rate_study_summary.csv"
    fieldnames = list(results[0].keys())
    with summary_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    # -----------------------------------------------------------------------
    # Figure 1: all six dynamic trajectories over the static S-curve.
    # -----------------------------------------------------------------------
    p_static, x_static = static_response()
    fig, ax = plt.subplots(figsize=(9.2, 6.0))
    ax.plot(
        p_static,
        x_static,
        color="black",
        linestyle=":",
        linewidth=1.5,
        alpha=0.75,
        label="Static response (all stationary branches)",
    )

    for duration in SWEEP_DURATIONS:
        up_data, down_data = trajectories[duration]
        up_line, = ax.plot(
            power_from_data(up_data),
            occupation_from_data(up_data),
            linewidth=1.15,
            label=f"Up sweep, T={int(duration)}",
        )
        ax.plot(
            power_from_data(down_data),
            occupation_from_data(down_data),
            color=up_line.get_color(),
            linestyle="--",
            linewidth=1.15,
            label=f"Down sweep, T={int(duration)}",
        )

    ax.scatter(
        [FOLD_1_POWER, FOLD_2_POWER],
        [FOLD_1_OCCUPATION, FOLD_2_OCCUPATION],
        color="black",
        marker="o",
        s=42,
        zorder=6,
        label="Static fold points",
    )
    ax.set_xlim(P_MIN, P_MAX)
    ax.set_xlabel(r"Drive power $P=|\Omega_d|^2$")
    ax.set_ylabel(r"Magnon occupation $|B|^2$")
    ax.set_title("Experiment E3: Hysteresis at Different Sweep Rates")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    comparison_figure = FIGURE_DIR / "drive_sweep_rate_comparison.png"
    fig.savefig(comparison_figure, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 2: dynamic jump markers versus sweep duration.
    # -----------------------------------------------------------------------
    durations = np.array([item["sweep_duration"] for item in results])
    up_jumps = np.array([item["upward_jump_power_max_slope"] for item in results])
    down_jumps = np.array([item["downward_jump_power_max_slope"] for item in results])

    fig, (ax_up, ax_down) = plt.subplots(1, 2, figsize=(10.5, 4.5))
    ax_up.plot(durations, up_jumps, marker="o", linewidth=1.5,
               label="Measured upward jump marker")
    ax_up.axhline(FOLD_1_POWER, linestyle="--", linewidth=1.2,
                  label="Static Fold 1")
    ax_up.set_xscale("log")
    ax_up.set_xlabel("Total upward-sweep duration")
    ax_up.set_ylabel("Upward jump power")
    ax_up.set_title("Upward sweep")
    ax_up.grid(alpha=0.3)
    ax_up.legend(fontsize=8)

    ax_down.plot(durations, down_jumps, marker="o", linewidth=1.5,
                 label="Measured downward jump marker")
    ax_down.axhline(FOLD_2_POWER, linestyle="--", linewidth=1.2,
                    label="Static Fold 2")
    ax_down.set_xscale("log")
    ax_down.set_xlabel("Total downward-sweep duration")
    ax_down.set_ylabel("Downward jump power")
    ax_down.set_title("Downward sweep")
    ax_down.grid(alpha=0.3)
    ax_down.legend(fontsize=8)

    fig.suptitle("Experiment E3: Dynamic Jump Power vs Sweep Duration")
    fig.tight_layout()
    delay_figure = FIGURE_DIR / "drive_sweep_jump_power_vs_duration.png"
    fig.savefig(delay_figure, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("\n" + "=" * 72)
    print("Experiment E3 completed successfully.")
    print(f"Summary CSV: {summary_path}")
    print(f"Rate-comparison figure: {comparison_figure}")
    print(f"Jump-power figure: {delay_figure}")
    print("\nDynamic jump-marker definition:")
    print("  Up: maximum dn_m/dP in the trajectory segment P >= P_fold1.")
    print("  Down: maximum dn_m/dP in the trajectory segment P <= P_fold2.")
    print("These are operational finite-rate markers, not unique definitions")
    print("of the dynamic bifurcation point; inspect the trajectories as well.")
    print("=" * 72)


if __name__ == "__main__":
    main()
