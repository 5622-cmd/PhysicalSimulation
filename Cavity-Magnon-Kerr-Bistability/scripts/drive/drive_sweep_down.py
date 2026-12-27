"""Experiment E2: downward drive sweep and an E1+E2 hysteresis comparison.

Run it AFTER E1, from the repository root:
    python -m scripts.drive.drive_sweep_down

All parameters are dimensionless demonstration values. No existing programs
or upstream CSV files are modified.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Reuse E1's parameters, fold points and static curve without copying them.
from scripts.drive.drive_sweep_up import (
    DATA_DIR,
    FIGURE_DIR,
    FOLD_1,
    FOLD_2,
    N_OUTPUT,
    P_MAX,
    P_MIN,
    T_SWEEP,
    static_response,
)
from scripts.time_evolution import PARAMS, mean_field_rhs


UP_FILE = DATA_DIR / "up_sweep.csv"
DOWN_FILE = DATA_DIR / "down_sweep.csv"
FIGURE_FILE = FIGURE_DIR / "drive_sweep_hysteresis.png"
P_COMPARE = 0.363854346837  # same drive power used in Experiments B and D


# 1. Read the saved E1 trajectory to obtain its actual final FOUR-dimensional state.
def load_up_sweep():
    if not UP_FILE.is_file():
        raise FileNotFoundError(
            f"E1 CSV not found: {UP_FILE}\n"
            "Run from the project root: python -m scripts.drive.drive_sweep_up"
        )

    data = np.genfromtxt(UP_FILE, delimiter=",", names=True, encoding="utf-8")
    required = {
        "time", "drive_power", "A_real", "A_imag",
        "B_real", "B_imag", "magnon_occupation",
    }
    missing = required.difference(data.dtype.names or ())
    if missing:
        raise ValueError(f"Missing E1 CSV columns: {sorted(missing)}")
    if data.ndim != 1 or len(data) < 2:
        raise ValueError("The E1 CSV must contain at least two time samples.")

    if not np.all(np.isfinite(data["drive_power"])):
        raise ValueError("E1 CSV contains non-finite drive powers.")
    if not np.isclose(data["drive_power"][-1], P_MAX, atol=1e-6, rtol=0):
        raise ValueError(
            f"E1 ended at P={data['drive_power'][-1]:.9f}, "
            f"but this E2 expects P_MAX={P_MAX:.9f}."
        )

    u0 = np.array(
        [data[name][-1] for name in ("A_real", "A_imag", "B_real", "B_imag")],
        dtype=float,
    )
    if not np.all(np.isfinite(u0)):
        raise ValueError("E1 final state contains NaN or infinity.")
    return data, u0


# 2. Continuously lower the drive POWER, not the amplitude.
def power_down(t):
    fraction = np.clip(t / T_SWEEP, 0.0, 1.0)
    return P_MAX + (P_MIN - P_MAX) * fraction


def down_rhs(t, u):
    omega_d = np.sqrt(max(float(power_down(t)), 0.0))
    return mean_field_rhs(t, u, PARAMS, omega_d)


def main():
    up, initial_state = load_up_sweep()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)

    # 3. Integrate downward, beginning from E1's final photon AND magnon amplitudes.
    times = np.linspace(0.0, T_SWEEP, N_OUTPUT)
    solution = solve_ivp(
        down_rhs,
        (0.0, T_SWEEP),
        initial_state,
        method="RK45",
        t_eval=times,
        rtol=1e-8,
        atol=1e-10,
        max_step=0.5,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    ar, ai, br, bi = solution.y
    power = power_down(solution.t)
    occupation = br**2 + bi**2
    if not np.all(np.isfinite(occupation)):
        raise RuntimeError("Non-finite magnon occupation in E2.")

    # Match E1's CSV column order so both datasets can be analyzed together.
    np.savetxt(
        DOWN_FILE,
        np.column_stack((solution.t, power, np.sqrt(power),
                         ar, ai, br, bi, occupation)),
        delimiter=",",
        header="time,drive_power,drive_amplitude,A_real,A_imag,B_real,B_imag,magnon_occupation",
        comments="",
        fmt="%.12e",
    )

    # 4. Comparison of up/down histories at precisely the same drive power.
    p_up = up["drive_power"]
    n_up = up["magnon_occupation"]
    if np.any(np.diff(p_up) <= 0) or np.any(np.diff(power) >= 0):
        raise ValueError("The E1/E2 drive powers are not monotonic as expected.")
    n_up_at_compare = np.interp(P_COMPARE, p_up, n_up)
    n_down_at_compare = np.interp(P_COMPARE, power[::-1], occupation[::-1])

    # 5. Overlay E1 and E2 with the same static S curve and fold markers.
    p_static, x_static = static_response()
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    ax.plot(p_static, x_static, linestyle="--", linewidth=1.1, alpha=0.65,
            label="Stationary solutions (including unstable)")
    ax.plot(p_up, n_up, linewidth=1.25, label="Upward sweep (E1)")
    ax.plot(power, occupation, linewidth=1.25, label="Downward sweep (E2)")
    ax.scatter([FOLD_1[0], FOLD_2[0]], [FOLD_1[1], FOLD_2[1]],
               s=33, zorder=5, label="Static fold points")
    ax.set(xlabel=r"Drive power $P=|\Omega_d|^2$",
           ylabel=r"Magnon occupation $|B|^2$",
           title="Experiment E: Dynamic Kerr Hysteresis")
    ax.set_xlim(P_MIN, P_MAX)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(FIGURE_FILE, dpi=300)
    plt.close(fig)

    print("Experiment E2: downward drive sweep completed.")
    print(f"Power range: [{P_MAX:.3f}, {P_MIN:.3f}]")
    print(f"Duration: {T_SWEEP:.1f}, samples: {N_OUTPUT}")
    print(f"E1 final / E2 initial occupation: {initial_state[2]**2 + initial_state[3]**2:.9f}")
    print(f"E2 final occupation: {occupation[-1]:.9f}")
    print(f"Fold 2 static threshold: P = {FOLD_2[0]:.9f}")
    print(f"At common P = {P_COMPARE:.9f}:")
    print(f"  Upward sweep occupation:   {n_up_at_compare:.9f}")
    print(f"  Downward sweep occupation: {n_down_at_compare:.9f}")
    print(f"  Difference (down - up):   {n_down_at_compare - n_up_at_compare:.9f}")
    print("Note: finite-speed jump powers need not equal the static fold powers.")
    print(f"CSV: {DOWN_FILE}")
    print(f"Figure: {FIGURE_FILE}")


if __name__ == "__main__":
    main()
