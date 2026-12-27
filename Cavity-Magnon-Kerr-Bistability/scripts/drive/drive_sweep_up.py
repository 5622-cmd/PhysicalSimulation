"""Experiment E1: continuous upward power sweep for cavity-magnon Kerr dynamics.

Run from the repository root: python -m scripts.drive.drive_sweep_up
All parameters are dimensionless demonstration values.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Reuse the already verified full two-mode dynamical equations (Experiment D).
from scripts.time_evolution import PARAMS, mean_field_rhs


P_MIN = 0.0
P_MAX = 0.8
T_SWEEP = 4000.0
N_OUTPUT = 16001

# Reference fold points from Experiment C; not assumed to be dynamic jumps.
FOLD_1 = (0.7135862367, 0.3554173680)  # (power, occupation)
FOLD_2 = (0.0141224570, 1.0599672474)

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data" / "processed" / "drive_sweep"
FIGURE_DIR = PROJECT_ROOT / "figures" / "drive"


def power_at_time(t):
    """Power is ramped continuously and linearly from 0 to 0.8."""
    fraction = np.clip(t / T_SWEEP, 0.0, 1.0)
    return P_MIN + (P_MAX - P_MIN) * fraction


def sweep_rhs(t, u):
    """The *amplitude* entering the ODE is sqrt(power_at_time(t))."""
    omega_d = np.sqrt(power_at_time(t))
    return mean_field_rhs(t, u, PARAMS, omega_d)


def static_response():
    """Stationary S-curve (includes unstable roots), for comparison only."""
    dc, dm = PARAMS["delta_c"], PARAMS["delta_m"]
    g, kappa = PARAMS["g_m"], PARAMS["kappa"]
    gamma, K = PARAMS["gamma_m"], PARAMS["K"]
    d_c = dc**2 + (kappa / 2)**2
    delta_eff = dm - g**2 * dc / d_c
    gamma_eff = gamma + g**2 * kappa / d_c
    x = np.linspace(0.0, 2.0, 6001)
    power = x * ((delta_eff + 2 * K * x)**2 + (gamma_eff / 2)**2)
    mask = (power >= P_MIN) & (power <= P_MAX)
    return power[mask], x[mask]


def main():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)

    times = np.linspace(0.0, T_SWEEP, N_OUTPUT)
    initial_state = np.zeros(4)  # [Re A, Im A, Re B, Im B]
    solution = solve_ivp(
        sweep_rhs,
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
    power = power_at_time(solution.t)
    magnon_occupation = br**2 + bi**2
    if not np.isfinite(magnon_occupation).all():
        raise RuntimeError("Non-finite occupations: inspect the integration.")

    csv_path = DATA_DIR / "up_sweep.csv"
    np.savetxt(
        csv_path,
        np.column_stack((solution.t, power, np.sqrt(power),
                         ar, ai, br, bi, magnon_occupation)),
        delimiter=",",
        header="time,drive_power,drive_amplitude,A_real,A_imag,B_real,B_imag,magnon_occupation",
        comments="",
        fmt="%.12e",
    )

    p_static, x_static = static_response()
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(p_static, x_static, linestyle="--",
            label="Stationary solutions (including unstable)")
    ax.plot(power, magnon_occupation, linewidth=1.1,
            label="Dynamic upward sweep")
    ax.scatter([FOLD_1[0], FOLD_2[0]], [FOLD_1[1], FOLD_2[1]],
               s=35, zorder=4, label="Analytical fold points")
    ax.set(xlabel=r"Drive power $P=|\Omega_d|^2$",
           ylabel=r"Magnon occupation $|B|^2$",
           title="Experiment E1: Upward Drive Sweep")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    figure_path = FIGURE_DIR / "drive_sweep_up.png"
    fig.savefig(figure_path, dpi=300)
    plt.close(fig)

    print("Experiment E1: upward drive sweep completed.")
    print(f"Power range: [{P_MIN:.3f}, {P_MAX:.3f}]")
    print(f"Sweep duration: {T_SWEEP:.1f}, samples: {N_OUTPUT}")
    print(f"Initial occupation: {magnon_occupation[0]:.9f}")
    print(f"Final occupation: {magnon_occupation[-1]:.9f}")
    print(f"Fold 1 static threshold: P = {FOLD_1[0]:.9f}")
    print("Note: a finite-speed dynamic jump need not occur at this exact power.")
    print(f"CSV: {csv_path}")
    print(f"Figure: {figure_path}")


if __name__ == "__main__":
    main()
