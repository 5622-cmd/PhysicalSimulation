
import numpy as np
import matplotlib.pyplot as plt

from scipy.integrate import solve_ivp
from pathlib import Path


# ============================================================
# 1. Model parameters
# ============================================================

PARAMS = {
    "delta_c": 2.0,
    "delta_m": -2.0,
    "g_m": 0.5,
    "kappa": 0.5,
    "gamma_m": 0.2,
    "K": 1.0,
}


# ============================================================
# 2. Driving parameters
# ============================================================

DRIVE_POWER = 0.363854346837
OMEGA_D = np.sqrt(DRIVE_POWER)


# ============================================================
# 3. Time integration parameters
# ============================================================

T_START = 0.0
T_END = 200.0

N_POINTS = 2000

RTOL = 1e-9
ATOL = 1e-11
MAX_STEP = 0.1

T_EVAL = np.linspace(T_START, T_END, N_POINTS)


# ============================================================
# 4. Analytical steady-state parameters
# ============================================================

LOW_OCCUPATION = 0.097534213910
HIGH_OCCUPATION = 1.317850401475

# Small perturbation applied to the high-branch state
HIGH_BRANCH_PERTURBATION = 0.02


# ============================================================
# 5. Effective parameters
# ============================================================

def effective_parameters(params):

    delta_c = params["delta_c"]
    g_m = params["g_m"]
    kappa = params["kappa"]

    delta_m = params["delta_m"]
    gamma_m = params["gamma_m"]

    D_c = delta_c**2 + (kappa / 2)**2

    delta_eff = delta_m - g_m**2 * delta_c / D_c

    gamma_eff = gamma_m + g_m**2 * kappa / D_c

    return delta_eff, gamma_eff


# ============================================================
# 6. Reconstruct steady-state amplitudes
# ============================================================

def steady_state_amplitudes(x, params, omega_d):

    delta_eff, gamma_eff = effective_parameters(params)

    delta_m = params["delta_m"]
    g_m = params["g_m"]
    kappa = params["kappa"]
    delta_c = params["delta_c"]
    K = params["K"]

    B = -1j * omega_d / (
        gamma_eff / 2
        + 1j * (delta_eff + 2 * K * x)
    )

    A = -1j * g_m * B / (
        kappa / 2 + 1j * delta_c
    )

    return A, B


# ============================================================
# 7. Full two-mode mean-field equations
# ============================================================

def mean_field_rhs(t, u, params, omega_d):

    A_r, A_i, B_r, B_i = u

    delta_c = params["delta_c"]
    delta_m = params["delta_m"]

    g_m = params["g_m"]

    kappa = params["kappa"]
    gamma_m = params["gamma_m"]

    K = params["K"]

    # Magnon occupation
    n_m = B_r**2 + B_i**2

    # Kerr nonlinear frequency shift
    delta_nl = delta_m + 2 * K * n_m

    # Photon equations
    dA_r = (
        -kappa / 2 * A_r
        + delta_c * A_i
        + g_m * B_i
    )

    dA_i = (
        -kappa / 2 * A_i
        - delta_c * A_r
        - g_m * B_r
    )

    # Magnon equations
    dB_r = (
        -gamma_m / 2 * B_r
        + delta_nl * B_i
        + g_m * A_i
    )

    dB_i = (
        -gamma_m / 2 * B_i
        - delta_nl * B_r
        - g_m * A_r
        - omega_d
    )

    return np.array([
        dA_r,
        dA_i,
        dB_r,
        dB_i
    ])


# ============================================================
# 8. Run one time-evolution experiment
# ============================================================

def run_simulation(
    label,
    u0,
    expected_occupation,
    figure_path,
    data_path
):

    print("\n" + "=" * 60)
    print(f"Experiment: {label}")
    print("=" * 60)

    # Numerical integration
    solution = solve_ivp(
        mean_field_rhs,
        (T_START, T_END),
        u0,
        args=(PARAMS, OMEGA_D),
        method="RK45",
        t_eval=T_EVAL,
        rtol=RTOL,
        atol=ATOL,
        max_step=MAX_STEP
    )

    if not solution.success:
        raise RuntimeError(solution.message)

    # Extract real variables
    A_r = solution.y[0]
    A_i = solution.y[1]

    B_r = solution.y[2]
    B_i = solution.y[3]

    # Magnon occupation
    n_m = B_r**2 + B_i**2

    # Numerical accuracy
    initial_occupation = n_m[0]
    final_occupation = n_m[-1]

    absolute_error = abs(
        final_occupation - expected_occupation
    )

    relative_error = (
        absolute_error / abs(expected_occupation)
    )

    # Print results
    print(f"Initial occupation: {initial_occupation:.12f}")

    print(f"Final occupation: {final_occupation:.12f}")

    print(f"Analytical occupation: {expected_occupation:.12f}")

    print(f"Absolute error: {absolute_error:.6e}")

    print(f"Relative error: {relative_error:.6e}")

    # --------------------------------------------------------
    # Save time-series data
    # --------------------------------------------------------

    data = np.column_stack((
        solution.t,
        A_r,
        A_i,
        B_r,
        B_i,
        n_m
    ))

    np.savetxt(
        data_path,
        data,
        delimiter=",",
        header="time,A_real,A_imag,B_real,B_imag,magnon_occupation",
        comments="",
        fmt="%.12e"
    )

    # --------------------------------------------------------
    # Plot time evolution
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(
        solution.t,
        n_m,
        label="Numerical evolution"
    )

    ax.axhline(
        expected_occupation,
        linestyle="--",
        label="Analytical steady state"
    )

    ax.set_xlabel("Time")
    ax.set_ylabel("Magnon occupation $|B|^2$")

    ax.set_title(f"Magnon Time Evolution: {label}")

    ax.legend()
    ax.grid(alpha=0.3)

    fig.tight_layout()

    fig.savefig(
        figure_path,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print(f"Figure saved: {figure_path}")
    print(f"Data saved: {data_path}")

    return final_occupation


# ============================================================
# 9. Main program
# ============================================================

def main():

    print("=" * 60)
    print("Cavity Magnon Kerr Bistability")
    print("Fixed-drive time-evolution simulations")
    print("=" * 60)

    print(f"Drive power: {DRIVE_POWER:.12f}")

    print(f"Drive amplitude: {OMEGA_D:.12f}")

    # Create output directories
    project_root = Path(__file__).resolve().parents[1]
    figure_dir = project_root / "figures" / "time"

    data_dir = project_root / "data" / "processed" / "time_evolution"

    figure_dir.mkdir(parents=True, exist_ok=True)

    data_dir.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------------
    # Experiment D1: Low-occupation branch
    # --------------------------------------------------------

    u0_low = np.zeros(4)

    run_simulation(
        label="Low occupation branch",
        u0=u0_low,
        expected_occupation=LOW_OCCUPATION,
        figure_path=figure_dir / "time_evolution_low_branch.png",
        data_path=data_dir / "low_branch.csv"
    )

    # --------------------------------------------------------
    # Experiment D2: High-occupation branch
    # --------------------------------------------------------

    A_high, B_high = steady_state_amplitudes(
        HIGH_OCCUPATION,
        PARAMS,
        OMEGA_D
    )

    # Perturb the real part of the magnon amplitude
    u0_high = np.array([
        A_high.real,
        A_high.imag,
        B_high.real + HIGH_BRANCH_PERTURBATION,
        B_high.imag
    ])

    print("\nHigh-branch reference steady state:")

    print(f"A_ss = {A_high}")
    print(f"B_ss = {B_high}")

    print("\nActual perturbed initial state:")

    A0 = u0_high[0] + 1j * u0_high[1]
    B0 = u0_high[2] + 1j * u0_high[3]

    print(f"A(0) = {A0}")
    print(f"B(0) = {B0}")

    print(f"Initial occupation = {abs(B0)**2:.12f}")

    run_simulation(
        label="High occupation branch",
        u0=u0_high,
        expected_occupation=HIGH_OCCUPATION,
        figure_path=figure_dir / "time_evolution_high_branch.png",
        data_path=data_dir / "high_branch.csv"
    )

    print("\n" + "=" * 60)
    print("All simulations completed successfully.")
    print("=" * 60)


if __name__ == "__main__":
    main()
