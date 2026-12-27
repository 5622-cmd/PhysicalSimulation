
import numpy as np

from scripts.bistability_steady_state import (
    Parameters,
    fold_points,
    positive_real_roots,
    reconstruct_amplitudes,
    jacobian,
)


def equations(u, params, drive_amplitude):
    """Original two-mode equations in four real variables."""

    a, b, c, d = u

    A = a + 1j * b
    B = c + 1j * d

    dA = (
        -(params.kappa / 2 + 1j * params.delta_c) * A
        - 1j * params.g_m * B
    )

    dB = (
        -(params.gamma_m / 2
          + 1j * (params.delta_m + 2 * params.K * abs(B)**2)) * B
        - 1j * params.g_m * A
        - 1j * drive_amplitude
    )

    return np.array([
        dA.real,
        dA.imag,
        dB.real,
        dB.imag
    ])


def numerical_jacobian(u, params, drive, h=1e-6):
    """Central finite-difference Jacobian."""

    J = np.zeros((4, 4))

    for j in range(4):
        du = np.zeros(4)
        du[j] = h

        J[:, j] = (
            equations(u + du, params, drive)
            - equations(u - du, params, drive)
        ) / (2 * h)

    return J


def main():

    params = Parameters()
    folds = fold_points(params)

    drive_power = (
        folds["power_min"] + folds["power_max"]
    ) / 2

    drive_amplitude = np.sqrt(drive_power)

    roots = positive_real_roots(drive_power, params)

    print("=" * 55)
    print("Jacobian Independent Verification")
    print("=" * 55)

    print(f"Drive power = {drive_power:.8f}")

    for i, x in enumerate(roots, start=1):

        A, B = reconstruct_amplitudes(
            x, drive_power, params
        )

        u = np.array([
            A.real,
            A.imag,
            B.real,
            B.imag
        ])

        J_analytic = jacobian(A, B, params)

        J_numeric = numerical_jacobian(
            u, params, drive_amplitude
        )

        max_error = np.max(
            np.abs(J_analytic - J_numeric)
        )

        scale = max(
            1.0, np.max(np.abs(J_numeric))
        )

        relative_error = max_error / scale

        residual = np.linalg.norm(
            equations(u, params, drive_amplitude),
            ord=np.inf
        )

        print(f"\nRoot {i}: x = {x:.10f}")
        print(f"Steady-state residual = {residual:.3e}")
        print(f"Maximum Jacobian error = {max_error:.3e}")
        print(f"Relative error = {relative_error:.3e}")

        if max_error < 1e-6 and residual < 1e-8:
            print("Result: PASS")
        else:
            print("Result: CHECK REQUIRED")


if __name__ == "__main__":
    main()
