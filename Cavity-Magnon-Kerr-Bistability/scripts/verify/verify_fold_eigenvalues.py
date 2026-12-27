
import numpy as np

from scripts.bistability_steady_state import (
    Parameters,
    fold_points,
    response_function,
    reconstruct_amplitudes,
    jacobian,
)


def steady_state_residual(A, B, params, drive):
    """Evaluate the original two-mode equations."""

    dA = (
        -(params.kappa / 2 + 1j * params.delta_c) * A
        - 1j * params.g_m * B
    )

    dB = (
        -(params.gamma_m / 2
          + 1j * (params.delta_m + 2 * params.K * abs(B)**2)) * B
        - 1j * params.g_m * A
        - 1j * drive
    )

    return max(abs(dA), abs(dB))


def analyze_point(label, x, power, params):

    A, B = reconstruct_amplitudes(x, power, params)

    J = jacobian(A, B, params)

    eigenvalues = np.linalg.eigvals(J)

    closest = min(eigenvalues, key=abs)

    residual = steady_state_residual(
        A, B, params, np.sqrt(power)
    )

    print(f"\n{label}")
    print("-" * 50)

    print(f"Occupation x = {x:.10f}")
    print(f"Drive power  = {power:.10f}")

    print(f"Steady-state residual = {residual:.3e}")
    print(f"Determinant of J      = {np.linalg.det(J):.3e}")

    print("\nAll four eigenvalues:")

    for value in sorted(eigenvalues, key=abs):
        print(f"{value.real:+.8e} {value.imag:+.8e}j")

    print(f"\nClosest eigenvalue = {closest}")
    print(f"Absolute value     = {abs(closest):.3e}")

    return closest


def main():

    params = Parameters()
    folds = fold_points(params)

    print("=" * 60)
    print("Fold-point Eigenvalue Verification")
    print("=" * 60)

    dx = 1e-4

    fold_data = [
        ("Fold 1 (local maximum)",
         folds["x_fold_1"],
         folds["power_fold_1"]),

        ("Fold 2 (local minimum)",
         folds["x_fold_2"],
         folds["power_fold_2"]),
    ]

    for label, x_fold, p_fold in fold_data:

        print("\n" + "=" * 60)
        print(label)
        print("=" * 60)

        analyze_point(
            "Exact fold point",
            x_fold,
            p_fold,
            params
        )

        for sign, side in [
            (-1, "Below fold occupation"),
            (1, "Above fold occupation")
        ]:

            x = x_fold + sign * dx

            power = response_function(x, params)

            analyze_point(
                side,
                x,
                power,
                params
            )


if __name__ == "__main__":
    main()
