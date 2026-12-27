import numpy as np

from scripts.bistability_steady_state import (
    Parameters,
    effective_parameters,
    positive_real_roots,
)


def main():

    # 1. Load the model parameters
    params = Parameters()

    # 2. Set the drive power
    drive_power = 0.36385435

    # 3. Calculate effective parameters
    delta_eff, gamma_eff = effective_parameters(params)
    K = params.K

    # 4. Construct the cubic polynomial
    coefficients = [
        4.0 * K**2,
        4.0 * K * delta_eff,
        delta_eff**2 + (gamma_eff / 2.0)**2,
        -drive_power,
    ]

    # 5. Calculate all raw roots
    raw_roots = np.roots(coefficients)

    # 6. Obtain physical roots
    physical_roots = positive_real_roots(
        drive_power, params
    )

    print("=" * 55)
    print("Cubic equation verification")
    print("=" * 55)

    print("\nRaw roots:")
    for root in raw_roots:
        print(root)

    print("\nPhysical roots:")
    for root in physical_roots:
        print(root)

    # 7. Check the residuals
    print("\nResidual verification:")

    for i, x in enumerate(physical_roots):

        polynomial_residual = np.polyval(
            coefficients, x
        )

        response = x * (
            (delta_eff + 2.0 * K * x)**2
            + (gamma_eff / 2.0)**2
        )

        response_residual = response - drive_power

        print(f"\nRoot {i + 1}: x = {x:.10f}")
        print(f"Polynomial residual = {polynomial_residual:.3e}")
        print(f"Response residual = {response_residual:.3e}")


if __name__ == "__main__":
    main()