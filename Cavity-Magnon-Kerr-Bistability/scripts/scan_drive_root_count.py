from scripts.bistability_steady_state import (
    Parameters,
    positive_real_roots,
)


def main():

    params = Parameters()

    # Drive power values
    drive_powers = [
        0.001,
        0.05,
        0.36385435,
        0.8,
        1.0,
    ]

    print("=" * 55)
    print("Drive Power Scan")
    print("=" * 55)

    for power in drive_powers:

        roots = positive_real_roots(power, params)

        print(f"\nDrive power = {power:.8f}")
        print(f"Number of physical roots = {len(roots)}")

        for i, root in enumerate(roots):
            print(f"Root {i + 1}: x = {root:.10f}")


if __name__ == "__main__":
    main() 