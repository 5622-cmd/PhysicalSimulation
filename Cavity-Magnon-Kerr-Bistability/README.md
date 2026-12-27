
# Cavity-Magnon-Kerr-Bistability

**作者：占政诚、李俊成**

Theoretical analysis and numerical simulation of Kerr nonlinearity and bistability in cavity magnonics.

## 1. Project Overview

This project investigates Kerr nonlinearity and bistable dynamics in a strongly coupled cavity-magnon system.

The main objective is to reproduce and extend the theoretical and numerical results reported in previous studies of cavity magnon polaritons.

## 2. Research Objectives

- Understand the origin of magnon Kerr nonlinearity.
- Derive the effective nonlinear Hamiltonian.
- Investigate the conditions for bistability.
- Reproduce nonlinear response curves.
- Explore the effects of detuning and driving power.
- Investigate potential extensions beyond previous studies.

## 3. Theoretical Background

Topics covered:

- Cavity-magnon coupling
- Magnon Kerr effect
- Cavity magnon polaritons
- Effective Kerr nonlinearity
- Bistability and hysteresis
- Nonlinear dynamical stability

## 4. Computational Methods

Programming language: Python 3.11

Main libraries:

- NumPy
- SciPy
- Matplotlib
- Pandas

Numerical methods:

- Nonlinear equation solving
- Parameter-space scanning
- Stability analysis
- Numerical visualization

## 5. Project Structure

```text
Cavity-Magnon-Kerr-Bistability/
├── literature/
├── src/
├── scripts/
│   ├── drive/               # Up/down sweeps, hysteresis, sweep-rate study
│   ├── verify/              # Numerical consistency checks
│   ├── bistability_steady_state.py
│   ├── time_evolution.py
│   └── scan_drive_root_count.py
├── data/
│   ├── raw/
│   └── processed/
│       ├── steady_state/
│       ├── time_evolution/
│       └── drive_sweep/
├── figures/
│   ├── steady_state/         # Static branches and folds
│   ├── time/                 # Fixed-drive time evolution
│   └── drive/                # Power sweeps and hysteresis
├── notebooks/
├── reports/
├── theory/
├── environment.yml
├── .gitignore
└── README.md
```

Run the following commands **from the project root** (the directory containing
this README) after activating the `cavity-magnon` Conda environment:

```powershell
conda activate cavity-magnon

# Steady-state curve, data, and report
python -m scripts.bistability_steady_state

# Fixed-drive time evolution
python -m scripts.time_evolution

# Drive sweeps: E2 needs E1's saved up_sweep.csv
python -m scripts.drive.drive_sweep_up
python -m scripts.drive.drive_sweep_down

# Sweep-rate comparison (longer computation)
python -m scripts.drive.drive_sweep_rate_study

# Numerical verification
python -m scripts.verify.verify_cubic_roots
python -m scripts.verify.verify_fold_eigenvalues
python -m scripts.verify.verify_jacobian
python -m scripts.scan_drive_root_count
```

The scripts write processed CSV files under `data/processed/` and figures under
the appropriate `figures/` subfolder. Output locations are based on each
script's file location, so running the program does not depend on the terminal's
current directory, although module-based commands above do require starting
from the project root.

Running the steady-state script saves its automatically generated summary as
`reports/steady_state_generated_report.md`. This avoids overwriting the
manually extended `reports/steady_state_report.md`, which includes additional
verification and time-evolution analysis.

**Known source-file limitation:** `scripts/drive/drive_sweep_hysteresis.py` was
an empty, 0-byte file in the uploaded project; it has been left untouched. The
existing hysteresis plot is produced by `scripts.drive.drive_sweep_down`.

## 6. References

1. Wang et al., PRB (2016), Magnon Kerr effect in a strongly coupled cavity-magnon system.

2. Wang et al., PRL (2018), Cavity magnon polariton bistability.

## 7. Project Status

Currently setting up the computational environment and reviewing the theoretical foundations.

Numerical reproduction and further investigations will be carried out in subsequent stages.
