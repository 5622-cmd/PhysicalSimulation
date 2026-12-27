"""Experiment G2: reproduce Wang et al., PRL 120, 057202 (2018), Fig. 2.

This script reproduces the PAPER'S FITTED ONE-LP-MODE THEORY CURVES (Eq. 2),
not the experimental data points and not a full two-mode nonlinear simulation.

Reference: https://doi.org/10.1103/PhysRevLett.120.057202
Public preprint: https://arxiv.org/abs/1707.06509

Usage from project root:
    python -m scripts.reproduction.prl2018_bistability

Inputs are expressed in frequency units f = omega/(2*pi): MHz, power in mW.
The coefficient c_frequency = c/(2*pi)^3 thus has units MHz^3/mW.
No experimental measurements are manufactured or digitized.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Resolve from this script; running from any working directory is safe.
PROJECT_ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = PROJECT_ROOT / "figures" / "literature_reproduction"
DATA_DIR = PROJECT_ROOT / "data" / "processed" / "literature_reproduction"
REPORT_DIR = PROJECT_ROOT / "reports"

GAMMA_LP_MHZ = 10.65  # Paper Fig. 2 caption, gamma_LP/(2*pi)


@dataclass(frozen=True)
class Curve:
    title: str
    delta_mhz: float | None
    power_mw: float | None
    c_mhz3_per_mw: float


# Paper Fig. 2(a), top to bottom (caption).
POWER_CASES = (
    Curve("Fig. 2(a) top", -14.1, None, 3.15),
    Curve("Fig. 2(a) middle", -12.1, None, 3.55),
    Curve("Fig. 2(a) bottom", -10.1, None, 3.82),
)

# Paper Fig. 2(b), top to bottom (caption). Input power in dBm.
DETUNING_CASES = (
    Curve("Fig. 2(b) top (25 dBm)", None, 10 ** (25 / 10), 1.85),
    Curve("Fig. 2(b) middle (23 dBm)", None, 10 ** (23 / 10), 2.52),
    Curve("Fig. 2(b) bottom (21 dBm)", None, 10 ** (21 / 10), 3.22),
)


def cubic_polynomial_coefficients(delta_mhz: float, c_value: float, power_mw: float):
    """x^3 + 2 delta x^2 + [delta^2+(gamma/2)^2] x - cP = 0."""
    return np.array([
        1.0,
        2.0 * delta_mhz,
        delta_mhz**2 + (GAMMA_LP_MHZ / 2.0)**2,
        -c_value * power_mw,
    ], dtype=float)


def response(x_mhz: float, delta_mhz: float) -> float:
    return x_mhz * ((x_mhz + delta_mhz)**2 + (GAMMA_LP_MHZ / 2.0)**2)


def response_derivative(x_mhz: float, delta_mhz: float) -> float:
    """Reduced driven Kerr-mode Jacobian determinant, apart from scale."""
    return (x_mhz + delta_mhz) * (3 * x_mhz + delta_mhz) + (GAMMA_LP_MHZ / 2)**2


def physical_roots(delta_mhz: float, c_value: float, power_mw: float) -> list[float]:
    raw = np.roots(cubic_polynomial_coefficients(delta_mhz, c_value, power_mw))
    roots = sorted(float(max(0.0, r.real)) for r in raw
                   if abs(r.imag) < 1e-7 and r.real > -1e-9)
    distinct = []
    for root in roots:
        if not distinct or abs(root - distinct[-1]) > 1e-7:
            distinct.append(root)
    return distinct


def stable_roots(delta_mhz: float, c_value: float, power_mw: float) -> list[float]:
    return [x for x in physical_roots(delta_mhz, c_value, power_mw)
            if response_derivative(x, delta_mhz) > 1e-8]


def fold_points(delta_mhz: float, c_value: float) -> list[tuple[float, float, str]]:
    """For a positive frequency-shift coefficient, return physical folds.

    Sorted by increasing frequency shift x, rather than power.
    """
    candidates = np.roots([3.0, 4.0 * delta_mhz,
                           delta_mhz**2 + (GAMMA_LP_MHZ / 2.0)**2])
    x_values = sorted(float(v.real) for v in candidates
                      if abs(v.imag) < 1e-8 and v.real > 0)
    result = []
    for idx, x in enumerate(x_values):
        p = response(x, delta_mhz) / c_value
        if p > 0:
            result.append((x, p, "local_max" if idx == 0 else "local_min"))
    return result


def follow_adiabatic_branch(control_values: np.ndarray, curve: Curve,
                             axis: str) -> np.ndarray:
    """Follow nearest stable fixed point; a QUASISTATIC selection, not ODE dynamics."""
    selection = []
    last = None
    for v in control_values:
        if axis == "power":
            delta, power = float(curve.delta_mhz), float(v)
        else:
            delta, power = float(v), float(curve.power_mw)
        candidates = stable_roots(delta, curve.c_mhz3_per_mw, power)
        if not candidates:
            raise RuntimeError(f"No stable LP equilibrium at {delta=}, {power=}")
        x = min(candidates, key=lambda z: abs(z - last)) if last is not None else min(candidates)
        selection.append(x)
        last = x
    return np.asarray(selection)


def write_csv(filename: str, columns: list[str], records: list[list[object]]):
    with (DATA_DIR / filename).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(records)


def build_power_figure():
    powers = np.linspace(0, 350, 1401)
    root_records, scan_records, fold_records = [], [], []
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.3), sharey=True)
    for ax, curve in zip(axes, POWER_CASES):
        delta, c = float(curve.delta_mhz), curve.c_mhz3_per_mw
        up = follow_adiabatic_branch(powers, curve, "power")
        down = follow_adiabatic_branch(powers[::-1], curve, "power")[::-1]
        stable_p, stable_x, unstable_p, unstable_x = [], [], [], []
        for p, uf, df in zip(powers, up, down):
            scan_records.append([curve.title, delta, c, p, uf, df])
            for idx, x in enumerate(physical_roots(delta, c, p)):
                det = response_derivative(x, delta)
                stability = "stable" if det > 1e-8 else ("unstable" if det < -1e-8 else "critical")
                root_records.append([curve.title, delta, c, p, idx + 1, x,
                                     stability, det, response(x, delta) - c*p])
                if stability == "stable":
                    stable_p.append(p); stable_x.append(x)
                else:
                    unstable_p.append(p); unstable_x.append(x)
        ax.scatter(stable_p, stable_x, s=3, color="#8b929a", alpha=0.35,
                   linewidths=0, label="Stable LP solutions")
        ax.scatter(unstable_p, unstable_x, s=3, color="#d48055", alpha=0.65,
                   linewidths=0, label="Unstable LP solutions")
        ax.plot(powers, up, color="#1665a4", lw=1.65, label="Forward (quasistatic)")
        ax.plot(powers, down, color="#24a58a", lw=1.35, ls="--", label="Backward (quasistatic)")
        for x_fold, p_fold, label in fold_points(delta, c):
            ax.plot([p_fold], [x_fold], "o", ms=5.0, color="#b22a45")
            fold_records.append([curve.title, delta, c, label, x_fold, p_fold])
        ax.set_title(f"$\\delta_{{LP}}/2\\pi={delta:g}$ MHz; $c/(2\\pi)^3={c:g}$")
        ax.set_xlabel("Drive power $P_d$ (mW)")
        ax.set_xlim(0, 350); ax.set_ylim(-0.5, 20.2)
        ax.grid(alpha=0.22)
    axes[0].set_ylabel("LP frequency shift $\\Delta_{LP}/2\\pi$ (MHz)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.0), fontsize=9)
    fig.suptitle("G2: Reproducing PRL 2018 Fig. 2(a) fitted LP model (not measured data)", fontsize=13)
    fig.tight_layout(rect=[0, 0.065, 1, 0.94])
    fig.savefig(FIG_DIR / "g2_fig2a_power_sweeps.png", dpi=220)
    plt.close(fig)
    write_csv("g2_fig2a_power_roots.csv", ["case", "delta_lp_mhz", "c_mhz3_per_mw",
              "power_mw", "root_order", "lp_shift_mhz", "local_linear_stability",
              "response_derivative_mhz2", "cubic_residual_mhz3"], root_records)
    write_csv("g2_fig2a_folds.csv", ["case", "delta_lp_mhz", "c_mhz3_per_mw",
              "fold_type", "lp_shift_mhz", "drive_power_mw"], fold_records)
    write_csv("g2_fig2a_quasistatic.csv", ["case", "delta_lp_mhz", "c_mhz3_per_mw",
              "power_mw", "forward_lp_shift_mhz", "backward_lp_shift_mhz"], scan_records)
    return fold_records


def build_detuning_figure():
    detunings = np.linspace(-60, 60, 1201)
    root_records, scan_records = [], []
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.3), sharey=True)
    for ax, curve in zip(axes, DETUNING_CASES):
        p, c = float(curve.power_mw), curve.c_mhz3_per_mw
        forward = follow_adiabatic_branch(detunings, curve, "detuning")
        backward = follow_adiabatic_branch(detunings[::-1], curve, "detuning")[::-1]
        stable_d, stable_x, unstable_d, unstable_x = [], [], [], []
        for d, xf, xb in zip(detunings, forward, backward):
            scan_records.append([curve.title, p, c, d, xf, xb])
            for idx, x in enumerate(physical_roots(d, c, p)):
                deriv = response_derivative(x, d)
                classification = "stable" if deriv > 1e-8 else ("unstable" if deriv < -1e-8 else "critical")
                root_records.append([curve.title, p, c, d, idx + 1, x,
                                     classification, deriv, response(x,d) - c*p])
                if classification == "stable":
                    stable_d.append(d); stable_x.append(x)
                else:
                    unstable_d.append(d); unstable_x.append(x)
        ax.scatter(stable_d, stable_x, s=3, color="#8b929a", alpha=0.35, linewidths=0)
        ax.scatter(unstable_d, unstable_x, s=3, color="#d48055", alpha=0.65, linewidths=0)
        ax.plot(detunings, forward, color="#1665a4", lw=1.65, label="Forward (quasistatic)")
        ax.plot(detunings, backward, color="#24a58a", lw=1.35, ls="--", label="Backward (quasistatic)")
        ax.set_title(f"$P_d={p:.2f}$ mW; $c/(2\\pi)^3={c:g}$")
        ax.set_xlabel("LP drive detuning $\\delta_{LP}/2\\pi$ (MHz)")
        ax.set_xlim(-60, 60); ax.set_ylim(-0.5, 22)
        ax.grid(alpha=0.22)
    axes[0].set_ylabel("LP frequency shift $\\Delta_{LP}/2\\pi$ (MHz)")
    fig.suptitle("G2: Reproducing PRL 2018 Fig. 2(b) fitted LP model (not measured data)", fontsize=13)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2,
               bbox_to_anchor=(0.5, 0.0), fontsize=9)
    fig.tight_layout(rect=[0, 0.065, 1, 0.94])
    fig.savefig(FIG_DIR / "g2_fig2b_detuning_sweeps.png", dpi=220)
    plt.close(fig)
    write_csv("g2_fig2b_detuning_roots.csv", ["case", "power_mw", "c_mhz3_per_mw",
              "delta_lp_mhz", "root_order", "lp_shift_mhz", "local_linear_stability",
              "response_derivative_mhz2", "cubic_residual_mhz3"], root_records)
    write_csv("g2_fig2b_quasistatic.csv", ["case", "power_mw", "c_mhz3_per_mw",
              "delta_lp_mhz", "forward_lp_shift_mhz", "backward_lp_shift_mhz"], scan_records)


def benchmark_150mw():
    curve = POWER_CASES[0]
    delta = float(curve.delta_mhz); c = curve.c_mhz3_per_mw
    p = 150.0
    roots = physical_roots(delta, c, p)
    expected_rounded = [3.22, 9.44, 15.54]
    assert len(roots) == 3, f"Expected three physical roots at P=150 mW, got {roots}"
    assert np.allclose(roots, expected_rounded, atol=0.01), (roots, expected_rounded)
    row_data = []
    for i, x in enumerate(roots):
        deriv = response_derivative(x, delta)
        error = abs(response(x, delta) - c*p)
        assert error < 1e-9, f"Large cubic residual {error}"
        row_data.append([p, delta, c, i+1, x,
                         "stable" if deriv > 0 else "unstable", deriv, error])
    write_csv("g2_150mW_reference.csv", ["power_mw", "delta_lp_mhz", "c_mhz3_per_mw",
              "root_order", "lp_shift_mhz", "local_linear_stability",
              "response_derivative_mhz2", "absolute_residual_mhz3"], row_data)
    return roots, row_data


def write_report(roots, folds):
    folded = [row for row in folds if row[0] == POWER_CASES[0].title]
    maxfold = next(row for row in folded if row[3] == "local_max")
    minfold = next(row for row in folded if row[3] == "local_min")
    text = f"""# Experiment G2：2018 PRL 的 LP Kerr 双稳态理论曲线定量复现

> 复现范围：**原文 Fig. 2(a)、2(b) 采用的拟合单 LP 模式理论曲线**。本实验未导入论文原始实验测量点，也未重新拟合实验参数，更不是全两模非线性透射谱计算。全部数值来自论文明确给出的拟合参数。

## 1. 论文与模型

Wang *et al.*, **Bistability of Cavity Magnon Polaritons**, *Physical Review Letters* **120**, 057202 (2018)，DOI：<https://doi.org/10.1103/PhysRevLett.120.057202>。开放预印本：<https://arxiv.org/abs/1707.06509>。

原文 Eq. (2) 使用频移 $\\Delta_{{\\mathrm{{LP}}}}$ 和驱动失谐 $\\delta_{{\\mathrm{{LP}}}}$。将所有角频率除以 $2\\pi$，以 MHz 表示，定义 $x=\\Delta_{{\\mathrm{{LP}}}}/(2\\pi)$、$d=\\delta_{{\\mathrm{{LP}}}}/(2\\pi)$、$\\gamma=\\gamma_{{\\mathrm{{LP}}}}/(2\\pi)$、$C=c/(2\\pi)^3$，则：

$$
\\boxed{{x\\left[(x+d)^2+\\left(\\frac{{\\gamma}}{{2}}\\right)^2\\right]=CP_d}}
$$

其中 $\\gamma=10.65\\,\\mathrm{{MHz}}$，$P_d$ 以 mW 表示，$C$ 单位为 MHz³/mW。这个单位变换避免将 MHz 与 rad/s 混用。

写成三次方程：

$$
x^3+2dx^2+\\left[d^2+\\left(\\frac{{\\gamma}}{{2}}\\right)^2\\right]x-CP_d=0.
$$

程序用 `numpy.roots` 求取全部非负实根，并计算代回原始响应方程的残差。

## 2. 原文参数（不是本项目拟合值）

**Fig. 2(a)：固定失谐，扫描驱动功率**

| 原文图中曲线 | $d$ (MHz) | $C$ (MHz³/mW) |
|---|---:|---:|
| 上 | -14.1 | 3.15 |
| 中 | -12.1 | 3.55 |
| 下 | -10.1 | 3.82 |

**Fig. 2(b)：固定驱动功率，扫描失谐**

| 原文图中曲线 | 功率 | 换算 $P_d$ (mW) | $C$ (MHz³/mW) |
|---|---|---:|---:|
| 上 | 25 dBm | {10**(25/10):.6f} | 1.85 |
| 中 | 23 dBm | {10**(23/10):.6f} | 2.52 |
| 下 | 21 dBm | {10**(21/10):.6f} | 3.22 |

注意：不同曲线的拟合系数 $C$ 不同；不应在不说明的情况下将它们强制设为单一值。

## 3. Fig. 2(a) 理论曲线复现

![G2 Fig2a 论文参数功率扫描](../figures/literature_reproduction/g2_fig2a_power_sweeps.png)

图中展示模型的全部实根、局部线性稳定性，以及按照相邻稳定解连续性构建的**准静态正反向扫描路径**。这些曲线是模型预测而非实验测量点；无真实扫速或噪声。

当 $d=-14.1\\,\\mathrm{{MHz}}$、$C=3.15\\,\\mathrm{{MHz^3/mW}}$ 时：

| 折叠点 | LP 频移 $x$ (MHz) | 驱动功率 (mW) |
|---|---:|---:|
| 低频移支终点（局部极大） | {maxfold[4]:.9f} | {maxfold[5]:.9f} |
| 高频移支起点（局部极小） | {minfold[4]:.9f} | {minfold[5]:.9f} |

因此，三实根窗口为：

$$
{minfold[5]:.6f} < P_d < {maxfold[5]:.6f}\\quad(\\mathrm{{mW}}).
$$

### 150 mW 三根基准检验

在 $P_d=150\\,\\mathrm{{mW}}$ 时，三根为：

$$
\\boxed{{x_1={roots[0]:.8f},\\quad x_2={roots[1]:.8f},\\quad x_3={roots[2]:.8f}\\;\\mathrm{{MHz}}.}}
$$

其中低根和高根在**单 LP Kerr 模型**中局部线性稳定，中根不稳定。全部方程残差记录于 `g2_150mW_reference.csv`。

## 4. Fig. 2(b) 理论曲线复现

![G2 Fig2b 论文参数失谐扫描](../figures/literature_reproduction/g2_fig2b_detuning_sweeps.png)

图中将 $25,23,21$ dBm 按 $P_d(\\mathrm{{mW}})=10^{{P_{{dBm}}/10}}$ 转换，随后对失谐 $d$ 扫描。正反向分支同样基于准静态稳定解跟踪，**不是**数值求解时间依赖的测量过程。

## 5. 局部线性稳定性的适用范围

对驱动 Kerr 单 LP 模型，定义 $F(x)=x[(x+d)^2+(\\gamma/2)^2]$。线性化后的判据等价于：

$$
\\frac{{dF}}{{dx}}=(x+d)(3x+d)+\\left(\\frac{{\\gamma}}{{2}}\\right)^2.
$$

在通常的单模 Kerr 平均场模型中，该量正时定点局部渐近稳定，负时不稳定，折叠点等于零。**这一判据不能代替前述 A–F4 中完整两模 $4\\times4$ Jacobian 的稳定性判定**。

## 6. 复现方法及产物

在项目根目录执行：

```powershell
conda activate cavity-magnon
python -m scripts.reproduction.prl2018_bistability
```

程序生成两张 PNG、六份 CSV 和本报告。所有产物均在独立目录保存，不覆盖已有 A–G1 实验。

## 7. 研究边界与后续工作

本实验是以原文公布的拟合参数**重建原文理论曲线**，不是独立拟合实验数据，也尚未计算非线性两模的探针透射谱 $S_{{21}}$。要完整复现实验测得的二维透射图，需要端口耦合、驱动效率、探针读出及原始实验数据等信息。
"""
    (REPORT_DIR / "g2_prl2018_reproduction_report.md").write_text(text, encoding="utf-8")


def main():
    for d in (FIG_DIR, DATA_DIR, REPORT_DIR):
        d.mkdir(parents=True, exist_ok=True)
    print("=" * 66)
    print("Experiment G2: quantitative reproduction of PRL 2018 Eq. (2)")
    print("Paper-fitted theory curves, NOT measured data or independent fits")
    print("=" * 66)
    folds = build_power_figure()
    print("Fig 2(a): three theory curves, folds, quasistatic sweeps saved.")
    build_detuning_figure()
    print("Fig 2(b): three theory curves, detuning sweeps saved.")
    roots, details = benchmark_150mw()
    print("P=150mW, d=-14.1MHz, C=3.15MHz^3/mW:")
    for i, row in enumerate(details):
        print(f"  x[{i+1}] = {row[4]:.9f} MHz, {row[5]}, residual = {row[7]:.3e} MHz^3")
    write_report(roots, folds)
    print("Saved figure folder:", FIG_DIR)
    print("Saved data folder:", DATA_DIR)
    print("Saved report:", REPORT_DIR / "g2_prl2018_reproduction_report.md")
    print("Experiment G2 completed successfully.")


if __name__ == "__main__":
    main()
