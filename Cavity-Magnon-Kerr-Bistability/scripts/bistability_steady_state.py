"""Cavity-magnon Kerr bistability: steady-state solver and data exporter.

This script:
1. Solves the steady-state cubic over a drive-power sweep.
2. Reconstructs the full two-mode steady state (A, B).
3. Classifies each solution with the full 4x4 real Jacobian.
4. Saves PNG, CSV, JSON, and Markdown outputs.

All parameters in this first example are dimensionless demonstration values,
not experimental YIG parameters.
"""

from dataclasses import asdict, dataclass
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


@dataclass(frozen=True)
class Parameters:
    """All frequencies and rates use the same normalized unit."""

    delta_c: float = 2.0
    delta_m: float = -2.0
    g_m: float = 0.5
    kappa: float = 0.5
    gamma_m: float = 0.2
    K: float = 1.0


def effective_parameters(params: Parameters) -> tuple[float, float]:
    denominator = params.delta_c**2 + (params.kappa / 2.0) ** 2
    delta_eff = params.delta_m - params.g_m**2 * params.delta_c / denominator
    gamma_eff = params.gamma_m + params.g_m**2 * params.kappa / denominator
    return delta_eff, gamma_eff


def response_function(x: float, params: Parameters) -> float:
    delta_eff, gamma_eff = effective_parameters(params)
    return x * ((delta_eff + 2.0 * params.K * x) ** 2 + (gamma_eff / 2.0) ** 2)


def fold_points(params: Parameters) -> dict:
    delta_eff, gamma_eff = effective_parameters(params)
    K = params.K
    discriminant = 4.0 * delta_eff**2 - 3.0 * gamma_eff**2

    if K == 0.0:
        raise ValueError("K = 0: no Kerr nonlinearity, so no Kerr folds.")
    if K * delta_eff >= 0.0:
        raise ValueError("Positive folds require K * Delta_eff < 0.")
    if discriminant <= 0.0:
        raise ValueError("Two distinct folds require |Delta_eff| > sqrt(3)*Gamma_eff/2.")

    center = -delta_eff / (3.0 * K)
    offset = np.sqrt(discriminant) / (12.0 * abs(K))
    x1 = center - offset  # local maximum
    x2 = center + offset  # local minimum
    if x1 <= 0.0 or x2 <= 0.0:
        raise ValueError("The calculated fold occupations are not both positive.")

    p1 = response_function(x1, params)
    p2 = response_function(x2, params)
    return {
        "x_fold_1": float(x1),
        "x_fold_2": float(x2),
        "power_fold_1": float(p1),
        "power_fold_2": float(p2),
        "power_max": float(p1),
        "power_min": float(p2),
    }


def positive_real_roots(drive_power: float, params: Parameters,
                        imag_tolerance: float = 1e-7,
                        duplicate_tolerance: float = 1e-7) -> list[float]:
    delta_eff, gamma_eff = effective_parameters(params)
    K = params.K
    coefficients = [
        4.0 * K**2,
        4.0 * K * delta_eff,
        delta_eff**2 + (gamma_eff / 2.0) ** 2,
        -drive_power,
    ]
    raw_roots = np.roots(coefficients)
    candidates = sorted(
        max(0.0, float(root.real))
        for root in raw_roots
        if abs(root.imag) < imag_tolerance and root.real >= -imag_tolerance
    )
    unique = []
    for root in candidates:
        if not unique or abs(root - unique[-1]) > duplicate_tolerance:
            unique.append(root)
    return unique


def reconstruct_amplitudes(x: float, drive_power: float,
                           params: Parameters) -> tuple[complex, complex]:
    delta_eff, gamma_eff = effective_parameters(params)
    omega_drive = np.sqrt(max(drive_power, 0.0))
    denominator = delta_eff + 2.0 * params.K * x - 0.5j * gamma_eff
    B = -omega_drive / denominator
    A = -params.g_m * B / (params.delta_c - 0.5j * params.kappa)
    return A, B


def jacobian(A: complex, B: complex, params: Parameters) -> np.ndarray:
    u3, u4 = B.real, B.imag
    dc, dm = params.delta_c, params.delta_m
    gm, kappa, gamma_m, K = params.g_m, params.kappa, params.gamma_m, params.K
    return np.array([
        [-kappa / 2.0, dc, 0.0, gm],
        [-dc, -kappa / 2.0, -gm, 0.0],
        [0.0, gm, -gamma_m / 2.0 + 4.0 * K * u3 * u4,
         dm + 2.0 * K * u3**2 + 6.0 * K * u4**2],
        [-gm, 0.0, -dm - 6.0 * K * u3**2 - 2.0 * K * u4**2,
         -gamma_m / 2.0 - 4.0 * K * u3 * u4],
    ], dtype=float)


def classify_stability(A: complex, B: complex, params: Parameters,
                       tolerance: float = 1e-8) -> tuple[str, np.ndarray]:
    eigenvalues = np.linalg.eigvals(jacobian(A, B, params))
    max_real = float(np.max(eigenvalues.real))
    if max_real < -tolerance:
        status = "stable"
    elif max_real > tolerance:
        status = "unstable"
    else:
        status = "marginal"
    return status, eigenvalues


def scan_steady_states(params: Parameters, folds: dict,
                       number_of_points: int = 1000) -> tuple[list[dict], dict]:
    """Return one CSV-ready row per distinct positive steady-state solution."""
    powers = np.linspace(0.0, 1.12 * folds["power_max"], number_of_points)
    rows: list[dict] = []
    plot_data = {
        branch: {"stable": np.full(number_of_points, np.nan),
                 "unstable": np.full(number_of_points, np.nan),
                 "marginal": np.full(number_of_points, np.nan)}
        for branch in ("low", "middle", "high")
    }

    for i, power in enumerate(powers):
        roots = positive_real_roots(float(power), params)
        if len(roots) == 0:
            continue
        if len(roots) == 1:
            # Outside the bistable window, only the low or high branch remains.
            branch_names = ["low" if power < folds["power_min"] else "high"]
        elif len(roots) == 2:
            # At a fold, two branches coalesce numerically into one distinct root.
            branch_names = ["low", "high"]
        else:
            branch_names = ["low", "middle", "high"]

        for solution_index, (x, branch) in enumerate(zip(roots, branch_names), start=1):
            A, B = reconstruct_amplitudes(x, float(power), params)
            status, eigenvalues = classify_stability(A, B, params)
            max_real = float(np.max(eigenvalues.real))
            row = {
                "drive_power": float(power),
                "drive_amplitude": float(np.sqrt(max(power, 0.0))),
                "solution_index": solution_index,
                "branch": branch,
                "magnon_occupation": float(x),
                "Re_A": float(A.real),
                "Im_A": float(A.imag),
                "Re_B": float(B.real),
                "Im_B": float(B.imag),
                "max_real_eigenvalue": max_real,
                "stability": status,
            }
            # Store all four eigenvalues, ordered by descending real part.
            eigenvalues = sorted(eigenvalues, key=lambda value: value.real, reverse=True)
            for j, value in enumerate(eigenvalues, start=1):
                row[f"lambda_{j}_real"] = float(value.real)
                row[f"lambda_{j}_imag"] = float(value.imag)
            rows.append(row)
            plot_data[branch][status][i] = x

    return rows, {"drive_powers": powers, "branches": plot_data}


def selected_drive_rows(params: Parameters, drive_power: float) -> list[dict]:
    rows = []
    for solution_index, x in enumerate(positive_real_roots(drive_power, params), start=1):
        A, B = reconstruct_amplitudes(x, drive_power, params)
        status, eigenvalues = classify_stability(A, B, params)
        eigenvalues = sorted(eigenvalues, key=lambda value: value.real, reverse=True)
        branch = ("low", "middle", "high")[solution_index - 1]
        row = {
            "drive_power": float(drive_power),
            "solution_index": solution_index,
            "branch": branch,
            "magnon_occupation": float(x),
            "Re_A": float(A.real),
            "Im_A": float(A.imag),
            "Re_B": float(B.real),
            "Im_B": float(B.imag),
            "max_real_eigenvalue": float(max(value.real for value in eigenvalues)),
            "stability": status,
        }
        for j, value in enumerate(eigenvalues, start=1):
            row[f"lambda_{j}_real"] = float(value.real)
            row[f"lambda_{j}_imag"] = float(value.imag)
        rows.append(row)
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"No rows to write to {path}")
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def write_json(path: Path, params: Parameters, folds: dict,
               delta_eff: float, gamma_eff: float,
               selected_drive: float) -> None:
    payload = {
        "model": "two_mode_mean_field_cavity_magnon_kerr",
        "parameter_type": "dimensionless demonstration parameters; not experimental YIG data",
        "units": "normalized dimensionless units",
        "input_parameters": asdict(params),
        "derived_parameters": {
            "Delta_eff": delta_eff,
            "Gamma_eff": gamma_eff,
        },
        "fold_points": {
            "Fold_1_local_maximum": {
                "magnon_occupation": folds["x_fold_1"],
                "drive_power": folds["power_fold_1"],
            },
            "Fold_2_local_minimum": {
                "magnon_occupation": folds["x_fold_2"],
                "drive_power": folds["power_fold_2"],
            },
        },
        "bistable_drive_power_interval": {
            "lower_exclusive": folds["power_min"],
            "upper_exclusive": folds["power_max"],
        },
        "selected_drive_power_for_stability_table": selected_drive,
    }
    with path.open("w", encoding="utf-8") as file:
        json.dump(payload, file, indent=2, ensure_ascii=False)


def write_report(path: Path, params: Parameters, folds: dict,
                 delta_eff: float, gamma_eff: float,
                 selected_drive: float, selected_rows: list[dict],
                 branch_rows: list[dict]) -> None:
    """生成中文版稳态数值计算报告。"""

    # 从完整扫描数据中统计驱动点数量、解的数量和分支记录数。
    solutions_per_drive: dict[float, int] = {}
    branch_counts = {"low": 0, "middle": 0, "high": 0}
    for row in branch_rows:
        power = float(row["drive_power"])
        solutions_per_drive[power] = solutions_per_drive.get(power, 0) + 1
        if row["branch"] in branch_counts:
            branch_counts[row["branch"]] += 1

    solution_distribution: dict[int, int] = {}
    for count in solutions_per_drive.values():
        solution_distribution[count] = solution_distribution.get(count, 0) + 1

    descriptions = {
        "delta_c": (r"$\delta_c$", "腔光子失谐"),
        "delta_m": (r"$\delta_m$", "磁子失谐"),
        "g_m": (r"$g_m$", "腔光子与磁子的相干耦合强度"),
        "kappa": (r"$\kappa$", r"腔光子能量衰减率（振幅方程中为 $\kappa/2$）"),
        "gamma_m": (r"$\gamma_m$", r"磁子能量衰减率（振幅方程中为 $\gamma_m/2$）"),
        "K": (r"$K$", "磁子 Kerr 非线性系数，非线性频移项为 $2K|B|^2$"),
    }
    branch_zh = {"low": "低占据数分支", "middle": "中间分支", "high": "高占据数分支"}
    stability_zh = {"stable": "稳定", "unstable": "不稳定", "marginal": "临界/边缘稳定"}

    lines = [
        "# 腔磁振子 Kerr 双稳态：稳态数值计算报告",
        "",
        "> **参数说明：** 本报告采用无量纲示例参数，用于验证腔磁振子 Kerr 双稳态模型的稳态结构与局部线性稳定性。这些数值不是 YIG 样品的实验测量参数，也不是对某一具体实验系统的拟合结果。",
        "",
        "## 摘要",
        "",
        "本次计算研究具有 Kerr 非线性的腔光子–磁子耦合系统。程序求解稳态响应方程，扫描外部驱动强度并寻找不同的正实稳态解；随后重建腔光子与磁子的复振幅，并通过完整两模模型对应的 $4\\times4$ 实雅可比矩阵（Jacobian）的本征值判断各稳态的局部线性稳定性。",
        "",
        f"当前参数下得到两个折叠点，双稳态驱动区间为",
        "",
        f"$$ {folds['power_min']:.8f} < |\\Omega_d|^2 < {folds['power_max']:.8f}. $$",
        "",
        f"在区间内部选取 $|\\Omega_d|^2={selected_drive:.8f}$ 进行稳定性检验，得到三个稳态：低占据数分支稳定、中间分支不稳定、高占据数分支稳定。",
        "",
        "## 1. 计算目标与物理模型",
        "",
        "本阶段旨在验证 Kerr 非线性导致的稳态多值响应：在一定驱动强度范围内，同一驱动参数可以对应多个稳态解，并通过线性化动力学判断这些解的局部稳定性。",
        "",
        "采用腔光子振幅 $A$ 与磁子振幅 $B$ 描述系统的平均场动力学，运动方程为",
        "",
        "$$",
        r"\frac{dA}{dt}=-\left(\frac{\kappa}{2}+i\delta_c\right)A-ig_mB,",
        r"\qquad",
        r"\frac{dB}{dt}=-\left[\frac{\gamma_m}{2}+i\left(\delta_m+2K|B|^2\right)\right]B-ig_mA-i\Omega_d.",
        "$$",
        "",
        "其中，$A$ 和 $B$ 分别为腔光子与磁子的复振幅，$|B|^2$ 为磁子占据数，$\\Omega_d$ 为外部驱动振幅。方程中的失谐、驱动项和 Kerr 项符号约定与本项目数值程序一致。",
        "",
        "## 2. 模型输入参数",
        "",
        "| 符号 | 程序变量 | 数值 | 物理意义 |",
        "|---|---|---:|---|",
    ]
    for name, value in asdict(params).items():
        symbol, meaning = descriptions[name]
        lines.append(f"| {symbol} | `{name}` | {value:.8g} | {meaning} |")

    lines += [
        "",
        "所有频率、耦合强度和衰减率均采用同一套归一化单位。当前参数用于无量纲数值示例，不应直接解释为某个实验样品的 GHz、MHz 或实际衰减率。",
        "",
        "## 3. 有效参数与稳态响应方程",
        "",
        "消去稳态腔光子自由度后，定义",
        "",
        r"$$D_c=\delta_c^2+\left(\frac{\kappa}{2}\right)^2,$$",
        "",
        r"$$\Delta_{\mathrm{eff}}=\delta_m-\frac{g_m^2\delta_c}{D_c},\qquad"
        r"\Gamma_{\mathrm{eff}}=\gamma_m+\frac{g_m^2\kappa}{D_c}.$$",
        "",
        f"本次计算得到有效失谐 $\\Delta_{{\\mathrm{{eff}}}}={delta_eff:.12f}$，有效线宽 $\\Gamma_{{\\mathrm{{eff}}}}={gamma_eff:.12f}$。",
        "",
        "令磁子占据数 $x=|B|^2$，稳态响应关系为",
        "",
        r"$$|\Omega_d|^2=x\left[\left(\Delta_{\mathrm{eff}}+2Kx\right)^2"
        r"+\left(\frac{\Gamma_{\mathrm{eff}}}{2}\right)^2\right].$$",
        "",
        "因此，给定驱动强度平方 $|\\Omega_d|^2$ 后，求解该方程即可得到候选稳态磁子占据数。程序保留不同的正实根，并进一步重建对应的复振幅 $A$ 与 $B$。",
        "",
        "## 4. 折叠点与双稳态区间",
        "",
        "折叠点满足稳态响应函数对占据数的导数为零：",
        "",
        r"$$\frac{d|\Omega_d|^2}{dx}=12K^2x^2+8K\Delta_{\mathrm{eff}}x"
        r"+\Delta_{\mathrm{eff}}^2+\frac{\Gamma_{\mathrm{eff}}^2}{4}=0.$$",
        "",
        "| 折叠点 | 响应曲线类型 | 磁子占据数 $x$ | 驱动强度平方 $\\lvert\\Omega_d\\rvert^2$ |",
        "|---|---|---:|---:|",
        f"| Fold 1 | 局部极大值 | {folds['x_fold_1']:.8f} | {folds['power_fold_1']:.8f} |",
        f"| Fold 2 | 局部极小值 | {folds['x_fold_2']:.8f} | {folds['power_fold_2']:.8f} |",
        "",
        "由两个折叠点确定的三解区间为",
        "",
        f"$$ {folds['power_min']:.12f} < |\\Omega_d|^2 < {folds['power_max']:.12f}. $$",
        "",
        "在该区间内，稳态响应方程具有三个不同的正实解；在区间外，本次参数扫描中仅得到一个正实稳态解。折叠点处相邻稳态分支发生并合。",
        "",
        "## 5. 稳态分支数值结果",
        "",
        "下图展示驱动强度平方与磁子占据数之间的稳态关系。图中标出了两个折叠点；分支的线型和颜色用于区分程序判定的稳定性与分支类型。",
        "",
        "![腔磁振子 Kerr 双稳态稳态分支图](../figures/steady_state/steady_state_bistability.png)",
        "",
        "### 5.1 驱动扫描数据概况",
        "",
        f"- 驱动扫描点数：**{len(solutions_per_drive)}**；",
        f"- 保存的稳态解总数：**{len(branch_rows)}**；",
        f"- 低占据数分支记录数：**{branch_counts['low']}**；",
        f"- 中间分支记录数：**{branch_counts['middle']}**；",
        f"- 高占据数分支记录数：**{branch_counts['high']}**。",
        "",
        "| 每个驱动点对应的不同稳态解数 | 驱动点数量 |",
        "|---:|---:|",
    ]
    for number_of_solutions in sorted(solution_distribution):
        lines.append(f"| {number_of_solutions} | {solution_distribution[number_of_solutions]} |")

    lines += [
        "",
        "注意：CSV 中每一行代表一个稳态解，而不是一个驱动扫描点。因此，一个驱动点若对应三个不同稳态解，就会在 `steady_state_branches.csv` 中占据三行记录。",
        "",
        "## 6. 指定驱动强度下的稳定性分析",
        "",
        f"选取双稳态区间内部的驱动强度平方 $|\\Omega_d|^2={selected_drive:.12f}$ 进行稳定性检验。",
        "",
        r"将复振幅写成四个实变量 $\mathbf{u}=(\mathrm{Re}A,\mathrm{Im}A,\mathrm{Re}B,\mathrm{Im}B)$，在稳态附近线性化动力学方程，得到",
        "",
        r"$$\frac{d\,\delta\mathbf{u}}{dt}=J\,\delta\mathbf{u},$$",
        "",
        "其中 $J$ 为完整两模模型对应的 $4\\times4$ 实雅可比矩阵（Jacobian）。若所有本征值均满足 $\\mathrm{Re}(\\lambda_j)<0$，则该稳态在线性近似下局部渐近稳定；若至少一个本征值实部为正，则该稳态线性不稳定。",
        "",
        "| 分支 | 磁子占据数 $\\lvert B\\rvert^2$ | 最大本征值实部 $\\max_j\\operatorname{Re}(\\lambda_j)$ | 稳定性 |",
        "|---|---:|---:|---|",
    ]
    for row in selected_rows:
        branch = branch_zh.get(row["branch"], str(row["branch"]))
        stability = stability_zh.get(row["stability"], str(row["stability"]))
        lines.append(
            f"| {branch} | {row['magnon_occupation']:.12f} | "
            f"{row['max_real_eigenvalue']:.12f} | {stability} |"
        )

    lines += [
        "",
        "本次选定驱动强度下，低占据数分支和高占据数分支的最大本征值实部为负，因此二者局部线性稳定；中间分支的最大本征值实部为正，因此中间分支局部线性不稳定。四个雅可比矩阵本征值的实部和虚部均保存在 `selected_drive_stability.csv` 中。",
        "",
        "这里判断的是稳态附近的小扰动线性稳定性，不等价于对任意幅度扰动的全局稳定性。",
        "",
        "## 7. 数值数据与文件说明",
        "",
        "| 文件 | 内容 |",
        "|---|---|",
        "| [模型参数 `model_parameters.json`](../data/processed/steady_state/model_parameters.json) | 输入参数、有效参数、折叠点和双稳态区间 |",
        "| [折叠点 `fold_points.csv`](../data/processed/steady_state/fold_points.csv) | 两个折叠点的占据数与驱动强度平方 |",
        "| [完整稳态分支 `steady_state_branches.csv`](../data/processed/steady_state/steady_state_branches.csv) | 驱动扫描中的全部稳态解、复振幅和稳定性信息 |",
        "| [指定驱动稳定性 `selected_drive_stability.csv`](../data/processed/steady_state/selected_drive_stability.csv) | 指定驱动强度下三个稳态的雅可比矩阵本征值 |",
        "| [稳态分支图 `steady_state_bistability.png`](../figures/steady_state/steady_state_bistability.png) | 稳态双稳态曲线 |",
        "| [数值计算程序 `bistability_steady_state.py`](../scripts/bistability_steady_state.py) | 稳态求解、稳定性分析、数据导出和绘图代码 |",
        "",
        "## 8. 复现方法",
        "",
        "在项目根目录打开终端，激活项目环境并运行：",
        "",
        "```powershell",
        "conda activate cavity-magnon",
        "python scripts/bistability_steady_state.py",
        "```",
        "",
        "程序会根据脚本中定义的参数重新计算稳态分支、折叠点和稳定性，并更新 CSV、JSON、PNG 与本报告。首次配置环境时，可先执行 `conda env create -f environment.yml`。",
        "",
        "## 9. 本阶段结论与工作范围",
        "",
        "在当前无量纲示例参数下，数值计算得到两个折叠点，并在两者对应的驱动强度平方之间发现三个候选稳态解。对双稳态区间内部选定驱动强度进行完整两模雅可比矩阵分析后，得到两个局部线性稳定的外侧分支，以及一个局部线性不稳定的中间分支。",
        "",
        "本报告覆盖确定性平均场模型的稳态求解与局部线性稳定性分析。当前阶段尚未计算时域驱动扫描、滞回回线、噪声或热涨落效应，也尚未将参数拟合到具体 YIG 实验数据。这些内容可作为后续动力学模拟和模型扩展的工作方向。",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")

def plot_bistability(params: Parameters, folds: dict, scan: dict,
                     output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(10, 7))
    colors = {"low": "tab:blue", "middle": "tab:orange", "high": "tab:green"}
    labels = {
        ("low", "stable"): "Low branch (stable)",
        ("middle", "unstable"): "Middle branch (unstable)",
        ("high", "stable"): "High branch (stable)",
    }

    for branch in ("low", "middle", "high"):
        for status in ("stable", "unstable", "marginal"):
            values = scan["branches"][branch][status]
            if np.any(np.isfinite(values)):
                ax.plot(
                    scan["drive_powers"], values,
                    color=colors[branch],
                    linestyle="--" if status == "unstable" else "-",
                    linewidth=2.3,
                    label=labels.get((branch, status), f"{branch} ({status})"),
                )

    ax.axvspan(folds["power_min"], folds["power_max"],
               color="grey", alpha=0.12, label="Three-solution interval")

    fold_points = [
        (folds["power_fold_1"], folds["x_fold_1"], "Fold 1: local maximum"),
        (folds["power_fold_2"], folds["x_fold_2"], "Fold 2: local minimum"),
    ]
    for px, x, label in fold_points:
        ax.scatter(px, x, s=75, zorder=5, color="black")
        ax.annotate(
            f"{label}\n({px:.4f}, {x:.4f})",
            (px, x), xytext=(9, 12), textcoords="offset points", fontsize=9,
        )

    parameter_text = (
        f"$\\delta_c={params.delta_c:g},\\;\\delta_m={params.delta_m:g}$\n"
        f"$g_m={params.g_m:g},\\;\\kappa={params.kappa:g}$\n"
        f"$\\gamma_m={params.gamma_m:g},\\;K={params.K:g}$\n"
        f"$\\Delta_{{eff}}={effective_parameters(params)[0]:.4f}$\n"
        f"$\\Gamma_{{eff}}={effective_parameters(params)[1]:.4f}$"
    )
    ax.text(
        0.025, 0.975, parameter_text,
        transform=ax.transAxes, va="top", ha="left", fontsize=10,
        bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.85},
    )

    ax.set_xlabel(r"Drive power $|\Omega_d|^2$ (normalized units)")
    ax.set_ylabel(r"Magnon occupation $|B|^2$ (normalized units)")
    ax.set_title("Cavity-Magnon Kerr Bistability: Steady-State Branches")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=9)
    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    params = Parameters()
    project_root = Path(__file__).resolve().parents[1]
    data_dir = project_root / "data" / "processed" / "steady_state"
    figures_dir = project_root / "figures" / "steady_state"
    reports_dir = project_root / "reports"
    data_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    delta_eff, gamma_eff = effective_parameters(params)
    folds = fold_points(params)
    selected_drive = 0.5 * (folds["power_min"] + folds["power_max"])

    branch_rows, scan = scan_steady_states(params, folds, number_of_points=1000)
    selected_rows = selected_drive_rows(params, selected_drive)

    fold_rows = [
        {"fold": "Fold 1", "type": "local_maximum",
         "magnon_occupation": folds["x_fold_1"], "drive_power": folds["power_fold_1"]},
        {"fold": "Fold 2", "type": "local_minimum",
         "magnon_occupation": folds["x_fold_2"], "drive_power": folds["power_fold_2"]},
    ]

    write_json(data_dir / "model_parameters.json", params, folds,
               delta_eff, gamma_eff, selected_drive)
    write_csv(data_dir / "fold_points.csv", fold_rows)
    write_csv(data_dir / "steady_state_branches.csv", branch_rows)
    write_csv(data_dir / "selected_drive_stability.csv", selected_rows)
    # Preserve the manually expanded steady_state_report.md when rerunning.
    generated_report = reports_dir / "steady_state_generated_report.md"
    write_report(generated_report, params, folds,
                 delta_eff, gamma_eff, selected_drive, selected_rows, branch_rows)
    plot_bistability(params, folds, scan, figures_dir / "steady_state_bistability.png")

    print("=" * 66)
    print("Cavity-Magnon Kerr bistability: steady-state calculation")
    print("=" * 66)
    print("Parameter type: dimensionless demonstration values (not experimental data)")
    print(f"Parameters: {asdict(params)}")
    print(f"Delta_eff = {delta_eff:.8f}")
    print(f"Gamma_eff = {gamma_eff:.8f}")
    print("\nFold points:")
    for row in fold_rows:
        print(f"{row['fold']}: x={row['magnon_occupation']:.8f}, "
              f"drive_power={row['drive_power']:.8f} ({row['type']})")
    print(f"\nSelected drive power = {selected_drive:.8f}")
    for row in selected_rows:
        print(f"{row['branch']:>6}: x={row['magnon_occupation']:.8f}, "
              f"max Re(lambda)={row['max_real_eigenvalue']:.8f}, {row['stability']}")
    print("\nGenerated outputs:")
    for path in [
        data_dir / "model_parameters.json",
        data_dir / "fold_points.csv",
        data_dir / "steady_state_branches.csv",
        data_dir / "selected_drive_stability.csv",
        figures_dir / "steady_state_bistability.png",
        generated_report,
    ]:
        print(f"- {path.relative_to(project_root)}")
    print("\nCalculation completed successfully.")


if __name__ == "__main__":
    main()
