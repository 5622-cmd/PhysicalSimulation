# Experiment G2：2018 PRL 的 LP Kerr 双稳态理论曲线定量复现

> 复现范围：**原文 Fig. 2(a)、2(b) 采用的拟合单 LP 模式理论曲线**。本实验未导入论文原始实验测量点，也未重新拟合实验参数，更不是全两模非线性透射谱计算。全部数值来自论文明确给出的拟合参数。

## 1. 论文与模型

Wang *et al.*, **Bistability of Cavity Magnon Polaritons**, *Physical Review Letters* **120**, 057202 (2018)，DOI：<https://doi.org/10.1103/PhysRevLett.120.057202>。开放预印本：<https://arxiv.org/abs/1707.06509>。

原文 Eq. (2) 使用频移 $\Delta_{\mathrm{LP}}$ 和驱动失谐 $\delta_{\mathrm{LP}}$。将所有角频率除以 $2\pi$，以 MHz 表示，定义 $x=\Delta_{\mathrm{LP}}/(2\pi)$、$d=\delta_{\mathrm{LP}}/(2\pi)$、$\gamma=\gamma_{\mathrm{LP}}/(2\pi)$、$C=c/(2\pi)^3$，则：

$$
\boxed{x\left[(x+d)^2+\left(\frac{\gamma}{2}\right)^2\right]=CP_d}
$$

其中 $\gamma=10.65\,\mathrm{MHz}$，$P_d$ 以 mW 表示，$C$ 单位为 MHz³/mW。这个单位变换避免将 MHz 与 rad/s 混用。

写成三次方程：

$$
x^3+2dx^2+\left[d^2+\left(\frac{\gamma}{2}\right)^2\right]x-CP_d=0.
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
| 上 | 25 dBm | 316.227766 | 1.85 |
| 中 | 23 dBm | 199.526231 | 2.52 |
| 下 | 21 dBm | 125.892541 | 3.22 |

注意：不同曲线的拟合系数 $C$ 不同；不应在不说明的情况下将它们强制设为单一值。

## 3. Fig. 2(a) 理论曲线复现

![G2 Fig2a 论文参数功率扫描](../figures/literature_reproduction/g2_fig2a_power_sweeps.png)

图中展示模型的全部实根、局部线性稳定性，以及按照相邻稳定解连续性构建的**准静态正反向扫描路径**。这些曲线是模型预测而非实验测量点；无真实扫速或噪声。

当 $d=-14.1\,\mathrm{MHz}$、$C=3.15\,\mathrm{MHz^3/mW}$ 时：

| 折叠点 | LP 频移 $x$ (MHz) | 驱动功率 (mW) |
|---|---:|---:|
| 低频移支终点（局部极大） | 5.844985935 | 179.062317223 |
| 高频移支起点（局部极小） | 12.955014065 | 122.009984364 |

因此，三实根窗口为：

$$
122.009984 < P_d < 179.062317\quad(\mathrm{mW}).
$$

### 150 mW 三根基准检验

在 $P_d=150\,\mathrm{mW}$ 时，三根为：

$$
\boxed{x_1=3.22038248,\quad x_2=9.44454678,\quad x_3=15.53507074\;\mathrm{MHz}.}
$$

其中低根和高根在**单 LP Kerr 模型**中局部线性稳定，中根不稳定。全部方程残差记录于 `g2_150mW_reference.csv`。

## 4. Fig. 2(b) 理论曲线复现

![G2 Fig2b 论文参数失谐扫描](../figures/literature_reproduction/g2_fig2b_detuning_sweeps.png)

图中将 $25,23,21$ dBm 按 $P_d(\mathrm{mW})=10^{P_{dBm}/10}$ 转换，随后对失谐 $d$ 扫描。正反向分支同样基于准静态稳定解跟踪，**不是**数值求解时间依赖的测量过程。

## 5. 局部线性稳定性的适用范围

对驱动 Kerr 单 LP 模型，定义 $F(x)=x[(x+d)^2+(\gamma/2)^2]$。线性化后的判据等价于：

$$
\frac{dF}{dx}=(x+d)(3x+d)+\left(\frac{\gamma}{2}\right)^2.
$$

在通常的单模 Kerr 平均场模型中，该量正时定点局部渐近稳定，负时不稳定，折叠点等于零。**这一判据不能代替前述 A–F4 中完整两模 $4\times4$ Jacobian 的稳定性判定**。

## 6. 复现方法及产物

在项目根目录执行：

```powershell
conda activate cavity-magnon
python -m scripts.reproduction.prl2018_bistability
```

程序生成两张 PNG、六份 CSV 和本报告。所有产物均在独立目录保存，不覆盖已有 A–G1 实验。

## 7. 研究边界与后续工作

本实验是以原文公布的拟合参数**重建原文理论曲线**，不是独立拟合实验数据，也尚未计算非线性两模的探针透射谱 $S_{21}$。要完整复现实验测得的二维透射图，需要端口耦合、驱动效率、探针读出及原始实验数据等信息。
