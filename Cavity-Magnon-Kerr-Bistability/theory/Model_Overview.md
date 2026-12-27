# 腔磁子学：理论模型总览
## Cavity Magnonics: Model Overview

## 1. 研究目标

本项目旨在研究腔磁子学系统中的 Kerr 非线性及其双稳态动力学行为。

我们考虑一个微波腔与钇铁石榴石（Yttrium Iron Garnet, YIG）球体中的 Kittel 模式强耦合构成的系统。磁子 Kerr 非线性使系统的有效共振频率依赖于磁子占据数。当这种非线性与光子–磁子杂化效应共同作用时，系统可能出现双稳态（Bistability）和滞回（Hysteresis）现象。

本项目主要研究以下问题：

1. 磁晶各向异性如何产生磁子 Kerr 非线性？
2. 光子–磁子耦合如何改变系统的非线性响应？
3. 系统在什么条件下会出现双稳态？
4. 耦合强度和耗散如何影响双稳态区域？

## 2. 物理系统与基本自由度

本项目研究的物理系统由一个微波腔和一个置于其中的小型 YIG 球体组成。

通过施加外部静磁场，可以激发 YIG 球体中的集体自旋进动。

我们主要考虑两个玻色自由度：

### 2.1 腔光子（Cavity Photon）

- 湮灭算符：$a$
- 产生算符：$a^\dagger$
- 共振频率：$\omega_c$
- 光子数算符：$n_c=a^\dagger a$

腔光子描述微波腔中的电磁场激发。

### 2.2 Kittel 磁子（Kittel Magnon）

- 湮灭算符：$b$
- 产生算符：$b^\dagger$
- 共振频率：$\omega_m$
- 磁子数算符：$n_m=b^\dagger b$

Kittel 模式描述 YIG 球体中近似均匀的集体磁化进动。

它是本项目主要考虑的磁性激发模式。

## 3. 光子–磁子耦合

腔光子与 Kittel 磁子之间通过磁偶极相互作用发生耦合。

在旋转波近似（Rotating-Wave Approximation, RWA）下，相互作用 Hamiltonian 写为

$$
H_{\mathrm{int}}
=
g_m(a^\dagger b+ab^\dagger),
$$

其中 $g_m$ 为光子–磁子耦合强度。

当两种模式发生足够强的耦合时，原本独立的光子模式和磁子模式将发生杂化，形成两个新的本征模式：

- 下分支腔磁子极化激元（Lower-Branch Cavity Magnon Polariton, LP）。
- 上分支腔磁子极化激元（Upper-Branch Cavity Magnon Polariton, UP）。

这两个混合模式是线性光子–磁子耦合系统的本征模式。

## 4. 磁子 Kerr 非线性的物理来源

磁子 Kerr 非线性来源于 YIG 材料内部的磁晶各向异性（Magnetocrystalline Anisotropy）。

系统的磁能主要包括以下三个部分：

1. 塞曼能（Zeeman Energy）。
2. 退磁能（Demagnetizing Energy）。
3. 磁晶各向异性能（Magnetocrystalline Anisotropy Energy）。

将均匀磁化的 YIG 球体描述为一个宏观自旋（Macrospin），并应用 Holstein–Primakoff 变换，可以将磁晶各向异性产生的非线性转化为有效的四磁子相互作用项。

按照本项目采用的 2018 PRL 论文中的符号约定，Kerr Hamiltonian 写为

$$
H_K=K b^\dagger b b^\dagger b
=K n_m^2.
$$

其中，$K$ 为磁子 Kerr 系数。

其正负与 YIG 球体相对于外部静磁场的晶轴取向有关。

在 Wang 等人 2018 年的实验中：

- [100] 晶轴沿静磁场方向时，$K>0$。
- [110] 晶轴沿静磁场方向时，$K<0$。

因此，Kerr 非线性并不是人为添加的唯象修正，而是来源于材料本身的磁性性质。

## 5. 驱动与耗散条件下的腔磁子 Hamiltonian

本项目考虑的完整 Hamiltonian 为

$$
\begin{aligned}
H={}&
\omega_c a^\dagger a
+\omega_m b^\dagger b\\
&+K b^\dagger b b^\dagger b\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d
(b^\dagger e^{-i\omega_d t}
+be^{i\omega_d t}).
\end{aligned}
$$

这里取 $\hbar=1$。

各参数的物理意义如下：

| 符号 | 物理意义 |
|---|---|
| $\omega_c$ | 腔光子共振频率 |
| $\omega_m$ | Kittel 磁子共振频率 |
| $g_m$ | 光子–磁子耦合强度 |
| $K$ | 磁子 Kerr 系数 |
| $\Omega_d$ | 磁子驱动强度 |
| $\omega_d$ | 外部驱动频率 |

本项目考虑通过外部微波场直接驱动磁子模式。

系统的耗散通过腔光子衰减率 $\kappa$ 和磁子阻尼率 $\gamma_m$ 引入。

这个包含驱动和耗散的模型将作为后续动力学数值模拟的出发点。

## 6. 两种互补的理论模型

本项目需要特别区分完整的光子–磁子双模模型与下极化激元有效单模模型。

### 6.1 完整双模模型（Full Two-Mode Model）

完整模型同时保留腔光子和 Kittel 磁子两个自由度。

其动力学变量为

$$
\alpha=\langle a\rangle,
\qquad
\beta=\langle b\rangle.
$$

模型包含以下物理机制：

- 光子–磁子线性耦合；
- 磁子 Kerr 非线性；
- 外部驱动；
- 腔光子与磁子的耗散。

这是本项目后续开展自主数值研究的主要模型。

### 6.2 下极化激元有效模型（Lower-Polariton Effective Model）

通过对线性光子–磁子耦合 Hamiltonian 进行对角化，可以引入下、上极化激元算符 $p$ 和 $q$。

按照论文补充材料中的约定：

$$
p=ub-va,
\qquad
q=vb+ua,
$$

其中 $u$ 和 $v$ 为光子–磁子混合系数，并满足

$$
u^2+v^2=1.
$$

将 Kerr 相互作用投影到极化激元基底后，可以得到有效 Kerr 系数：

$$
K_p=u^4K,
\qquad
K_q=v^4K,
$$

以及

$$
K_{pq}=2u^2v^2K.
$$

其中：

- $K_p$ 描述下分支极化激元的自 Kerr 非线性。
- $K_q$ 描述上分支极化激元的自 Kerr 非线性。
- $K_{pq}$ 描述两个极化激元分支之间的交叉 Kerr 相互作用。

当外部驱动频率接近下极化激元共振频率，且上分支的占据数可以忽略时，系统可以近似为一个下极化激元单模系统。

由此可以得到 Wang 等人 2018 年论文中用于描述双稳态的有效非线性稳态方程。

本项目将首先使用这一简化模型复现论文中的双稳态结果，然后再研究完整双模模型的动力学行为。

## 7. 本项目当前考虑的物理范围

为了保证数值模型具有可计算性和清晰的物理解释，初期仅考虑以下物理机制：

- 一个微波腔模式；
- 一个 Kittel 磁子模式；
- 光子–磁子线性耦合；
- 磁子 Kerr 非线性；
- 直接磁子驱动；
- 线性耗散。

暂时不考虑额外的磁静力模式、量子噪声及更复杂的非线性相互作用。

这些机制可以作为后续研究的拓展方向。

## 8. 项目研究路线

本项目按照以下物理和数学逻辑逐步开展：

$$
\begin{aligned}
&\text{微观磁晶各向异性}\\
&\quad\Downarrow\\
&\text{磁子 Kerr Hamiltonian}\\
&\quad\Downarrow\\
&\text{光子–磁子耦合模型}\\
&\quad\Downarrow\\
&\text{平均场动力学方程}\\
&\quad\Downarrow\\
&\text{非线性稳态求解}\\
&\quad\Downarrow\\
&\text{稳定性分析}\\
&\quad\Downarrow\\
&\text{动力学滞回模拟}\\
&\quad\Downarrow\\
&\text{参数空间研究}.
\end{aligned}
$$

本项目的最终目标是理解光子–磁子耦合与磁子 Kerr 非线性如何共同决定腔磁子系统的双稳态动力学行为。

## 参考文献

[1] Y.-P. Wang et al., *Magnon Kerr Effect in a Strongly Coupled Cavity-Magnon System*, Physical Review B **94**, 224410 (2016).

[2] Y.-P. Wang et al., *Bistability of Cavity Magnon Polaritons*, Physical Review Letters **120**, 057202 (2018).

[3] Supplemental Material for *Bistability of Cavity Magnon Polaritons* (2018).