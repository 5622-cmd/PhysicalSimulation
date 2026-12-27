# 腔磁子系统 Hamiltonian 的建立与推导

## 1. 模型概述

本项目研究由微波腔与 YIG 球中的 Kittel 磁子模式构成的耦合系统。

系统主要包含两个玻色自由度：

- 腔光子（Cavity Photon），湮灭算符为 $a$；
- Kittel 磁子（Kittel Magnon），湮灭算符为 $b$。

两种模式通过磁偶极相互作用发生耦合。同时，YIG 材料的磁晶各向异性会引入磁子 Kerr 非线性，外部微波场则直接驱动磁子模式。

取 $\hbar=1$，总 Hamiltonian 写为

$$
H=H_c+H_m+H_I+H_d.
$$

其中 $H_c$、$H_m$、$H_I$ 和 $H_d$ 分别表示腔光子自由 Hamiltonian、磁子 Hamiltonian、光子–磁子相互作用 Hamiltonian 和外部驱动 Hamiltonian。

## 2. 腔光子的自由 Hamiltonian

对于频率为 $\omega_c$ 的单个微波腔模式，其量子化 Hamiltonian 为

$$
H_c=\omega_c\left(a^\dagger a+\frac12\right).
$$

其中 $a^\dagger$ 和 $a$ 分别为腔光子的产生算符和湮灭算符，满足

$$
[a,a^\dagger]=1.
$$

去掉不影响动力学的零点能，得到

$$
\boxed{H_c=\omega_c a^\dagger a.}
$$

## 3. 光子–磁子相互作用 Hamiltonian

### 3.1 磁偶极相互作用

腔内的微波磁场与 YIG 球的磁化强度发生磁偶极相互作用，其基本能量形式为

$$
H_I=-\mu_0\int_{V_m}
\mathbf M\cdot\mathbf H_c\,dV.
$$

其中 $\mathbf H_c$ 为腔模式产生的量子化磁场。

在单模近似下，可以将腔磁场写为

$$
\mathbf H_c(\mathbf r)
=
\mathbf h_c(\mathbf r)a+
\mathbf h_c^*(\mathbf r)a^\dagger,
$$

其中 $\mathbf h_c(\mathbf r)$ 描述腔模式的空间分布和磁场振幅。

为了理解耦合项的来源，可以先考虑腔磁场在 YIG 球附近近似均匀，且主要沿 $x$ 方向的简化情况：

$$
\mathbf H_c(\mathbf r)
\approx H_{\mathrm{zpf}}(a+a^\dagger)\mathbf e_x.
$$

这里 $H_{\mathrm{zpf}}$ 表示腔磁场的零点涨落振幅。

对于均匀磁化的 YIG 球，利用宏观自旋与磁化强度之间的关系

$$
S_x=\frac{M_xV_m}{\gamma},
$$

可将相互作用能写为

$$
H_I\approx-\mu_0\gamma
H_{\mathrm{zpf}}(a+a^\dagger)S_x.
$$

### 3.2 将横向自旋算符转化为玻色算符

利用

$$
S_x=\frac{S_++S_-}{2},
$$

以及 Holstein–Primakoff 变换

$$
S_+=\sqrt{2S-b^\dagger b}\,b,
$$

$$
S_-=b^\dagger\sqrt{2S-b^\dagger b}.
$$

在低磁子密度条件下

$$
\langle b^\dagger b\rangle\ll 2S,
$$

可以近似得到

$$
S_+\approx\sqrt{2S}\,b,
$$

$$
S_-\approx\sqrt{2S}\,b^\dagger.
$$

因此

$$
\begin{aligned}
S_x
&=\frac{S_++S_-}{2}\\
&\approx\frac{\sqrt{2S}}{2}(b+b^\dagger).
\end{aligned}
$$

即

$$
\boxed{
S_x\approx\sqrt{\frac S2}(b+b^\dagger).
}
$$

代入相互作用 Hamiltonian：

$$
H_I\approx
-\mu_0\gamma H_{\mathrm{zpf}}
\sqrt{\frac S2}
(a+a^\dagger)(b+b^\dagger).
$$

定义有效耦合强度

$$
g_0=\mu_0\gamma H_{\mathrm{zpf}}
\sqrt{\frac S2},
$$

则在这一简化的空间均匀场模型下

$$
H_I\approx-g_0(a+a^\dagger)(b+b^\dagger).
$$

实际系统中的耦合强度还包含腔磁场空间分布、YIG 球的位置及模式重叠等因素，统一吸收到有效参数 $g_m$ 中。

### 3.3 展开相互作用项

将两个括号展开：

$$
\begin{aligned}
H_I\propto{}&
ab+ab^\dagger\\
&+a^\dagger b+a^\dagger b^\dagger.
\end{aligned}
$$

这四项具有不同的物理意义：

- $ab$：同时湮灭一个光子和一个磁子；
- $a^\dagger b^\dagger$：同时产生一个光子和一个磁子；
- $a^\dagger b$：湮灭一个磁子，同时产生一个光子；
- $ab^\dagger$：湮灭一个光子，同时产生一个磁子。

其中后两项描述光子与磁子之间的能量交换。

### 3.4 旋转波近似（RWA）

考虑自由 Hamiltonian

$$
H_0=\omega_c a^\dagger a+
\omega_m b^\dagger b.
$$

在相互作用绘景中，算符的时间演化为

$$
a(t)=ae^{-i\omega_ct},
$$

$$
b(t)=be^{-i\omega_mt}.
$$

因此四个相互作用项分别具有如下时间因子：

$$
ab\sim e^{-i(\omega_c+\omega_m)t},
$$

$$
a^\dagger b^\dagger
\sim e^{i(\omega_c+\omega_m)t},
$$

$$
a^\dagger b
\sim e^{i(\omega_c-\omega_m)t},
$$

$$
ab^\dagger
\sim e^{-i(\omega_c-\omega_m)t}.
$$

在近共振条件下

$$
\omega_c\approx\omega_m,
$$

并且满足

$$
g_m\ll\omega_c+\omega_m,
$$

前两项以接近 $\omega_c+\omega_m$ 的频率快速振荡，而后两项变化相对缓慢。

因此可以忽略前两项，即反旋转项（Counter-rotating Terms）。

最终得到

$$
\boxed{
H_I=g_m(a^\dagger b+ab^\dagger).
}
$$

其中 $g_m$ 为有效光子–磁子耦合强度。

## 4. 磁子 Kerr 非线性的详细推导

### 4.1 从磁晶各向异性能出发

考虑外部静磁场沿 $z$ 方向：

$$
\mathbf B_0=B_0\mathbf e_z.
$$

对于 [100] 晶轴沿外部磁场方向的均匀磁化 YIG 球，磁能主要包含塞曼能和磁晶各向异性能。

球形 YIG 的退磁能在均匀磁化近似下为常数，可以省略。

总磁能写为

$$
H_m=
-\int_{V_m}\mathbf M\cdot\mathbf B_0\,dV
-\frac{\mu_0}{2}
\int_{V_m}\mathbf M\cdot\mathbf H_{\mathrm{an}}\,dV.
$$

其中磁晶各向异性场为

$$
\mathbf H_{\mathrm{an}}
=
-\frac{2K_{\mathrm{an}}M_z}{M^2}
\mathbf e_z.
$$

### 4.2 计算磁能

首先，塞曼能为

$$
\begin{aligned}
H_Z
&=-\int_{V_m}\mathbf M\cdot\mathbf B_0\,dV\\
&=-B_0M_zV_m.
\end{aligned}
$$

其次，磁晶各向异性能为

$$
\begin{aligned}
H_{\mathrm{an}}
&=-\frac{\mu_0}{2}
\int_{V_m}\mathbf M\cdot\mathbf H_{\mathrm{an}}\,dV\\
&=-\frac{\mu_0}{2}
\int_{V_m}
\left(-\frac{2K_{\mathrm{an}}M_z^2}{M^2}\right)dV\\
&=\frac{\mu_0K_{\mathrm{an}}M_z^2V_m}{M^2}.
\end{aligned}
$$

因此总磁能为

$$
\boxed{
H_m=-B_0M_zV_m+
\frac{\mu_0K_{\mathrm{an}}M_z^2V_m}{M^2}.
}
$$

### 4.3 转换为宏观自旋 Hamiltonian

定义宏观自旋与磁化强度之间的关系

$$
S_z=\frac{M_zV_m}{\gamma}.
$$

因此

$$
M_z=\frac{\gamma S_z}{V_m}.
$$

将其代入磁能表达式：

$$
\begin{aligned}
H_m={}&-\gamma B_0S_z\\
&+\frac{\mu_0K_{\mathrm{an}}\gamma^2}
{M^2V_m}S_z^2.
\end{aligned}
$$

定义

$$
K=\frac{\mu_0K_{\mathrm{an}}\gamma^2}
{M^2V_m},
$$

得到

$$
\boxed{
H_m=-\gamma B_0S_z+KS_z^2.
}
$$

这里 $K$ 是宏观自旋 Hamiltonian 中二次项的系数，也是后续磁子 Kerr Hamiltonian 中的有效 Kerr 系数。

### 4.4 使用 HP 变换

采用

$$
S_z=S-b^\dagger b.
$$

定义磁子数算符

$$
n=b^\dagger b.
$$

因此

$$
S_z=S-n.
$$

代入宏观自旋 Hamiltonian：

$$
H_m=-\gamma B_0(S-n)+K(S-n)^2.
$$

分别展开：

$$
-\gamma B_0(S-n)
=-\gamma B_0S+\gamma B_0n,
$$

$$
K(S-n)^2
=KS^2-2KSn+Kn^2.
$$

合并得到

$$
\begin{aligned}
H_m={}&-\gamma B_0S+KS^2\\
&+(\gamma B_0-2KS)n\\
&+Kn^2.
\end{aligned}
$$

第一行是常数项，可以省略。

定义有效磁子共振频率

$$
\boxed{
\omega_m=\gamma B_0-2KS.
}
$$

于是

$$
\boxed{
H_m=\omega_m b^\dagger b+
K(b^\dagger b)^2.
}
$$

这就是 2016 PRB 补充材料中的磁子 Hamiltonian。

### 4.5 Kerr 项的算符排序

利用玻色对易关系

$$
[b,b^\dagger]=1,
$$

可得

$$
bb^\dagger=b^\dagger b+1.
$$

因此

$$
\begin{aligned}
(b^\dagger b)^2
&=b^\dagger bb^\dagger b\\
&=b^\dagger(b^\dagger b+1)b\\
&=b^{\dagger 2}b^2+b^\dagger b.
\end{aligned}
$$

所以

$$
\boxed{
(b^\dagger b)^2
=b^{\dagger 2}b^2+b^\dagger b.
}
$$

这意味着

$$
K(b^\dagger b)^2
\neq Kb^{\dagger 2}b^2.
$$

两者相差一个线性频率修正项。

本项目采用 2018 PRL 补充材料中的约定，即保留

$$
H_K=K(b^\dagger b)^2.
$$

### 4.6 Kerr 非线性的物理意义

对于磁子数本征态

$$
b^\dagger b|N\rangle=N|N\rangle,
$$

其能量为

$$
E_N=\omega_mN+KN^2.
$$

相邻能级之间的能量差为

$$
\begin{aligned}
E_{N+1}-E_N
&=\omega_m(N+1)+K(N+1)^2\\
&\quad-\omega_mN-KN^2\\
&=\omega_m+K(2N+1).
\end{aligned}
$$

因此

$$
\boxed{
\omega_{N\rightarrow N+1}
=\omega_m+K(2N+1).
}
$$

与普通谐振子不同，Kerr 振子的能级间距依赖于激发数。

这意味着随着磁子占据数增加，磁子的有效共振频率会发生变化，从而产生非线性响应。

需要注意，上述具体推导对应 [100] 晶轴取向。对于 [110] 取向，磁晶各向异性 Hamiltonian 包含横向自旋分量，需要进一步使用 $S_\pm$ 的 HP 展开和旋转波近似，不能简单地将上述结果中的 $K$ 改变符号。

## 5. 外部微波驱动 Hamiltonian 的详细推导

### 5.1 建立经典驱动磁场

考虑外部微波磁场沿 $x$ 方向振荡：

$$
\boxed{
\mathbf H_d(t)
=H_d^{(0)}
\cos(\omega_dt+\phi)\mathbf e_x.
}
$$

其中：

- $H_d^{(0)}$ 为驱动磁场峰值振幅；
- $\omega_d$ 为驱动角频率；
- $\phi$ 为初始相位。

这里外部驱动场是经典场，不需要进行量子化。

### 5.2 写出磁场与 YIG 球的相互作用能

磁化强度与外部驱动磁场之间的相互作用能为

$$
H_d(t)=
-\mu_0\int_{V_m}
\mathbf M\cdot\mathbf H_d(t)\,dV.
$$

由于驱动场沿 $x$ 方向：

$$
\mathbf M\cdot\mathbf H_d
=M_xH_d^{(0)}
\cos(\omega_dt+\phi).
$$

在均匀磁化近似下：

$$
H_d(t)
=-\mu_0M_xV_mH_d^{(0)}
\cos(\omega_dt+\phi).
$$

利用宏观自旋关系

$$
S_x=\frac{M_xV_m}{\gamma},
$$

得到

$$
\boxed{
H_d(t)=
-\mu_0\gamma H_d^{(0)}
S_x\cos(\omega_dt+\phi).
}
$$

### 5.3 使用 HP 变换

横向自旋算符为

$$
S_x=\frac{S_++S_-}{2}.
$$

HP 变换给出

$$
S_+=\sqrt{2S-b^\dagger b}\,b,
$$

$$
S_-=b^\dagger\sqrt{2S-b^\dagger b}.
$$

在低磁子密度条件下

$$
\langle b^\dagger b\rangle\ll2S,
$$

近似得到

$$
S_+\approx\sqrt{2S}\,b,
$$

$$
S_-\approx\sqrt{2S}\,b^\dagger.
$$

所以

$$
\begin{aligned}
S_x
&\approx\frac{\sqrt{2S}}{2}(b+b^\dagger)\\
&=\sqrt{\frac S2}(b+b^\dagger).
\end{aligned}
$$

代入驱动 Hamiltonian：

$$
H_d(t)=
-\mu_0\gamma H_d^{(0)}
\sqrt{\frac S2}
(b+b^\dagger)\cos(\omega_dt+\phi).
$$

定义

$$
\lambda_d=
\mu_0\gamma H_d^{(0)}
\sqrt{\frac S2},
$$

则

$$
\boxed{
H_d(t)=
-\lambda_d(b+b^\dagger)
\cos(\omega_dt+\phi).
}
$$

### 5.4 展开时间依赖项

利用欧拉公式

$$
\cos(\omega_dt+\phi)
=
\frac12
\left[
e^{i(\omega_dt+\phi)}
+
e^{-i(\omega_dt+\phi)}
\right],
$$

得到

$$
\begin{aligned}
H_d(t)=-\frac{\lambda_d}{2}
\big[&
be^{i(\omega_dt+\phi)}
+be^{-i(\omega_dt+\phi)}\\
&+b^\dagger e^{i(\omega_dt+\phi)}
+b^\dagger e^{-i(\omega_dt+\phi)}
\big].
\end{aligned}
$$

现在出现了四个算符项。

### 5.5 旋转波近似

考虑磁子自由 Hamiltonian

$$
H_{m,0}=\omega_mb^\dagger b.
$$

在相互作用绘景中：

$$
b(t)=be^{-i\omega_mt},
$$

$$
b^\dagger(t)=b^\dagger e^{i\omega_mt}.
$$

因此，四个项分别对应以下振荡频率：

$$
\begin{aligned}
be^{i\omega_dt}
&\longrightarrow e^{i(\omega_d-\omega_m)t},\\
b^\dagger e^{-i\omega_dt}
&\longrightarrow e^{-i(\omega_d-\omega_m)t},\\
be^{-i\omega_dt}
&\longrightarrow e^{-i(\omega_d+\omega_m)t},\\
b^\dagger e^{i\omega_dt}
&\longrightarrow e^{i(\omega_d+\omega_m)t}.
\end{aligned}
$$

由于驱动频率接近磁子共振频率：

$$
\omega_d\approx\omega_m,
$$

前两项变化较慢，后两项则以较高频率快速振荡。

因此可以忽略快速振荡项，保留近共振项：

$$
\begin{aligned}
H_d(t)\approx-\frac{\lambda_d}{2}
\big[
be^{i(\omega_dt+\phi)}
+b^\dagger e^{-i(\omega_dt+\phi)}
\big].
\end{aligned}
$$

### 5.6 定义有效驱动强度

定义

$$
\Omega_d=-\frac{\lambda_d}{2}.
$$

驱动项中的整体负号可以通过选择驱动场相位吸收。

进一步选取相位参考 $\phi=0$，最终得到

$$
\boxed{
H_d(t)=
\Omega_d
\left(
b^\dagger e^{-i\omega_dt}
+be^{i\omega_dt}
\right).
}
$$

其中 $\Omega_d$ 是有效磁子驱动强度，包含了驱动场振幅、YIG 球总自旋以及空间耦合等因素。

这一结果对应 2018 PRL 补充材料中的式（S10）。

## 6. 完整腔磁子 Hamiltonian 的建立

### 6.1 各部分 Hamiltonian

经过前面的推导，我们分别得到：

腔光子自由 Hamiltonian：

$$
H_c=\omega_ca^\dagger a.
$$

磁子自由 Hamiltonian：

$$
H_{m,0}=\omega_mb^\dagger b.
$$

磁子 Kerr 非线性：

$$
H_K=K(b^\dagger b)^2.
$$

光子–磁子相互作用：

$$
H_I=g_m(a^\dagger b+ab^\dagger).
$$

外部微波驱动：

$$
H_d(t)=
\Omega_d
(b^\dagger e^{-i\omega_dt}
+be^{i\omega_dt}).
$$

### 6.2 总 Hamiltonian

根据总能量由自由能与相互作用能组成的原则：

$$
H(t)=H_c+H_{m,0}+H_K+H_I+H_d(t).
$$

将各项逐一代入：

$$
\begin{aligned}
H(t)={}&
\omega_ca^\dagger a\\
&+\omega_mb^\dagger b\\
&+K(b^\dagger b)^2\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d
(b^\dagger e^{-i\omega_dt}
+be^{i\omega_dt}).
\end{aligned}
$$

最终得到

$$
\boxed{
\begin{aligned}
H(t)={}&
\omega_ca^\dagger a
+\omega_mb^\dagger b\\
&+K b^\dagger b b^\dagger b\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d
(b^\dagger e^{-i\omega_dt}
+be^{i\omega_dt}).
\end{aligned}
}
$$

这就是本项目研究的完整腔磁子 Hamiltonian。

### 6.3 Hamiltonian 各项的物理意义

| Hamiltonian 项 | 物理意义 |
|---|---|
| $\omega_ca^\dagger a$ | 腔光子的自由能 |
| $\omega_mb^\dagger b$ | 磁子的线性自由能 |
| $K(b^\dagger b)^2$ | 磁子 Kerr 非线性 |
| $g_m(a^\dagger b+ab^\dagger)$ | 光子与磁子之间的能量交换 |
| $\Omega_d(b^\dagger e^{-i\omega_dt}+be^{i\omega_dt})$ | 外部微波驱动 |

其中：

- $g_m$ 决定光子与磁子的杂化程度；
- $K$ 决定磁子频率随占据数变化的程度；
- $\Omega_d$ 决定外部向磁子模式注入激发的强度。

三者共同决定系统的非线性动力学行为。

### 6.4 Hamiltonian 的厄米性检查

物理 Hamiltonian 必须满足

$$
H^\dagger=H.
$$

对于耦合项：

$$
\begin{aligned}
(a^\dagger b+ab^\dagger)^\dagger
&=b^\dagger a+a^\dagger b\\
&=ab^\dagger+a^\dagger b.
\end{aligned}
$$

这里使用了不同模式算符之间的对易关系：

$$
[a,b]=[a,b^\dagger]=0.
$$

对于驱动项：

$$
(b^\dagger e^{-i\omega_dt})^\dagger
=be^{i\omega_dt}.
$$

因此，当 $g_m$ 和 $\Omega_d$ 取实数时，所有项均满足厄米性要求。

### 6.5 总激发数的守恒性质

定义总激发数算符：

$$
N=a^\dagger a+b^\dagger b.
$$

暂时关闭外部驱动，即令 $\Omega_d=0$。

系统 Hamiltonian 变为

$$
\begin{aligned}
H_0={}&
\omega_ca^\dagger a+
\omega_mb^\dagger b\\
&+K(b^\dagger b)^2\\
&+g_m(a^\dagger b+ab^\dagger).
\end{aligned}
$$

利用

$$
[a^\dagger a,a^\dagger]=a^\dagger,
$$

$$
[a^\dagger a,a]=-a,
$$

以及

$$
[b^\dagger b,b^\dagger]=b^\dagger,
$$

$$
[b^\dagger b,b]=-b,
$$

可以得到

$$
[N,a^\dagger b]=0,
$$

$$
[N,ab^\dagger]=0.
$$

此外，自由能项和 Kerr 项均与 $N$ 对易。

因此

$$
\boxed{[H_0,N]=0.}
$$

这意味着在没有外部驱动和耗散时，RWA 下的光子–磁子耦合只会在两个模式之间转移激发，不改变系统的总激发数。

而引入外部驱动后：

$$
[H_d,N]\neq0.
$$

总激发数不再守恒，因为外部微波场可以向磁子模式注入激发。

### 6.6 为什么 Hamiltonian 中没有耗散项？

上述 Hamiltonian 描述的是系统的能量与相互作用，但真实实验中的系统并不是封闭系统。

主要耗散机制包括：

1. 腔光子通过腔壁及输出端口泄漏；
2. 磁子受到材料内部磁阻尼影响；
3. 系统受到环境热噪声和外部涨落影响。

因此，需要引入：

$$
\kappa=\text{腔光子能量衰减率},
$$

$$
\gamma_m=\text{磁子能量衰减率}.
$$

这些耗散参数不属于上述封闭系统 Hamiltonian 的普通厄米能量项。

下一阶段将通过量子 Langevin 方程引入耗散：

$$
\dot a=i[H,a]-\frac{\kappa}{2}a
+\sqrt{\kappa}\,a_{\mathrm{in}},
$$

$$
\dot b=i[H,b]-\frac{\gamma_m}{2}b
+\sqrt{\gamma_m}\,b_{\mathrm{in}}.
$$

其中 $a_{\mathrm{in}}$ 和 $b_{\mathrm{in}}$ 表示相应的输入噪声算符。这里的衰减项采用 Markov 输入输出理论下的标准形式，具体噪声关联关系将在后续推导。

### 6.7 本项目采用的模型假设

当前模型采用以下近似：

1. YIG 球处于均匀磁化状态，主要考虑 Kittel 模式。
2. 微波腔仅保留一个腔光子模式。
3. 光子–磁子相互作用采用旋转波近似。
4. 磁子 Kerr 非线性采用有效四阶玻色算符描述。
5. 外部微波场直接驱动磁子模式。
6. 暂不考虑额外磁静力模式、量子噪声和更高阶非线性相互作用。

上述模型将作为后续理论分析和数值模拟的基础。

## 7. 参考文献

[1] Y.-P. Wang et al., *Magnon Kerr Effect in a Strongly Coupled Cavity-Magnon System*, Physical Review B **94**, 224410 (2016).

[2] Y.-P. Wang et al., *Bistability of Cavity Magnon Polaritons*, Physical Review Letters **120**, 057202 (2018).

[3] Supplemental Material for *Bistability of Cavity Magnon Polaritons* (2018).