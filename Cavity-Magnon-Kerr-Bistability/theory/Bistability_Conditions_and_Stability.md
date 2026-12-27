# 腔磁子 Kerr 双稳态的数学条件与动力学稳定性

## 1. 稳态响应函数

从完整两模平均场方程出发，在大磁子占据数近似下，稳态方程为

$$
\left(
\delta_c-i\frac{\kappa}{2}
\right)A+g_mB=0,
$$

$$
\left(
\delta_m+2K|B|^2-i\frac{\gamma_m}{2}
\right)B+g_mA+\Omega_d=0.
$$

定义

$$
x=|B|^2,
$$

$$
D=\delta_c^2+\frac{\kappa^2}{4}.
$$

消去腔光子振幅，定义有效失谐

$$
\Delta=
\delta_m-\frac{g_m^2\delta_c}{D},
$$

以及有效能量衰减率

$$
\Gamma=
\gamma_m+\frac{g_m^2\kappa}{D}.
$$

得到

$$
|\Omega_d|^2
=x\left[
(\Delta+2Kx)^2+\frac{\Gamma^2}{4}
\right].
$$

定义响应函数

$$
P(x)=x\left[
(\Delta+2Kx)^2+\frac{\Gamma^2}{4}
\right].
$$

展开：

$$
P(x)=4K^2x^3+4K\Delta x^2+
\left(\Delta^2+\frac{\Gamma^2}{4}\right)x.
$$

## 2. 双稳态出现的数学条件

折叠点满足

$$
\frac{dP}{dx}=0.
$$

求导得到

$$
12K^2x^2+8K\Delta x+
\Delta^2+\frac{\Gamma^2}{4}=0.
$$

判别式为

$$
\mathcal D=4K^2(4\Delta^2-3\Gamma^2).
$$

要求存在两个不同的实折叠点：

$$
|\Delta|>\frac{\sqrt3}{2}\Gamma.
$$

进一步要求两个折叠点均为正数：

$$
K\Delta<0.
$$

因此，双稳态的必要条件为

$$
\boxed{
K\Delta<0,\qquad
|\Delta|>\frac{\sqrt3}{2}\Gamma.
}
$$

这里 $\Delta$ 和 $\Gamma$ 分别是消去腔模后定义的有效失谐和有效能量衰减率。

## 3. 折叠点的位置

解上述二次方程：

$$
\boxed{
x_\pm=
-\frac{\Delta}{3K}
\pm
\frac{\sqrt{4\Delta^2-3\Gamma^2}}{12|K|}.
}
$$

两个折叠点分别满足：

$$
P_{\max}=P(x_-),
$$

$$
P_{\min}=P(x_+).
$$

当驱动满足

$$
P_{\min}<|\Omega_d|^2<P_{\max},
$$

稳态方程具有三个不同的正实根。

这三个根对应三个候选稳态。

## 4. 尖点临界条件

当两个折叠点合并时：

$$
|\Delta|=\frac{\sqrt3}{2}\Gamma.
$$

此时：

$$
x_c=-\frac{\Delta}{3K}.
$$

对应临界驱动强度：

$$
\boxed{
P_c=-\frac{4\Delta^3}{27K}.
}
$$

尖点是双稳态区域消失的临界边界。

## 5. Kerr 系数与失谐符号

有效磁子频率近似为

$$
\omega_m^{\mathrm{eff}}
=\omega_m+2K|B|^2.
$$

因此：

- 正 Kerr 系数使共振频率蓝移；
- 负 Kerr 系数使共振频率红移。

要形成正反馈，必须满足

$$
\boxed{K\Delta<0.}
$$

具体而言：

$$
K>0\Rightarrow\Delta<0,
$$

$$
K<0\Rightarrow\Delta>0.
$$

对于 YIG 球，2018 PRL 研究了 [100] 和 [110] 两种晶轴取向，分别对应正 Kerr 和负 Kerr。

## 6. 完整两模模型的稳定性分析

采用大磁子占据数近似，动力学方程为

$$
\begin{aligned}
\dot A={}&
-\left(i\delta_c+\frac{\kappa}{2}\right)A
-ig_mB,\\
\dot B={}&
-\left(i\delta_m+\frac{\gamma_m}{2}
+i2K|B|^2\right)B\\
&-ig_mA-i\Omega_d.
\end{aligned}
$$

令驱动相位为零，并定义

$$
A=u_1+iu_2,
\qquad
B=u_3+iu_4.
$$

记

$$
r=u_3^2+u_4^2,
$$

$$
\omega_{\mathrm{eff}}=\delta_m+2Kr.
$$

四个实变量满足

$$
\begin{aligned}
\dot u_1&=-\frac{\kappa}{2}u_1+\delta_cu_2+g_mu_4,\\
\dot u_2&=-\frac{\kappa}{2}u_2-\delta_cu_1-g_mu_3,\\
\dot u_3&=-\frac{\gamma_m}{2}u_3+
\omega_{\mathrm{eff}}u_4+g_mu_2,\\
\dot u_4&=-\frac{\gamma_m}{2}u_4-
\omega_{\mathrm{eff}}u_3-g_mu_1-\Omega_d.
\end{aligned}
$$

定义

$$
\mathbf u=(u_1,u_2,u_3,u_4)^T.
$$

在稳态 $\mathbf u_0$ 附近进行线性化：

$$
\dot{\delta\mathbf u}
=J(\mathbf u_0)\delta\mathbf u.
$$

其中 Jacobian 为

$$
J=
\begin{pmatrix}
-\frac\kappa2 & \delta_c & 0 & g_m\\
-\delta_c &-\frac\kappa2&-g_m&0\\
0&g_m&-\frac{\gamma_m}{2}+4Ku_3u_4&
\delta_m+2Ku_3^2+6Ku_4^2\\
-g_m&0&
-\delta_m-6Ku_3^2-2Ku_4^2&
-\frac{\gamma_m}{2}-4Ku_3u_4
\end{pmatrix}.
$$

计算本征值：

$$
J\mathbf v_j=\lambda_j\mathbf v_j.
$$

若所有本征值满足

$$
\operatorname{Re}(\lambda_j)<0,
$$

则稳态线性稳定。

若至少一个本征值满足

$$
\operatorname{Re}(\lambda_j)>0,
$$

则稳态不稳定。

在典型单模 Kerr 双稳态中，两个外侧分支稳定，中间分支不稳定。但完整两模模型需要实际计算全部本征值，不能直接套用这一结论。

## 7. 与 LP 单模模型的联系

LP 单模模型中，Kerr 系数为

$$
K_{\mathrm{LP}}=u^4K.
$$

其稳态方程具有相同的数学结构：

$$
|\Omega_{\mathrm{LP}}|^2
=x_{\mathrm{LP}}
\left[
(\delta_{\mathrm{LP}}+2K_{\mathrm{LP}}x_{\mathrm{LP}})^2+
\frac{\gamma_{\mathrm{LP}}^2}{4}
\right].
$$

因此，其双稳态条件为

$$
K_{\mathrm{LP}}\delta_{\mathrm{LP}}<0,
$$

$$
|\delta_{\mathrm{LP}}|>
\frac{\sqrt3}{2}\gamma_{\mathrm{LP}}.
$$

LP 单模模型用于理解主要双稳态机制，完整两模模型用于研究光子和磁子的独立动力学以及模式间的非线性影响。

## 8. 后续数值计算任务

1. 根据参数求解稳态三次方程，找出所有正实根。
2. 根据每个根恢复复数稳态振幅 $A$ 和 $B$。
3. 构造完整两模 Jacobian。
4. 计算每个稳态的四个本征值。
5. 标记稳定和不稳定分支。
6. 绘制磁子占据数随驱动强度变化的 S 形曲线。
7. 改变 Kerr 系数和失谐，验证双稳态条件。
8. 比较完整两模模型与 LP 单模模型。

## 参考文献

[1] Y.-P. Wang et al., *Bistability of Cavity Magnon Polaritons*, Physical Review Letters **120**, 057202 (2018).

[2] Y.-P. Wang et al., *Magnon Kerr Effect in a Strongly Coupled Cavity-Magnon System*, Physical Review B **94**, 224410 (2016).

[3] Supplemental Material for *Bistability of Cavity Magnon Polaritons* (2018), Eqs. (S12)–(S22).