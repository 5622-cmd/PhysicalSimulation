# 腔磁子系统运动方程的推导

## 1. 推导目标

本节从完整腔磁子 Hamiltonian 出发，推导光子和磁子的 Heisenberg 运动方程，引入耗散，并通过平均场近似建立经典非线性动力学方程。

最终目标是得到可用于 Python 数值模拟的耦合微分方程及其稳态方程。

## 2. 旋转参考系变换

原始 Hamiltonian 为

$$
\begin{aligned}
H(t)={}&
\omega_ca^\dagger a+\omega_mb^\dagger b\\
&+K(b^\dagger b)^2\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d(b^\dagger e^{-i\omega_dt}
+be^{i\omega_dt}).
\end{aligned}
$$

定义总激发数算符

$$
N=a^\dagger a+b^\dagger b.
$$

构造幺正变换

$$
R(t)=e^{-i\omega_dNt}.
$$

旋转参考系中的 Hamiltonian 为

$$
H'=R^\dagger HR-iR^\dagger\frac{\partial R}{\partial t}.
$$

由

$$
\frac{\partial R}{\partial t}
=-i\omega_dNR
$$

得到

$$
H'=R^\dagger HR-\omega_dN.
$$

利用

$$
R^\dagger aR=ae^{-i\omega_dt},
$$

$$
R^\dagger bR=be^{-i\omega_dt},
$$

以及对应的产生算符变换，可以消去驱动项中的显式时间依赖。

定义失谐量

$$
\delta_c=\omega_c-\omega_d,
$$

$$
\delta_m=\omega_m-\omega_d.
$$

最终得到

$$
\boxed{
\begin{aligned}
H'={}&
\delta_ca^\dagger a+
\delta_mb^\dagger b\\
&+K(b^\dagger b)^2\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d(b^\dagger+b).
\end{aligned}
}
$$

## 3. Heisenberg 运动方程

对于不显含时间的算符 $O$，Heisenberg 方程为

$$
\frac{dO}{dt}=i[H',O]=-i[O,H'].
$$

### 3.1 腔光子的运动方程

利用玻色对易关系

$$
[a,a^\dagger]=1,
$$

以及不同模式之间的对易关系

$$
[a,b]=[a,b^\dagger]=0,
$$

逐项计算

$$
[a,H'].
$$

自由项满足

$$
[a,a^\dagger a]=a.
$$

耦合项满足

$$
[a,a^\dagger b]=b,
$$

$$
[a,ab^\dagger]=0.
$$

因此

$$
[a,H']=\delta_ca+g_mb.
$$

代入 Heisenberg 方程：

$$
\boxed{
\dot a=-i\delta_ca-ig_mb.
}
$$

### 3.2 磁子的运动方程

定义磁子数算符

$$
n=b^\dagger b.
$$

由玻色对易关系得到

$$
[b,n]=b.
$$

利用对易子的乘积法则

$$
[A,BC]=[A,B]C+B[A,C],
$$

可得

$$
\begin{aligned}
[b,n^2]
&=[b,n]n+n[b,n]\\
&=bn+nb.
\end{aligned}
$$

又因为

$$
nb=bn-b,
$$

所以

$$
\begin{aligned}
[b,n^2]
&=2bn-b\\
&=(2n+1)b.
\end{aligned}
$$

因此 Kerr 项的对易子为

$$
\boxed{
[b,Kn^2]=K(2n+1)b.
}
$$

其余各项满足

$$
[b,\delta_m n]=\delta_m b,
$$

$$
[b,g_m(a^\dagger b+ab^\dagger)]
=g_ma,
$$

$$
[b,\Omega_d(b^\dagger+b)]
=\Omega_d.
$$

合并：

$$
[b,H']
=
\delta_mb+K(2n+1)b+g_ma+\Omega_d.
$$

代入 Heisenberg 方程：

$$
\boxed{
\begin{aligned}
\dot b={}&
-i\delta_mb-iK(2b^\dagger b+1)b\\
&-ig_ma-i\Omega_d.
\end{aligned}
}
$$

其中 Kerr 项产生的 $+1$ 来自玻色算符的非对易性，不能在算符层面直接忽略。

## 4. 引入耗散

定义腔光子能量衰减率为 $\kappa$，磁子能量衰减率为 $\gamma_m$。

相应的振幅衰减率分别为

$$
\frac{\kappa}{2},
\qquad
\frac{\gamma_m}{2}.
$$

加入耗散后，得到

$$
\boxed{
\begin{aligned}
\dot a={}&
-i\delta_ca-ig_mb-\frac{\kappa}{2}a,\\
\dot b={}&
-i\delta_mb-iK(2b^\dagger b+1)b\\
&-ig_ma-i\Omega_d-\frac{\gamma_m}{2}b.
\end{aligned}
}
$$

如果显式保留环境噪声，完整输入输出形式还需加入输入噪声算符。本项目的确定性稳态分析暂时采用上述形式。

## 5. 平均场近似

定义相干平均振幅

$$
A=\langle a\rangle,
\qquad
B=\langle b\rangle.
$$

将算符分解为

$$
a=A+\delta a,
$$

$$
b=B+\delta b.
$$

在平均场近似下，忽略量子涨落对平均动力学的贡献，并使用因子分解

$$
\langle b^\dagger bb\rangle
\approx |B|^2B.
$$

于是

$$
\left\langle
(2b^\dagger b+1)b
\right\rangle
\approx(2|B|^2+1)B.
$$

得到腔光子的平均场方程

$$
\boxed{
\dot A=
-\left(i\delta_c+\frac{\kappa}{2}\right)A
-ig_mB.
}
$$

磁子的平均场方程为

$$
\boxed{
\begin{aligned}
\dot B={}&
-\left[
i\delta_m+\frac{\gamma_m}{2}
+iK(2|B|^2+1)
\right]B\\
&-ig_mA-i\Omega_d.
\end{aligned}
}
$$

在大磁子占据数条件

$$
|B|^2\gg1
$$

下，可以采用近似

$$
2|B|^2+1\approx2|B|^2.
$$

因此，最终的确定性非线性动力学方程为

$$
\boxed{
\begin{aligned}
\dot A={}&
-\left(i\delta_c+\frac{\kappa}{2}\right)A
-ig_mB,\\
\dot B={}&
-\left(
i\delta_m+\frac{\gamma_m}{2}
+i2K|B|^2
\right)B\\
&-ig_mA-i\Omega_d.
\end{aligned}
}
$$

## 6. 非线性稳态方程

稳态条件为

$$
\dot A=0,\qquad\dot B=0.
$$

由腔光子方程：

$$
\left(\delta_c-i\frac{\kappa}{2}\right)A
+g_mB=0.
$$

所以

$$
\boxed{
A=-\frac{g_mB}{\delta_c-i\kappa/2}.
}
$$

由磁子方程：

$$
\boxed{
\left(
\delta_m+2K|B|^2-i\frac{\gamma_m}{2}
\right)B
+g_mA+\Omega_d=0.
}
$$

将 $A$ 消去：

$$
\boxed{
\left[
\delta_m+2K|B|^2-i\frac{\gamma_m}{2}
-\frac{g_m^2}{\delta_c-i\kappa/2}
\right]B+\Omega_d=0.
}
$$

## 7. 化为关于磁子占据数的三次方程

定义

$$
x=|B|^2,
$$

以及

$$
D=\delta_c^2+\left(\frac{\kappa}{2}\right)^2.
$$

利用

$$
\frac{1}{\delta_c-i\kappa/2}
=
\frac{\delta_c+i\kappa/2}{D},
$$

定义有效失谐

$$
\Delta_{\mathrm{eff}}
=
\delta_m-\frac{g_m^2\delta_c}{D},
$$

以及有效能量衰减率

$$
\Gamma_{\mathrm{eff}}
=
\gamma_m+\frac{g_m^2\kappa}{D}.
$$

稳态方程变为

$$
\left[
\Delta_{\mathrm{eff}}+2Kx
-i\frac{\Gamma_{\mathrm{eff}}}{2}
\right]B=-\Omega_d.
$$

两边取模平方：

$$
|\Omega_d|^2
=
x\left[
(\Delta_{\mathrm{eff}}+2Kx)^2
+\left(\frac{\Gamma_{\mathrm{eff}}}{2}\right)^2
\right].
$$

展开得到

$$
\boxed{
\begin{aligned}
4K^2x^3
&+4K\Delta_{\mathrm{eff}}x^2\\
&+\left(
\Delta_{\mathrm{eff}}^2+
\frac{\Gamma_{\mathrm{eff}}^2}{4}
\right)x\\
&-|\Omega_d|^2=0.
\end{aligned}
}
$$

该三次方程描述磁子稳态占据数与外部驱动强度之间的关系。

在适当的参数条件下，它可能存在三个不同的正实根，对应多个候选稳态。

但要确定哪些解稳定，还需要进一步进行动力学稳定性分析。

## 8. 本节结论

本节完成了从完整 Hamiltonian 到经典非线性动力学方程的推导：

$$
\begin{aligned}
H
&\longrightarrow H'\\
&\longrightarrow \text{Heisenberg 方程}\\
&\longrightarrow \text{量子 Langevin 方程}\\
&\longrightarrow \text{平均场动力学}\\
&\longrightarrow \text{非线性稳态方程}.
\end{aligned}
$$

最终得到的两个耦合微分方程将作为后续 Python 数值模拟的基础。

## 参考文献

[1] Y.-P. Wang et al., *Magnon Kerr Effect in a Strongly Coupled Cavity-Magnon System*, Physical Review B **94**, 224410 (2016).

[2] Y.-P. Wang et al., *Bistability of Cavity Magnon Polaritons*, Physical Review Letters **120**, 057202 (2018).

[3] Supplemental Material for *Bistability of Cavity Magnon Polaritons* (2018), Eqs. (S12)–(S16).