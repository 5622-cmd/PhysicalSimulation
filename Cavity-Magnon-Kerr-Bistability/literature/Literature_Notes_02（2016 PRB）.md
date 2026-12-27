# 文献补充阅读笔记
## Magnon Kerr Effect in a Strongly Coupled Cavity-Magnon System

**原文：** Y.-P. Wang et al., *Physical Review B* **94**, 224410 (2016).

**笔记性质：** 补充推导（Supplementary Derivations）

**主要目标：** 补全文献中省略的数学推导，解释关键近似的物理含义，并梳理 Kerr 非线性从微观磁性到有效腔磁子模型的完整逻辑。

**涉及内容：** Appendix B–D，公式（2）–（6），有效哈密顿量的推导，以及非线性稳态响应。

---

# 1. 从磁能到宏观自旋哈密顿量

## 1.1 补全磁能表达式的推导

原文直接给出了均匀磁化 YIG 球的磁哈密顿量。这里补充其具体推导过程。

考虑外加静磁场沿 $z$ 方向：

```math
\mathbf B_0=B_0\mathbf e_z.
```

磁能包括三个部分：

1. 塞曼能（Zeeman energy）；
2. 退磁能（Demagnetizing energy）；
3. 磁晶各向异性能（Magnetocrystalline anisotropy energy）。

总磁能写为

```math
H_m=
-\int_{V_m}\mathbf M\cdot\mathbf B_0\,dV
-\frac{\mu_0}{2}\int_{V_m}
\mathbf M\cdot(\mathbf H_{\mathrm{de}}+\mathbf H_{\mathrm{an}})\,dV.
```

这里假设 YIG 球内部磁化均匀，因此磁化强度可以从积分中提出。

首先，塞曼能为

```math
H_Z=-B_0M_zV_m.
```

对于球形磁体，退磁场为

```math
\mathbf H_{\mathrm{de}}=-\frac{\mathbf M}{3}.
```

所以退磁能为

```math
\begin{aligned}
H_{\mathrm{de}}
&=-\frac{\mu_0}{2}
\int_{V_m}\mathbf M\cdot
\left(-\frac{\mathbf M}{3}\right)dV\\
&=\frac{\mu_0M^2V_m}{6}.
\end{aligned}
```

注意，磁化强度的大小 $M$ 固定，因此这一项与磁化方向无关，只贡献一个常数。

接下来考虑磁晶各向异性场：

```math
\mathbf H_{\mathrm{an}}
=-\frac{2K_{\mathrm{an}}}{M^2}M_z\mathbf e_z.
```

其对应的能量为

```math
\begin{aligned}
H_{\mathrm{an}}
&=-\frac{\mu_0}{2}
\int_{V_m}\mathbf M\cdot\mathbf H_{\mathrm{an}}\,dV\\
&=\frac{\mu_0K_{\mathrm{an}}}{M^2}
M_z^2V_m.
\end{aligned}
```

因此，总磁能为

```math
H_m=
-B_0M_zV_m+
\frac{\mu_0M^2V_m}{6}
+
\frac{\mu_0K_{\mathrm{an}}}{M^2}
M_z^2V_m.
```

去掉与动力学无关的常数项：

```math
\boxed{
H_m=
-B_0M_zV_m+
\frac{\mu_0K_{\mathrm{an}}}{M^2}
M_z^2V_m.
}
```

## 1.2 从磁化强度到宏观自旋

对于均匀磁化的 YIG 球，可以将整个磁体描述为一个宏观自旋（Macrospin）。

定义

```math
S_z=\frac{M_zV_m}{\gamma},
```

因此

```math
M_z=\frac{\gamma S_z}{V_m}.
```

代入磁能表达式：

```math
H_m=
-\gamma B_0S_z+
\frac{\mu_0K_{\mathrm{an}}\gamma^2}
{M^2V_m}S_z^2.
```

定义 Kerr 系数

```math
\boxed{
K=\frac{\mu_0K_{\mathrm{an}}\gamma^2}
{M^2V_m}
}
```

得到

```math
\boxed{
H_m=-\gamma B_0S_z+KS_z^2.
}
```

**物理意义：** 磁晶各向异性能使宏观自旋哈密顿量中出现 $S_z^2$ 项。这是后续磁子 Kerr 非线性的根源。

这里值得注意的是，非线性并不是人为添加的唯象修正，而是来自材料本身的磁晶各向异性。

---

# 2. Holstein–Primakoff 变换与 Kerr 项

## 2.1 补全四阶磁子算符的推导

Holstein–Primakoff 变换为

```math
S_z=S-b^\dagger b.
```

定义磁子数算符

```math
n=b^\dagger b.
```

于是

```math
S_z=S-n.
```

将其代入宏观自旋哈密顿量：

```math
H_m=-\gamma B_0(S-n)+K(S-n)^2.
```

展开：

```math
\begin{aligned}
H_m={}&-\gamma B_0S+\gamma B_0n\\
&+KS^2-2KSn+Kn^2.
\end{aligned}
```

将常数项与动力学项分开：

```math
H_m=(\gamma B_0-2KS)n+Kn^2+\mathrm{const}.
```

定义线性磁子频率：

```math
\omega_m=\gamma B_0-2KS.
```

因此：

```math
\boxed{
H_m=\omega_mb^\dagger b+
K(b^\dagger b)^2.
}
```

这就是原文中的磁子 Kerr 哈密顿量。

关键在于：

```math
S_z^2=(S-n)^2=S^2-2Sn+n^2.
```

而 $n=b^\dagger b$ 本身包含两个玻色算符，因此 $n^2$ 是四阶玻色算符。

这解释了为什么宏观自旋哈密顿量中的二次项会转化为磁子哈密顿量中的四阶相互作用项。

## 2.2 一个容易忽略的算符排序问题

原文将 Kerr 项写为

```math
Kb^\dagger bb^\dagger b.
```

它等于

```math
K(b^\dagger b)^2,
```

但并不等于

```math
Kb^{\dagger 2}b^2.
```

利用玻色对易关系

```math
[b,b^\dagger]=1,
```

得到

```math
bb^\dagger=b^\dagger b+1.
```

因此

```math
\begin{aligned}
b^\dagger bb^\dagger b
&=b^\dagger(bb^\dagger)b\\
&=b^\dagger(b^\dagger b+1)b\\
&=b^{\dagger 2}b^2+b^\dagger b.
\end{aligned}
```

所以：

```math
\boxed{
(b^\dagger b)^2=b^{\dagger 2}b^2+b^\dagger b.
}
```

这意味着不同文献采用的 Kerr 哈密顿量写法可能存在系数和线性频率项上的区别。

例如：

```math
H_K=K(b^\dagger b)^2
```

与

```math
H_K=\frac{\chi}{2}b^{\dagger 2}b^2
```

不能直接通过比较 $K$ 和 $\chi$ 得到相同的 Kerr 系数，必须先统一算符排序和频率定义。

## 2.3 Kerr 非线性的能级解释

考虑含有 $N$ 个磁子的 Fock 态：

```math
n|N\rangle=N|N\rangle.
```

其能量为

```math
E_N=\omega_mN+KN^2.
```

相邻能级之间的能量差为

```math
\begin{aligned}
E_{N+1}-E_N
&=\omega_m(N+1)+K(N+1)^2\\
&\quad-\omega_mN-KN^2\\
&=\omega_m+K(2N+1).
\end{aligned}
```

因此：

```math
\boxed{
\omega_{N\rightarrow N+1}
=\omega_m+K(2N+1).
}
```

对于普通谐振子，能级间距恒定。

对于 Kerr 振子，能级间距依赖于激发数。

这就是 Kerr 非线性的量子力学解释。

**注意：** 这里是孤立 Kerr 振子的精确 Fock 态跃迁频率。后面原文采用的平均场频移 $\Delta_m\approx K|B|^2$，则是经过有效哈密顿量变换和驱动频率选择之后得到的结果。两者不能直接混为一谈。

---

# 3. 后续推导需要的玻色算符对易关系

原文在推导有效哈密顿量和 Langevin 方程时，使用了若干算符对易关系，但没有逐一展开。

下面统一推导。

定义

```math
n=b^\dagger b.
```

由

```math
[b,b^\dagger]=1
```

得到

```math
[n,b]=-b,
```

```math
[n,b^\dagger]=b^\dagger.
```

等价地，

```math
[b,n]=b,
```

```math
[b^\dagger,n]=-b^\dagger.
```

利用恒等式

```math
[A,BC]=[A,B]C+B[A,C],
```

计算

```math
[b,n^2]=[b,n]n+n[b,n].
```

因此

```math
[b,n^2]=bn+nb.
```

又因为

```math
nb=bn-b,
```

所以

```math
\boxed{
[b,n^2]=(2n+1)b.
}
```

同理：

```math
[b^\dagger,n^2]
=[b^\dagger,n]n+n[b^\dagger,n].
```

于是

```math
[b^\dagger,n^2]
=-b^\dagger n-nb^\dagger.
```

利用

```math
nb^\dagger=b^\dagger(n+1),
```

最终得到

```math
\boxed{
[b^\dagger,n^2]=-b^\dagger(2n+1).
}
```

这两个结果非常重要，特别是：

```math
\boxed{
[b,(b^\dagger b)^2]=(2b^\dagger b+1)b.
}
```

后面推导磁子运动方程时，Kerr 项正是通过这个对易关系产生非线性频率修正的。

---

# 4. 旋转参考系变换的完整推导

原文的驱动哈密顿量包含显含时间的项：

```math
\begin{aligned}
H={}&\omega_ca^\dagger a+
\omega_mb^\dagger b+
K(b^\dagger b)^2\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d(b^\dagger e^{-i\omega_dt}
+be^{i\omega_dt}).
\end{aligned}
```

为了消除驱动项中的时间依赖，需要进行旋转参考系变换（Rotating-frame transformation）。

## 4.1 构造幺正变换

选取

```math
R_1(t)=
\exp[-i\omega_dt(a^\dagger a+b^\dagger b)].
```

变换后的哈密顿量为

```math
H'=R_1HR_1^\dagger
-iR_1\frac{\partial R_1^\dagger}{\partial t}.
```

利用玻色算符的对易关系：

```math
R_1aR_1^\dagger=ae^{i\omega_dt},
```

```math
R_1bR_1^\dagger=be^{i\omega_dt}.
```

因此，驱动项变成

```math
\Omega_d(b^\dagger+b).
```

同时，光子—磁子耦合项保持不变：

```math
a^\dagger b\rightarrow a^\dagger b.
```

因为 Kerr 项只依赖磁子数算符，所以也保持不变。

变换产生的附加项为

```math
-\omega_d(a^\dagger a+b^\dagger b).
```

于是得到

```math
\boxed{
\begin{aligned}
H'={}&\delta_ca^\dagger a+
\delta_mb^\dagger b\\
&+K(b^\dagger b)^2\\
&+g_m(a^\dagger b+ab^\dagger)\\
&+\Omega_d(b^\dagger+b),
\end{aligned}
}
```

其中

```math
\delta_c=\omega_c-\omega_d,
```

```math
\delta_m=\omega_m-\omega_d.
```

## 4.2 为什么要选择旋转参考系？

在实验室参考系中，外部驱动以频率 $\omega_d$ 振荡。

变换到旋转参考系之后，驱动项不再显含时间，系统的频率也统一变成相对于驱动频率的失谐量。

这使得稳态分析变得简单，也方便后续研究有效失谐与磁子数之间的非线性关系。

---

# 5. Fröhlich–Nakajima 变换的逐步计算

这是原文 Appendix C 中数学推导最集中的部分。

作者通过幺正变换消去大失谐条件下的光子—磁子相互作用，得到有效哈密顿量。

## 5.1 分离自由项与相互作用项

写成

```math
H'=H_0+H_I.
```

其中

```math
H_0=
\delta_ca^\dagger a+
\delta_mn+
Kn^2+
\Omega_d(b^\dagger+b),
```

```math
H_I=g_m(a^\dagger b+ab^\dagger).
```

构造反厄米生成元：

```math
V=\lambda_1(a^\dagger b-ab^\dagger)
+\lambda_2(a^\dagger-a).
```

通过幺正变换

```math
U=e^V
```

消去一阶相互作用项。

要求

```math
\boxed{
[H_0,V]+H_I=0.
}
```

保留到二阶，得到

```math
\boxed{
H_{\mathrm{eff}}
\approx H_0+\frac12[H_I,V].
}
```

## 5.2 计算线性频率项的对易子

首先计算

```math
[\delta_ca^\dagger a+\delta_mn,a^\dagger b].
```

利用

```math
[a^\dagger a,a^\dagger]=a^\dagger,
```

```math
[n,b]=-b,
```

得到

```math
[\delta_ca^\dagger a+\delta_mn,a^\dagger b]
=(\delta_c-\delta_m)a^\dagger b.
```

同理：

```math
[\delta_ca^\dagger a+\delta_mn,ab^\dagger]
=-(\delta_c-\delta_m)ab^\dagger.
```

因此

```math
\begin{aligned}
&[\delta_ca^\dagger a+\delta_mn,
\lambda_1(a^\dagger b-ab^\dagger)]\\
&=\lambda_1(\delta_c-\delta_m)
(a^\dagger b+ab^\dagger).
\end{aligned}
```

注意：

```math
\delta_c-\delta_m
=(\omega_c-\omega_d)-(\omega_m-\omega_d).
```

所以

```math
\boxed{
\delta_c-\delta_m=\Delta
}
```

其中

```math
\Delta=\omega_c-\omega_m.
```

驱动频率在失谐差中完全抵消。

## 5.3 计算 Kerr 项产生的对易子

利用前面得到的恒等式：

```math
[n^2,b]=-(2n+1)b.
```

因此

```math
[n^2,a^\dagger b]
=-a^\dagger(2n+1)b.
```

同理：

```math
[n^2,ab^\dagger]
=ab^\dagger(2n+1).
```

于是

```math
\begin{aligned}
&[Kn^2,\lambda_1(a^\dagger b-ab^\dagger)]\\
&=-\lambda_1K[
(2n+1)a^\dagger b+
ab^\dagger(2n+1)].
\end{aligned}
```

这一项非常重要。

它说明磁子数目会改变光子—磁子耦合消除过程中的有效失谐。

换句话说，Kerr 非线性不仅改变磁子自身的频率，还会影响两个模式之间的有效耦合。

## 5.4 计算驱动项产生的对易子

考虑

```math
[\Omega_d(b^\dagger+b),a^\dagger b].
```

由于

```math
[b^\dagger,b]=-1,
```

所以

```math
[\Omega_d(b^\dagger+b),a^\dagger b]
=-\Omega_da^\dagger.
```

同理：

```math
[\Omega_d(b^\dagger+b),-ab^\dagger]
=-\Omega_da.
```

因此

```math
\boxed{
[\Omega_d(b^\dagger+b),
\lambda_1(a^\dagger b-ab^\dagger)]
=-\lambda_1\Omega_d(a^\dagger+a).
}
```

另外：

```math
[\delta_ca^\dagger a,\lambda_2(a^\dagger-a)]
=\lambda_2\delta_c(a^\dagger+a).
```

## 5.5 汇总所有对易子

将上述结果合并：

```math
\begin{aligned}
[H_0,V]+H_I
={}&\lambda_1(\delta_c-\delta_m)
(a^\dagger b+ab^\dagger)\\
&-\lambda_1K[
(2n+1)a^\dagger b+
ab^\dagger(2n+1)]\\
&-\lambda_1\Omega_d(a^\dagger+a)\\
&+\lambda_2\delta_c(a^\dagger+a)\\
&+g_m(a^\dagger b+ab^\dagger).
\end{aligned}
```

这就是原文公式（C6）的来源。

## 5.6 平均场近似与系数求解

由于实验中产生了相当数量的磁子，可以采用平均场近似：

```math
n=b^\dagger b\approx N,
```

其中

```math
N=\langle b^\dagger b\rangle.
```

在 $N\gg1$ 时，

```math
2N+1\approx2N.
```

于是：

```math
\begin{aligned}
[H_0,V]+H_I
\approx{}&
[\lambda_1(\Delta-2KN)+g_m]
(a^\dagger b+ab^\dagger)\\
&+(-\lambda_1\Omega_d+\lambda_2\delta_c)
(a^\dagger+a).
\end{aligned}
```

令两个独立算符项的系数分别为零：

```math
\lambda_1(\Delta-2KN)+g_m=0,
```

```math
-\lambda_1\Omega_d+\lambda_2\delta_c=0.
```

解得

```math
\boxed{
\lambda_1=-\frac{g_m}{\Delta-2KN}
}
```

以及

```math
\boxed{
\lambda_2=
-\frac{g_m\Omega_d}
{\delta_c(\Delta-2KN)}.
}
```

这里出现了一个重要结果：

```math
\boxed{
\Delta_{\mathrm{eff}}\approx\Delta-2KN.
}
```

即磁子数目会改变光子—磁子耦合中的有效失谐。

## 5.7 二阶对易子的计算

接下来需要计算

```math
[H_I,V].
```

先定义

```math
A=a^\dagger b,
\qquad
B=ab^\dagger.
```

则

```math
[A+B,A-B]=-2[A,B].
```

计算：

```math
\begin{aligned}
[A,B]
&=a^\dagger bab^\dagger-ab^\dagger a^\dagger b\\
&=a^\dagger a\,bb^\dagger
-aa^\dagger b^\dagger b.
\end{aligned}
```

利用

```math
bb^\dagger=n+1,
```

```math
aa^\dagger=a^\dagger a+1,
```

得到

```math
\begin{aligned}
[A,B]
&=a^\dagger a(n+1)
-(a^\dagger a+1)n\\
&=a^\dagger a-n.
\end{aligned}
```

因此：

```math
\boxed{
[A+B,A-B]=2(n-a^\dagger a).
}
```

于是：

```math
\frac12[H_I,\lambda_1(a^\dagger b-ab^\dagger)]
=g_m\lambda_1(n-a^\dagger a).
```

代入

```math
\lambda_1=-\frac{g_m}{\Delta-2KN},
```

得到

```math
\frac12[H_I,V]
=
\frac{g_m^2}{\Delta-2KN}
(a^\dagger a-n)
+\text{其他驱动修正项}.
```

在

```math
\left|\frac{2KN}{\Delta}\right|\ll1
```

的条件下展开：

```math
\begin{aligned}
\frac{1}{\Delta-2KN}
&=\frac{1}{\Delta}
\frac{1}{1-2KN/\Delta}\\
&\approx\frac{1}{\Delta}
+\frac{2KN}{\Delta^2}.
\end{aligned}
```

因此腔模获得的修正为

```math
\frac{g_m^2}{\Delta}a^\dagger a
+
\frac{2g_m^2KN}{\Delta^2}a^\dagger a.
```

磁子模则获得相应的负修正。

再将原始 Kerr 项在平均场近似下处理，便得到原文公式（C11）和（C14）中的有效频率项。

驱动振幅也会发生修正：

```math
\boxed{
\Omega_d'=
\left[
1-\frac{1}{2\delta_c}
\left(
\frac{g_m^2}{\Delta}
+\frac{2g_m^2KN}{\Delta^2}
\right)
\right]\Omega_d.
}
```

这里的 $\Omega_d'$ 是变换之后的有效驱动振幅。

---

# 6. 为什么腔模与磁子模的频移大小不同？

原文有效哈密顿量中的 Kerr 修正分别为

```math
\Delta_c=
\frac{2g_m^2}{\Delta^2}KN,
```

以及

```math
\Delta_m=
\left(1-\frac{2g_m^2}{\Delta^2}\right)KN.
```

两者的比值为

```math
\frac{\Delta_c}{\Delta_m}
=
\frac{2g_m^2/\Delta^2}
{1-2g_m^2/\Delta^2}.
```

在

```math
g_m\ll\Delta
```

的情况下，

```math
\boxed{
\frac{\Delta_c}{\Delta_m}
\approx2\left(\frac{g_m}{\Delta}\right)^2.
}
```

代入实验参数：

```math
\frac{g_m}{\Delta}
=\frac{42}{550}\approx0.0764.
```

所以：

```math
\frac{\Delta_c}{\Delta_m}
\approx2(0.0764)^2
\approx0.0117.
```

也就是说，腔模频移大约只有磁子频移的百分之一。

这解释了为什么实验中磁子频率移动更加明显，而腔模频移相对较小。

**物理理解：** 磁子频率直接受到 Kerr 非线性的影响，而腔模只能通过光子—磁子耦合间接感受到这种非线性，因此其响应受到失谐的抑制。

---

# 7. 从哈密顿量推导量子朗之万方程

原文 Appendix D 直接给出了量子朗之万方程。这里补充其算符计算。

考虑旋转参考系中的哈密顿量：

```math
\begin{aligned}
H'={}&\delta_ca^\dagger a+\delta_mn+Kn^2\\
&+g_m(a^\dagger b+ab^\dagger)
+\Omega_d(b^\dagger+b).
\end{aligned}
```

海森堡运动方程为

```math
\frac{dO}{dt}=-i[O,H'].
```

之后加入腔模和磁子模的耗散项。

## 7.1 腔模运动方程

利用

```math
[a,a^\dagger a]=a,
```

```math
[a,a^\dagger b]=b,
```

```math
[a,ab^\dagger]=0,
```

得到

```math
[a,H']=\delta_ca+g_mb.
```

因此：

```math
\frac{da}{dt}
=-i\delta_ca-ig_mb.
```

加入腔损耗：

```math
\boxed{
\frac{da}{dt}
=-i\delta_ca-ig_mb-\frac{\kappa}{2}a.
}
```

## 7.2 磁子运动方程

利用

```math
[b,n]=b,
```

以及

```math
[b,n^2]=(2n+1)b,
```

得到

```math
[b,\delta_mn]=\delta_mb,
```

```math
[b,Kn^2]=K(2n+1)b.
```

光子—磁子耦合项满足

```math
[b,g_m(a^\dagger b+ab^\dagger)]
=g_ma.
```

驱动项满足

```math
[b,\Omega_d(b^\dagger+b)]=\Omega_d.
```

所以：

```math
[b,H']
=
\delta_mb+K(2n+1)b+g_ma+\Omega_d.
```

代入海森堡方程，并加入磁子耗散：

```math
\boxed{
\begin{aligned}
\frac{db}{dt}={}&
-i\delta_mb-i(2Kn+K)b\\
&-ig_ma-i\Omega_d-\frac{\gamma_m}{2}b.
\end{aligned}
}
```

这就是原文公式（D1）。

这里特别值得注意：

```math
\boxed{
\text{Kerr 项在运动方程中产生 }K(2n+1)b.
}
```

它并不是简单的 $Knb$。

这一差异完全来自玻色算符的非对易性。

---

# 8. 从量子算符到平均场稳态方程

作者将算符分解为稳态平均值和量子涨落：

```math
a=A+\delta a,
```

```math
b=B+\delta b.
```

其中：

- $A,B$：稳态相干振幅；
- $\delta a,\delta b$：量子涨落。

在相干振幅占主导的情况下：

```math
\langle b^\dagger b\rangle\approx|B|^2.
```

定义

```math
N=|B|^2.
```

稳态条件为

```math
\frac{dA}{dt}=0,
\qquad
\frac{dB}{dt}=0.
```

于是得到

```math
0=-i\delta_cA-ig_mB-\frac{\kappa}{2}A,
```

以及

```math
\begin{aligned}
0={}&-i\delta_mB-i(2KN+K)B\\
&-ig_mA-i\Omega_d-\frac{\gamma_m}{2}B.
\end{aligned}
```

接下来需要消去腔模振幅 $A$，得到只含磁子振幅 $B$ 的方程。

---

# 9. 补全公式（D3）到（D5）的推导

这是原文中最值得仔细推导的一步。

## 9.1 消去腔模振幅

由腔模稳态方程：

```math
0=-i\delta_cA-ig_mB-\frac{\kappa}{2}A.
```

整理：

```math
\left(i\delta_c+\frac{\kappa}{2}\right)A
=-ig_mB.
```

所以：

```math
\boxed{
A=-\frac{g_m}{\delta_c-i\kappa/2}B.
}
```

## 9.2 使用有效共振条件

根据原文公式（C15），驱动频率调谐到磁子有效共振附近：

```math
\omega_d=
\omega_m-\frac{g_m^2}{\Delta}
+
\left(1-\frac{2g_m^2}{\Delta^2}\right)KN.
```

在大失谐条件下：

```math
\delta_m=\omega_m-\omega_d
\approx\frac{g_m^2}{\Delta}-KN.
```

同时：

```math
\delta_c=\omega_c-\omega_d
=\Delta+\delta_m
\approx\Delta.
```

## 9.3 代入磁子稳态方程

将 $A$ 代入磁子方程，并整体乘以 $i$，得到

```math
\begin{aligned}
0={}&
\left[
\delta_m+2KN+K
-\frac{g_m^2}{\Delta-i\kappa/2}
-\frac{i\gamma_m}{2}
\right]B\\
&+\Omega_d.
\end{aligned}
```

再代入

```math
\delta_m\approx\frac{g_m^2}{\Delta}-KN,
```

得到

```math
\begin{aligned}
0={}&
\left[
KN+K+\frac{g_m^2}{\Delta}
-\frac{g_m^2}{\Delta-i\kappa/2}
-\frac{i\gamma_m}{2}
\right]B\\
&+\Omega_d.
\end{aligned}
```

由于 $N\gg1$，可以忽略与 $KN$ 相比很小的常数项 $K$。

因此：

```math
\left[
KN+\frac{g_m^2}{\Delta}
-\frac{g_m^2}{\Delta-i\kappa/2}
-\frac{i\gamma_m}{2}
\right]B+\Omega_d=0.
```

## 9.4 进一步使用大失谐近似

在

```math
\Delta\gg\kappa
```

时，

```math
\frac{1}{\Delta-i\kappa/2}
\approx
\frac{1}{\Delta}
+i\frac{\kappa}{2\Delta^2}.
```

所以：

```math
\frac{g_m^2}{\Delta}
-\frac{g_m^2}{\Delta-i\kappa/2}
\approx
-i\frac{g_m^2\kappa}{2\Delta^2}.
```

该修正相对于磁子损耗项很小，可以忽略。

最终得到

```math
\boxed{
\left(K|B|^2-i\frac{\gamma_m}{2}\right)B
+\Omega_d=0.
}
```

这就是原文公式（D5）。

**这里最关键的不是代数，而是近似的组合：**

1. 使用有效磁子共振条件；
2. 利用大失谐消去腔模；
3. 忽略相对较小的腔线宽修正；
4. 利用较大的磁子占据数忽略常数项 $K$。

---

# 10. 完整推导驱动功率与频移的关系

从公式（D5）出发：

```math
\left(K|B|^2-i\frac{\gamma_m}{2}\right)B
=-\Omega_d.
```

两边取模平方：

```math
\left|K|B|^2-i\frac{\gamma_m}{2}\right|^2
|B|^2=|\Omega_d|^2.
```

利用

```math
|x-iy|^2=x^2+y^2,
```

得到

```math
\left[
K^2|B|^4+
\left(\frac{\gamma_m}{2}\right)^2
\right]|B|^2
=|\Omega_d|^2.
```

定义磁子频率移动：

```math
\Delta_m=K|B|^2.
```

于是：

```math
K^2|B|^4=\Delta_m^2,
```

```math
K|B|^2=\Delta_m.
```

将原方程两边乘以 $K$，得到

```math
\left[
\Delta_m^2+
\left(\frac{\gamma_m}{2}\right)^2
\right]\Delta_m
=K|\Omega_d|^2.
```

由于驱动振幅的平方与输入功率成正比：

```math
|\Omega_d|^2=\eta P,
```

因此：

```math
K|\Omega_d|^2=cP.
```

最终：

```math
\boxed{
\left[
\Delta_m^2+
\left(\frac{\gamma_m}{2}\right)^2
\right]\Delta_m=cP.
}
```

这就是原文公式（6）。

这里的 $c$ 包含驱动场与磁子模式之间的有效耦合和功率归一化等因素。原文将其作为实验拟合参数，并没有给出完整的实验标定表达式。

---

# 11. 为什么弱驱动与强驱动呈现不同的标度关系？

将公式（6）展开：

```math
\Delta_m^3+
\left(\frac{\gamma_m}{2}\right)^2\Delta_m
=cP.
```

这里存在两个竞争项：

```math
\Delta_m^3
```

和

```math
\left(\frac{\gamma_m}{2}\right)^2\Delta_m.
```

## 11.1 弱驱动极限

当

```math
\Delta_m\ll\frac{\gamma_m}{2}
```

时，三次项可以忽略：

```math
\left(\frac{\gamma_m}{2}\right)^2\Delta_m
\approx cP.
```

所以：

```math
\boxed{
\Delta_m\approx\frac{4c}{\gamma_m^2}P.
}
```

即：

```math
\boxed{\Delta_m\propto P.}
```

弱驱动下，磁子频移与驱动功率呈线性关系。

## 11.2 强驱动极限

当

```math
\Delta_m\gg\frac{\gamma_m}{2}
```

时，线性项可以忽略：

```math
\Delta_m^3\approx cP.
```

所以：

```math
\boxed{
\Delta_m=(cP)^{1/3}.
}
```

即：

```math
\boxed{\Delta_m\propto P^{1/3}.}
```

## 11.3 交叉功率的估算

两项大小相当时：

```math
\Delta_m^2\sim
\left(\frac{\gamma_m}{2}\right)^2.
```

因此：

```math
\Delta_m\sim\frac{\gamma_m}{2}.
```

代入原方程：

```math
cP_*
\sim
2\left(\frac{\gamma_m}{2}\right)^3.
```

得到：

```math
\boxed{
P_*\sim\frac{\gamma_m^3}{4c}.
}
```

这是弱驱动与强驱动之间的近似交叉功率，而不是严格的相变点。

物理上，它反映了耗散与非线性频移之间主导地位的转换。

---

# 12. 为什么这篇论文没有直接得到双稳态？

这一点对后续研究尤其重要。

原文得到的稳态关系为

```math
\Delta_m^3+
\left(\frac{\gamma_m}{2}\right)^2\Delta_m
-cP=0.
```

定义

```math
F(\Delta_m)=
\Delta_m^3+
\left(\frac{\gamma_m}{2}\right)^2\Delta_m-cP.
```

对其求导：

```math
F'(\Delta_m)=
3\Delta_m^2+
\left(\frac{\gamma_m}{2}\right)^2.
```

由于

```math
F'(\Delta_m)>0,
```

所以 $F$ 是严格单调递增函数。

对于给定的驱动功率，方程只有一个实数解。

因此，这篇论文所推导的特定稳态关系并没有产生 Kerr 双稳态所需的三解结构。

## 12.1 引入非零失谐之后会发生什么？

进一步考虑一个一般的受驱 Kerr 振子：

```math
\dot B=
-\left[
i(\delta+K|B|^2)+\frac{\gamma}{2}
\right]B-i\Omega.
```

这里：

- $\delta$：线性失谐；
- $K$：Kerr 系数；
- $\gamma$：振子损耗率；
- $\Omega$：驱动振幅。

在稳态下：

```math
\left[
(\delta+K|B|^2)^2+
\left(\frac{\gamma}{2}\right)^2
\right]|B|^2
=\Omega^2.
```

令

```math
N=|B|^2.
```

得到

```math
\boxed{
N\left[
(\delta+KN)^2+
\left(\frac{\gamma}{2}\right)^2
\right]
=\Omega^2.
}
```

展开：

```math
K^2N^3+2\delta KN^2+
\left(\delta^2+\frac{\gamma^2}{4}\right)N
-\Omega^2=0.
```

这是关于磁子数 $N$ 的三次方程。

与原文的稳态关系不同，这里保留了振幅依赖的有效失谐：

```math
\boxed{
\delta_{\mathrm{eff}}=\delta+KN.
}
```

磁子数增加会改变系统的有效共振条件，而共振条件又会反过来影响磁子数。

这就是非线性反馈。

## 12.2 双稳态出现的条件

对稳态曲线

```math
F(N)=N\left[
(\delta+KN)^2+\frac{\gamma^2}{4}
\right]
```

求导：

```math
F'(N)=
(\delta+KN)^2+
\frac{\gamma^2}{4}
+2KN(\delta+KN).
```

整理：

```math
\boxed{
F'(N)=
(\delta+KN)(\delta+3KN)
+\frac{\gamma^2}{4}.
}
```

当存在两个折叠点时，稳态曲线才可能形成三个解。

令

```math
F'(N)=0,
```

并定义

```math
y=\delta+KN.
```

则

```math
3y^2-2\delta y+\frac{\gamma^2}{4}=0.
```

要使其具有两个不同的实数解，需要判别式满足

```math
4\delta^2-3\gamma^2>0.
```

因此：

```math
\boxed{
|\delta|>\frac{\sqrt3}{2}\gamma.
}
```

在当前失谐定义下，对于正 Kerr 系数，还需要选择适当的负失谐方向，通常要求

```math
K\delta<0.
```

这说明双稳态不仅取决于 Kerr 系数，还取决于驱动失谐和耗散。

**注意：** 这一节是对一般受驱 Kerr 振子的进一步补充，并不是 2016 PRB 原文已经完成的双稳态分析。

---

# 13. 几个容易混淆的物理问题

## 13.1 Kerr 系数的正负究竟意味着什么？

原文定义：

```math
K=\frac{\mu_0K_{\mathrm{an}}\gamma^2}
{M^2V_m}.
```

其符号取决于磁晶各向异性常数的定义、晶轴方向以及磁场配置。

在本文的实验配置下，磁子频率随着驱动功率增加而向高频方向移动，即发生蓝移。

在本文采用的频率定义下，这对应正的有效 Kerr 系数。

如果 Kerr 系数为负，则可能出现相反的红移。

因此，研究双稳态时不能只关注 Kerr 系数的绝对值，还必须确定它的符号。

## 13.2 为什么腔模频移与 $g_m^2/\Delta^2$ 有关？

在大失谐条件下，光子和磁子之间主要通过虚跃迁产生频率修正。

普通的二阶色散修正为

```math
\frac{g_m^2}{\Delta}.
```

加入 Kerr 非线性后，有效失谐变成

```math
\Delta-2KN.
```

因此：

```math
\frac{g_m^2}{\Delta-2KN}
\approx
\frac{g_m^2}{\Delta}
+\frac{2g_m^2KN}{\Delta^2}.
```

第二项就是 Kerr 非线性引起的腔模频率修正。

因此，额外的 $1/\Delta$ 来自对有效失谐分母的展开。

## 13.3 平均场近似究竟忽略了什么？

平均场分解：

```math
b=B+\delta b.
```

其中 $B$ 是相干振幅，$\delta b$ 是量子涨落。

当相干振幅占主导时：

```math
\langle b^\dagger b\rangle\approx|B|^2.
```

这一近似简化了非线性稳态计算，但并不意味着量子涨落不存在。

它没有完整描述：

- 稳态附近的量子涨落；
- 噪声诱导的稳态跃迁；
- 腔模与磁子模之间的量子关联；
- 双稳态折叠点附近的涨落增强。

如果后续希望研究噪声驱动的跃迁，需要进一步考虑量子涨落或随机动力学。

## 13.4 数值模拟中需要检查哪些近似条件？

本文的理论推导涉及多个小参数：

```math
\frac{g_m}{\Delta}\ll1,
```

```math
\frac{\kappa}{\Delta}\ll1,
```

```math
\frac{KN}{\Delta}\ll1.
```

它们分别控制：

1. 光子—磁子色散微扰展开；
2. 腔线宽修正的忽略；
3. 非线性有效失谐的微扰展开。

进行数值扫描时，应该检查这些条件是否在整个参数范围内成立，而不能只在初始参数下验证。

---

# 14. 进一步值得研究的问题

下面这些问题并没有在原文中得到完整回答，但它们是从本文理论自然延伸出来的研究方向。

## 14.1 磁子 Kerr 非线性如何转化为极化激元 Kerr 非线性？

在光子和磁子发生杂化之后，可以定义下极化激元和上极化激元：

```math
p_{\mathrm{LP}}=ua+vb,
```

```math
p_{\mathrm{UP}}=va-ub.
```

这里 $u,v$ 是混合系数。

将反变换代入原始 Kerr 项：

```math
K(b^\dagger b)^2.
```

如果只考虑一个极化激元分支，并忽略与另一分支之间的散射项，那么其有效 Kerr 系数近似为

```math
\boxed{
K_{\mathrm{LP}}\sim K|v|^4.
}
```

为什么是四次方？

因为原始 Kerr 相互作用包含四个磁子算符，而每个磁子算符投影到极化激元分支时都会贡献一个磁子振幅系数。

因此，Kerr 非线性会受到极化激元磁子成分的四次方调制。

更完整的推导还需要保留不同极化激元分支之间的交叉 Kerr 项和散射项。

## 14.2 失谐如何控制非线性响应？

非线性响应不仅依赖于 $K$，还依赖于驱动失谐：

```math
\delta=\omega_m-\omega_d.
```

通过系统扫描驱动频率与驱动功率，可以确定多稳态可能出现的参数区域。

这也是后续研究双稳态的重要切入点。

## 14.3 如何判断稳态解的稳定性？

即使稳态方程有三个实数解，也不能直接认为三个解都是物理稳定的。

需要在每一个稳态解附近进行线性化。

例如：

```math
a=A+\delta a,
```

```math
b=B+\delta b.
```

将其代入完整的动力学方程，保留涨落的一阶项：

```math
\frac{d\mathbf x}{dt}=J\mathbf x.
```

其中 $J$ 是雅可比矩阵（Jacobian matrix）。

通过求解

```math
\det(J-\lambda I)=0
```

得到特征值。

如果所有特征值的实部均小于零，则该稳态在线性扰动下稳定。

## 14.4 滞回现象如何产生？

当缓慢改变驱动频率或驱动功率时，系统可能沿着某一稳定分支演化。

当到达折叠点（Fold Point）时，该稳定分支消失，系统便会跳转到另一稳定分支。

反向扫描时，跳变发生在不同的位置。

因此产生滞回曲线（Hysteresis Loop）。

这需要对非线性稳态方程和动力学稳定性进行进一步分析，不能仅凭 2016 PRB 中的频率蓝移实验得出。

---

# 15. 本文需要掌握的数学工具

完成这篇论文的理论推导后，最值得保留的是以下数学工具：

| 数学工具 | 在本文中的用途 |
|---|---|
| 宏观自旋描述 | 将整个 YIG 球视为集体自旋 |
| Holstein–Primakoff 变换 | 将自旋算符转化为玻色磁子算符 |
| 玻色算符对易关系 | 推导 Kerr 非线性和运动方程 |
| 幺正变换 | 消除大失谐条件下的非共振耦合 |
| 微扰展开 | 推导有效哈密顿量中的频率修正 |
| 旋转参考系变换 | 消除驱动项的显含时间依赖 |
| 量子朗之万方程 | 引入系统耗散 |
| 平均场近似 | 求解非线性稳态响应 |
| 渐近分析 | 得到弱驱动和强驱动的标度关系 |
| 线性稳定性分析 | 区分稳定与不稳定的稳态分支 |

---

# 16. 最终逻辑梳理

这篇论文的理论逻辑可以整理为：

```math
\boxed{\text{磁晶各向异性能}}
```

```math
\Downarrow
```

```math
H_{\mathrm{an}}\propto S_z^2
```

```math
\Downarrow
```

```math
S_z=S-b^\dagger b
```

```math
\Downarrow
```

```math
\boxed{H_K=K(b^\dagger b)^2}
```

```math
\Downarrow
```

磁子频率依赖于磁子占据数

```math
\Downarrow
```

通过色散耦合影响腔模频率

```math
\Downarrow
```

利用量子朗之万方程描述耗散与驱动

```math
\Downarrow
```

得到磁子频率移动与驱动功率之间的关系

```math
\boxed{
\left[
\Delta_m^2+
\left(\frac{\gamma_m}{2}\right)^2
\right]\Delta_m=cP
}
```

进一步保留一般失谐条件，便可以研究非线性反馈、多稳态和滞回现象。

**最重要的收获：** Kerr 非线性不是一个孤立的数学修正项。它可以从材料的磁晶各向异性能出发，经由宏观自旋描述、玻色化、有效哈密顿量和耗散动力学，最终连接到实验可测量的频率响应。

这就是从微观物理机制走向非线性腔磁子动力学的完整理论路径。