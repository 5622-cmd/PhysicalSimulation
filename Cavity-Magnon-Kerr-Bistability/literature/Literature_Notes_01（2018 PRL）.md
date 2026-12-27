# 文献阅读笔记 01：腔磁子极化激元的双稳态

## Bistability of Cavity Magnon Polaritons (2018)

**原文：** Y.-P. Wang, G.-Q. Zhang, D. Zhang, T.-F. Li, C.-M. Hu, and J.
Q. You, *Physical Review Letters* **120**, 057202 (2018).

**DOI：**
[10.1103/PhysRevLett.120.057202](https://doi.org/10.1103/PhysRevLett.120.057202)

**预印本：** [arXiv:1707.06509](https://arxiv.org/abs/1707.06509)

**配套材料：** Supplemental Material for *Bistability of Cavity
Magnon-Polaritons*.

**笔记性质：**
本文档是个人理论精读与补充推导笔记，不替代原论文。文中用“原文结果”“补充推导”和“进一步讨论”区分论文明确给出的结果、为理解公式而展开的推导，以及由模型进一步得到但并非论文直接证明的物理判断。

------------------------------------------------------------------------

## 阅读导航

1.  [研究问题与核心物理图像](#一研究问题与核心物理图像)
2.  [实验装置、反交叉与模式组成](#二实验装置反交叉与模式组成)
3.  [Drive、Probe 与滞回的实验判据](#三driveprobe-与滞回的实验判据)
4.  [磁子 Kerr 非线性的微观来源](#四磁子-kerr-非线性的微观来源)
5.  [从 Hamiltonian
    到平均场运动方程](#五从-hamiltonian-到平均场运动方程)
6.  [LP/UP 对角化与有效 Kerr 系数](#六lpup-对角化与有效-kerr-系数)
7.  [双稳态方程的推导](#七双稳态方程的推导)
8.  [折叠点、稳定性与滞回](#八折叠点稳定性与滞回)
9.  [为什么 UP
    没有被主要驱动却仍然发生频移](#九为什么-up-没有被主要驱动却仍然发生频移)
10. [额外磁静力模式与小凹陷](#十额外磁静力模式与小凹陷)
11. [实验参数与符号表](#十一实验参数与符号表)
12. [模型近似、适用范围与局限](#十二模型近似适用范围与局限)
13. [对后续数值工作的直接启示](#十三对后续数值工作的直接启示)
14. [阅读后应当真正掌握的结论](#十四阅读后应当真正掌握的结论)
15. [参考文献与补充阅读](#十五参考文献与补充阅读)

> **GitHub 数学公式说明：** 本笔记使用 GitHub 支持的 `$...$` 行内公式和
> `$$...$$` 独立公式。公式编号采用正文中的手动编号，不依赖 LaTeX 的
> `\label`、`\ref` 自动交叉引用，以避免 GitHub Markdown
> 预览时出现兼容性问题。请在 GitHub 仓库中直接打开本文件，而不是点击 Raw
> 查看。

------------------------------------------------------------------------

# 一、研究问题与核心物理图像

## 1.1 这篇论文究竟研究什么？

系统由两个线性模式和一个非线性自由度组成：

- 腔光子模式，湮灭算符为 $a$，裸频率为 $\omega_c$；
- YIG 球中的 Kittel 磁子模式，湮灭算符为 $b$，裸频率为 $\omega_m$；
- 磁子 Kerr 非线性，来源于 YIG 的磁晶各向异性。

光子和磁子通过磁偶极相互作用耦合。在线性强耦合条件下，二者不再是独立的本征模式，而形成下支和上支腔磁子极化激元（lower/upper
polaritons，简称 LP/UP）。

论文要回答的核心问题是：

**磁子具有 Kerr
非线性时，这种非线性如何影响光子–磁子混合态，并使极化激元出现双稳态和滞回？**

论文的主要实验结果有三层：

1.  在 LP 上观察到随驱动功率或驱动失谐变化的双稳态频移；
2.  改变 YIG 晶体取向，使 Kerr
    系数改变符号，进而改变频移方向和双稳态所需的失谐符号；
3.  在远离反交叉的位置，主要驱动 LP，却同时观察到 LP 与 UP
    的双稳态频移，说明磁子非线性可以通过混合模式间的交叉 Kerr
    相互作用影响光子主导的 UP。

## 1.2 贯穿全文的物理链条

$$
\boxed{ \text{磁晶各向异性} \longrightarrow \text{磁子 Kerr 非线性} \longrightarrow \text{极化激元频率随占据数变化} \longrightarrow \text{非线性稳态与双稳态} }
$$

在远离反交叉处，还存在另一条重要链条：

$$
\boxed{ \text{LP 占据数变化} \longrightarrow \text{LP--UP 交叉 Kerr 相互作用} \longrightarrow \text{UP 发生频移} }
$$

需要始终记住：**非线性最初来自磁子自由度；光子主导的极化激元可以通过混合而继承这种非线性。**

------------------------------------------------------------------------

# 二、实验装置、反交叉与模式组成

## 2.1 实验装置

实验使用三维矩形微波腔和一个小尺寸 YIG 球：

- 腔体采用 $\mathrm{TE}_{102}$ 模式；
- YIG 球放置在腔磁场的反节附近；
- 外加静磁场 $B_0$ 调节 Kittel 模式频率；
- Port 1 和 Port 2 连接 VNA，用于测量透射谱；
- Port 3 通过环形天线向 YIG 球施加强驱动。

偏置磁场、驱动微波磁场和腔模磁场在 YIG
球附近近似相互垂直。实验主要关注空间均匀的 Kittel
模式，以减小其他磁静力模式的影响。

## 2.2 线性耦合 Hamiltonian

先暂时忽略 Kerr 非线性和驱动。取 $\hbar=1$，线性 Hamiltonian 为

$$
H_0= \omega_c a^\dagger a+ \omega_m b^\dagger b+ g_m(a^\dagger b+ab^\dagger).
$$

**式（2.1）**

其中 $g_m$
是光子–磁子耦合强度。最后一项描述一个光子与一个磁子之间的相干交换。

在单激发空间中，或等价地在玻色算符的线性模式问题中，频率矩阵为

$$
\mathcal H_0=
\begin{pmatrix}
\omega_c & g_m\\
g_m & \omega_m
\end{pmatrix}.
$$

**式（2.2）**

本征频率由特征方程决定：

$$
\det(\mathcal H_0-\omega I)=0.
$$

展开：

$$
(\omega_c-\omega)(\omega_m-\omega)-g_m^2=0.
$$

这是关于 $\omega$ 的二次方程，解为

$$
\boxed{ \omega_{\mathrm{LP/UP}} = \frac{\omega_c+\omega_m}{2} \mp \frac{1}{2} \sqrt{(\omega_c-\omega_m)^2+4g_m^2} }.
$$

**式（2.3）**

这里 LP 取负号，UP 取正号。

定义裸模式失谐

$$
\Delta_0=\omega_c-\omega_m,
$$

并定义

$$
R=\sqrt{\Delta_0^2+4g_m^2}.
$$

于是两支极化激元的频率间隔为

$$
\omega_{\mathrm{UP}}-\omega_{\mathrm{LP}}=R.
$$

在共振点 $\omega_c=\omega_m$，有 $R=2g_m$，因此最小频率间隔为

$$
\boxed{\omega_{\mathrm{UP}}-\omega_{\mathrm{LP}}=2g_m.}
$$

论文测得 $g_m/2\pi=41\ \mathrm{MHz}$，所以反交叉处的完整频率劈裂为
$2g_m/2\pi=82\ \mathrm{MHz}$。

## 2.3 混合角与 LP/UP 的组成

引入混合角 $\theta$，令

$$
\tan 2\theta=\frac{2g_m}{\Delta_0}.
$$

定义

$$
u=\cos\theta,\qquad v=\sin\theta,
$$

并选择相位使 $u,v$ 为实数。可以定义极化激元算符

$$
p=ub-va,\qquad q=vb+ua.
$$

**式（2.4）**

其中 $p$ 对应 LP，$q$ 对应 UP。反变换为

$$
b=up+vq,\qquad a=-vp+uq.
$$

**式（2.5）**

权重为

$$
u^2=\frac12\left(1+\frac{\Delta_0}{R}\right), \qquad v^2=\frac12\left(1-\frac{\Delta_0}{R}\right).
$$

**式（2.6）**

因此：

| 模式 | 磁子占比 | 光子占比 |
|------|---------:|---------:|
| LP   |    $u^2$ |    $v^2$ |
| UP   |    $v^2$ |    $u^2$ |

在共振点 $\Delta_0=0$：

$$
u^2=v^2=\frac12.
$$

LP 和 UP 都是各含一半磁子、一半光子的混合态。

远离共振时，模式成分逐渐接近裸模式。对于 $\Delta_0>0$，即
$\omega_c>\omega_m$，LP 更偏磁子，UP 更偏光子。

## 2.4 Fig. 1(b) 中 A、B、C 三点

- **A 点：** 接近反交叉，LP/UP 都是明显的光子–磁子混合态；
- **B 点：** 远离共振的 LP，主要为磁子成分；
- **C 点：** 远离共振的 UP，主要为腔光子成分。

这三个点的意义不是“有三种不同粒子”，而是同一组耦合本征模式在不同失谐下具有不同的光子/磁子权重。

因此，磁子 Kerr 非线性对 A 点的 LP 作用通常比对 B 点的 LP 弱：在共振处
LP 的磁子权重为 $1/2$，而 Kerr 系数最终按磁子权重的平方缩放；在 B 点，LP
的磁子成分接近 1。

## 2.5 强耦合的定量判断

论文给出的参数为

$$
\frac{g_m}{2\pi}=41\ \mathrm{MHz},\qquad \frac{\kappa}{2\pi}=3.8\ \mathrm{MHz},\qquad \frac{\gamma_m}{2\pi}=17.5\ \mathrm{MHz}.
$$

其中 $\kappa$ 和 $\gamma_m$ 是腔光子与 Kittel
磁子的能量衰减率（谱线宽度约定），相应的振幅方程中出现 $\kappa/2$ 和
$\gamma_m/2$。

论文采用的强耦合判断是 $g_m>\kappa,\gamma_m$。还可以构造协同性

$$
C=\frac{4g_m^2}{\kappa\gamma_m}.
$$

代入上述以同一频率单位表示的数值，得到
$C\approx101$，说明系统处于明显的强耦合区间。

------------------------------------------------------------------------

# 三、Drive、Probe 与滞回的实验判据

## 3.1 Drive 与 Probe 的职责不同

**Drive tone：** 由 Port 3 输入，直接驱动 YIG
球，产生较大的磁子占据数，从而激活 Kerr 非线性。

**Probe tone：** 由 Port 1 输入、从 Port 2 输出，由 VNA
测量透射。它用于读取系统在当前驱动条件下的共振响应。

VNA 测量复数透射系数

$$
S_{21}=|S_{21}|e^{i\phi},
$$

论文展示的透射强度为

$$
|S_{21}|^2.
$$

可以把实验设计概括为

$$
\boxed{\text{Drive 改变系统，Probe 读取系统。}}
$$

Probe 足够弱，目的是尽量不改变由 Drive 建立的非线性稳态。若 Probe
过强，它本身也可能激发系统并影响被测响应。

## 3.2 Fig. 2(a) 与 Fig. 2(b) 分别扫描什么？

- Fig. 2(a)：固定驱动失谐 $\delta_{\mathrm{LP}}$，改变驱动功率
  $P_d$，测量 LP 频移 $\Delta_{\mathrm{LP}}$；
- Fig. 2(b)：固定驱动功率 $P_d$，改变驱动失谐
  $\delta_{\mathrm{LP}}$，测量 $\Delta_{\mathrm{LP}}$。

黑色圆点和蓝色三角形分别代表正向扫描与反向扫描，红色虚线为理论曲线。

真正的双稳态判据是：在相同控制参数范围内，系统的响应取决于扫描历史，正向和反向扫描得到不同路径，并在不同临界点发生跳变。这就是滞回。

## 3.3 Fig. 3：晶体取向控制 Kerr 符号

论文将 YIG 球的不同晶轴分别沿静磁场方向放置：

- `[100]` 取向：有效 Kerr 系数为正，出现蓝移，双稳态出现在
  $\delta_{\mathrm{LP}}<0$；
- `[110]` 取向：有效 Kerr 系数为负，出现红移，双稳态出现在
  $\delta_{\mathrm{LP}}>0$。

这说明双稳态不是只由“强驱动”决定。非线性频移的方向和驱动失谐的符号必须配合，才能形成有利于自增强的反馈。

注意：图中顺时针/逆时针的判断还依赖横纵轴及扫描方向。比较 Fig. 3(a) 和
Fig. 3(b)
时，不要只凭“图形看起来向哪边转”就认定方向相同；应明确各自扫描的控制参数。

## 3.4 补充材料 Fig. S1：从二维透射图中识别跳变

补充材料给出了与主文滞回曲线对应的二维透射谱。对驱动功率扫描，可以直接看到透射峰在正向和反向扫描时于不同功率发生跳变。原始阅读记录中从图上读取的近似位置为：

- 正向扫描：约 $190\ \mathrm{mW}$；
- 反向扫描：约 $120\ \mathrm{mW}$。

对驱动失谐扫描，图上读取的近似切换位置约为 $-15\ \mathrm{MHz}$ 和
$-21\ \mathrm{MHz}$。这些数值是从图中读取的近似值，不应当作高精度拟合参数。

主文图中有时用 dBm、有时用 mW。两者是功率的不同表示方式：

$$
P(\mathrm{mW})=10^{P_{\mathrm{dBm}}/10}.
$$

例如
$25\ \mathrm{dBm}\approx316\ \mathrm{mW}$。整理实验参数时必须先统一单位，不能把
dBm 数值直接当成 mW 使用。

------------------------------------------------------------------------

# 四、磁子 Kerr 非线性的微观来源

## 4.1 从磁晶各向异性到 $S_z^2$

Kerr 非线性并不是为了拟合曲线而任意添加的数学项。它来自 YIG
的磁晶各向异性能量。

对 `[100]` 取向，沿外磁场方向选取量子化轴。有效磁子 Hamiltonian 可写成

$$
H_m=-\gamma B_0S_z+A S_z^2,
$$

**式（4.1）**

其中 $A$ 是带符号的各向异性系数。这里先用 $A$ 避免不同文献对
$K_{\mathrm{an}}$ 符号约定不一致所造成的混淆。

Holstein–Primakoff（HP）变换给出

$$
S_z=S-b^\dagger b.
$$

定义磁子数算符

$$
n_m=b^\dagger b.
$$

代入式 (4.1)：

$$
\begin{aligned}
H_m
&=-\gamma B_0(S-n_m)+A(S-n_m)^2\\
&=-\gamma B_0S+\gamma B_0n_m
  +A(S^2-2Sn_m+n_m^2)\\
&=\underbrace{(-\gamma B_0S+AS^2)}_{\text{常数}}
  +(\gamma B_0-2AS)n_m+An_m^2.
\end{aligned}
$$

忽略不影响动力学的常数项，得到

$$
\boxed{H_m=\omega_m n_m+K n_m^2,}
$$

**式（4.2）**

其中

$$
\boxed{\omega_m=\gamma B_0-2AS,\qquad K=A.}
$$

**式（4.3）**

这一步揭示了 Kerr 项的来源：

$$
S_z^2=(S-n_m)^2=S^2-2Sn_m+n_m^2.
$$

平方项中的 $n_m^2$ 就是磁子 Kerr
非线性；同时，展开还产生一个与磁子数成正比的线性项，它修正磁子频率。

## 4.2 与论文中 $K$ 的表达式对应

论文给出的 `[100]` 取向结果为

$$
\boxed{ K_{[100]}= \frac{\mu_0K_{\mathrm{an}}\gamma^2}{M^2V_m}>0. }
$$

**式（4.4）**

这里 $\mu_0$ 是真空磁导率，$K_{\mathrm{an}}$
是文中采用的第一阶磁晶各向异性常数，$\gamma$ 是旋磁比，$M$
是饱和磁化强度，$V_m$ 是 YIG 球体积。

不同文献可能把各向异性能量写成带正号或负号的形式，也可能把材料各向异性常数本身定义为负值。因此，推导时应先固定
Hamiltonian 中 $S_z^2$ 的实际系数，再由 HP 展开识别
$K$；不要在不同符号约定之间直接搬运正负号。

## 4.3 为什么 Kerr 系数与 YIG 体积成反比？

从式 (4.4) 直接得到

$$
K\propto\frac{1}{V_m}.
$$

在其他材料参数不变时，YIG 体积越小，单个集体磁子模式的有效 Kerr
系数越大。这是小尺寸磁体有利于增强磁子非线性的重要原因。

## 4.4 `[110]` 取向为什么使 Kerr 系数变号？

论文给出的结果是

$$
\boxed{ K_{[110]}= -\frac{13}{16} \frac{\mu_0K_{\mathrm{an}}\gamma^2}{M^2V_m} =-\frac{13}{16}K_{[100]}. }
$$

**式（4.5）**

因此，晶体取向改变会使有效 Kerr 系数反号。

**推导路径：**

1.  从晶体坐标系下的磁晶各向异性能量出发；
2.  将自旋量子化轴旋转到外磁场方向；
3.  将各晶轴方向的自旋分量写成旋转后的宏观自旋算符；
4.  使用完整 HP 变换展开到产生四阶磁子算符的阶数；
5.  在旋转波近似下保留守恒磁子数的项；
6.  从 $b^\dagger b^\dagger bb$ 或等价的 $(b^\dagger b)^2$ 项中读取有效
    Kerr 系数。

需要特别说明：仅从式 (4.1) 这个已经简化为单轴 $S_z^2$ 的
Hamiltonian，不能推出式 (4.5) 的
$-13/16$。这个数值来自晶体取向改变后更完整的各向异性能量展开。若没有把原文采用的晶体坐标、旋转矩阵和各向异性常数约定全部写出，就不应伪造中间代数步骤。

物理上可以可靠地得出：**晶体取向改变了磁化方向相对于晶格的关系，使不同自旋分量对四阶磁子项的贡献改变，最终使
Kerr 系数变号。**

------------------------------------------------------------------------

# 五、从 Hamiltonian 到平均场运动方程

这一节是后续数值模拟最重要的理论入口。

## 5.1 完整的驱动腔磁子 Hamiltonian

取 $\hbar=1$，在实验室坐标系中写为

$$
\begin{aligned}
H(t)={}&
\omega_c a^\dagger a+
\omega_m b^\dagger b+
g_m(a^\dagger b+ab^\dagger)\\
&+K(b^\dagger b)^2
+\Omega_d b^\dagger e^{-i\omega_dt}
+\Omega_d^*b e^{i\omega_dt}.
\end{aligned}
$$

**式（5.1）**

各项依次表示：

- 腔光子自由能；
- Kittel 磁子自由能；
- 光子–磁子相干耦合；
- 磁子 Kerr 非线性；
- 直接作用在磁子上的微波驱动。

这里把驱动振幅写成复数
$\Omega_d$，其相位可通过重新定义磁子算符吸收。若采用其他驱动 Hamiltonian
的相位约定，运动方程中驱动项的整体相位可能不同，但物理结果不变。

## 5.2 先处理 Kerr 算符的排序问题

令 $n=b^\dagger b$。由于玻色对易关系

$$
[b,b^\dagger]=1,
$$

有

$$
n^2=(b^\dagger b)^2 =b^\dagger b b^\dagger b =b^{\dagger 2}b^2+b^\dagger b.
$$

**式（5.2）**

所以

$$
K(b^\dagger b)^2 \neq Kb^{\dagger 2}b^2.
$$

两种写法相差一个线性项 $Kn$。如果把 Kerr
项改写为正规序形式，必须同步调整线性磁子频率。

这不是纯粹的排版差异，而是会影响频率参数定义的算符排序问题。

## 5.3 Kerr 项怎样进入 Heisenberg 方程？

Heisenberg 方程为

$$
\dot b=i[H,b].
$$

首先有

$$
[n,b]=-b.
$$

利用对易子的乘积法则：

$$
\begin{aligned}
[n^2,b]
&=n[n,b]+[n,b]n\\
&=-nb-bn\\
&=-(2n+1)b.
\end{aligned}
$$

因此

$$
\boxed{ i[K n^2,b]=-iK(2n+1)b. }
$$

**式（5.3）**

这就是磁子运动方程中出现 Kerr 非线性项的原因。

若使用正规序形式 $K b^{\dagger 2}b^2=K n(n-1)$，则

$$
i[K n(n-1),b]=-i2Knb.
$$

两种写法只相差一个线性频移。对于大占据数的经典平均场模型，这个差异通常可以吸收到重整化后的磁子频率中。

## 5.4 进入旋转坐标系

驱动频率为 $\omega_d$。定义相对于驱动频率旋转的算符

$$
a_{\mathrm{lab}}=\alpha e^{-i\omega_dt}, \qquad b_{\mathrm{lab}}=\beta e^{-i\omega_dt}.
$$

定义驱动失谐

$$
\Delta_c=\omega_c-\omega_d, \qquad \Delta_m=\omega_m-\omega_d.
$$

**式（5.4）**

旋转坐标系中，自由 Hamiltonian 的频率分别由 $\omega_c,\omega_m$ 变为
$\Delta_c,\Delta_m$，驱动项则变为时间无关项。

## 5.5 耗散项为什么是 $\kappa/2$ 和 $\gamma_m/2$？

腔光子和磁子都与环境耦合，因此其振幅会衰减。若 $\kappa$ 和 $\gamma_m$
表示能量衰减率（或相应的谱线宽度约定），则振幅方程中的衰减项为

$$
-\frac{\kappa}{2}a,\qquad -\frac{\gamma_m}{2}b.
$$

原因是：若振幅满足 $\dot a=-(\kappa/2)a$，则光子数 $n_a=|a|^2$ 满足
$\dot n_a=-\kappa n_a$。也就是说，振幅衰减率是能量衰减率的一半。

完整的量子 Langevin 方程还包含环境输入噪声，例如
$\sqrt{\kappa}\,a_{\mathrm{in}}$ 和
$\sqrt{\gamma_m}\,b_{\mathrm{in}}$（具体系数取决于端口与阻尼定义）。在本文关注的确定性平均场稳态中，先忽略这些噪声输入项。

## 5.6 得到平均场运动方程

对线性耦合项计算对易子：

$$
i[g_m(a^\dagger b+ab^\dagger),a]=-ig_mb,
$$

$$
i[g_m(a^\dagger b+ab^\dagger),b]=-ig_ma.
$$

再使用平均场近似

$$
\alpha=\langle a\rangle,\qquad \beta=\langle b\rangle,
$$

并在大磁子占据数下近似

$$
\langle b^\dagger b b\rangle \approx |\beta|^2\beta.
$$

由式 (5.3) 得到的 $-iK\beta$
线性项可以吸收到重整化的磁子失谐中，剩余主导非线性项为
$-i2K|\beta|^2\beta$。

最终得到

$$
\boxed{
\begin{aligned}
\dot\alpha={}&
-\left(\frac{\kappa}{2}+i\Delta_c\right)\alpha
-ig_m\beta,\\[2mm]
\dot\beta={}&
-\left(\frac{\gamma_m}{2}+i\Delta_m\right)\beta
-ig_m\alpha
-i2K|\beta|^2\beta
-i\Omega_d.
\end{aligned}
}
$$

**式（5.5）**

这里的 $\Delta_m$ 应理解为已经采用一致频率约定后的有效失谐；如果不把
Kerr 算符排序产生的线性频移吸收进去，就应在方程中显式保留该线性修正。

**重要：** 式 (5.5)
是经典平均场方程，不是完整量子算符方程。它适合描述大占据数下的相干稳态和经典双稳态；若要研究量子涨落、噪声诱导跃迁或量子关联，需要保留涨落算符和环境噪声。

------------------------------------------------------------------------

# 六、LP/UP 对角化与有效 Kerr 系数

## 6.1 把磁子算符写成极化激元算符

由式 (2.5)：

$$
b=up+vq.
$$

因此

$$
b^\dagger b =u^2p^\dagger p+v^2q^\dagger q +uv(p^\dagger q+q^\dagger p).
$$

**式（6.1）**

在 LP/UP 频率分离足够大、关注慢变有效动力学时，交叉振荡项
$p^\dagger q$、$q^\dagger p$ 在旋转波近似下可以忽略，于是

$$
b^\dagger b \approx u^2n_p+v^2n_q,
$$

**式（6.2）**

其中 $n_p=p^\dagger p$、$n_q=q^\dagger q$。

## 6.2 从裸磁子 Kerr 项得到有效 Kerr 项

将式 (6.2) 代入 $K(b^\dagger b)^2$：

$$
\begin{aligned}
H_K
&\approx K(u^2n_p+v^2n_q)^2\\
&=Ku^4n_p^2+Kv^4n_q^2
+2Ku^2v^2n_pn_q.
\end{aligned}
$$

**式（6.3）**

因此定义

$$
\boxed{K_p=u^4K,} \qquad \boxed{K_q=v^4K,} \qquad \boxed{K_{pq}=2u^2v^2K.}
$$

**式（6.4）**

三者分别表示 LP 自 Kerr、UP 自 Kerr 和 LP–UP 交叉 Kerr 系数。

这里的投影采用了旋转波近似和有效低频描述；算符平方时还可能产生线性频移项，它们应与前面讨论的频率重整化一起处理。

## 6.3 为什么磁子占比 50%，LP Kerr 系数却只有 $K/4$？

共振点上

$$
u^2=v^2=\frac12.
$$

而 LP 自 Kerr 系数是

$$
K_p=u^4K=(u^2)^2K.
$$

因此

$$
\boxed{K_p=\frac14K.}
$$

不是 $K/2$，因为 Kerr 项是磁子数的平方。LP 的磁子数权重为
$u^2$，而非线性系数又正比于这个权重的平方。

这也解释了为什么 A 点的 LP 非线性比 B 点弱：A 点磁子占比为 $1/2$，而 B
点 LP 更接近纯磁子态。

## 6.4 LP 和 UP 的非线性频移

在平均场近似下，式 (6.3) 给出的模式频移为

$$
\boxed{ \Delta_{\mathrm{LP}} =2K_p|P|^2+K_{pq}|Q|^2, }
$$

**式（6.5）**

$$
\boxed{ \Delta_{\mathrm{UP}} =2K_q|Q|^2+K_{pq}|P|^2. }
$$

**式（6.6）**

其中 $P=\langle p\rangle$、$Q=\langle q\rangle$。

注意：自 Kerr 项的频移是 $2K_p|P|^2$，而交叉 Kerr 项对 LP 的频移是
$K_{pq}|Q|^2$。这是因为对 Hamiltonian
中的占据数求导时，自相互作用项和交叉相互作用项的组合因子不同。

------------------------------------------------------------------------

# 七、双稳态方程的推导

## 7.1 LP 驱动近似

原始驱动直接作用在磁子上。由于

$$
b^\dagger=up^\dagger+vq^\dagger,
$$

驱动项转换到极化激元基底后同时包含 LP 和 UP：

$$
H_d\propto u\Omega_d p^\dagger e^{-i\omega_dt} +v\Omega_d q^\dagger e^{-i\omega_dt} +\mathrm{h.c.}
$$

**式（7.1）**

所以严格来说，UP 并不是完全没有被直接驱动。

但是当驱动频率接近 LP、远离 UP 时，

$$
|\omega_{\mathrm{LP}}-\omega_d| \ll |\omega_{\mathrm{UP}}-\omega_d|,
$$

LP 的响应远强于 UP，因而可以近似取

$$
|P|^2\gg |Q|^2.
$$

在这个近似下，LP 的自洽稳态方程可写为

$$
\dot P= -\left[ \frac{\gamma_{\mathrm{LP}}}{2} +i\left(\delta_{\mathrm{LP}}+2K_p|P|^2\right) \right]P -i\Omega_{\mathrm{LP}},
$$

**式（7.2）**

其中

$$
\delta_{\mathrm{LP}}=\omega_{\mathrm{LP}}-\omega_d.
$$

$\gamma_{\mathrm{LP}}$ 是 LP 的有效能量线宽，故振幅衰减项为
$\gamma_{\mathrm{LP}}/2$。

在理想的线性混合模式近似下，有效线宽可按模式权重加权：

$$
\gamma_{\mathrm{LP}} \approx u^2\gamma_m+v^2\kappa.
$$

**式（7.3）**

共振点 $u^2=v^2=1/2$ 时，

$$
\gamma_{\mathrm{LP}}\approx\frac{\gamma_m+\kappa}{2}.
$$

论文给出的 $\gamma_{\mathrm{LP}}/2\pi=10.65\ \mathrm{MHz}$
正对应这一结果。

## 7.2 求稳态振幅

稳态满足 $\dot P=0$，所以

$$
\left[ \frac{\gamma_{\mathrm{LP}}}{2} +i\left(\delta_{\mathrm{LP}}+2K_p|P|^2\right) \right]P =-i\Omega_{\mathrm{LP}}.
$$

两边取模平方：

$$
\left[ \left(\frac{\gamma_{\mathrm{LP}}}{2}\right)^2 +\left(\delta_{\mathrm{LP}}+2K_p|P|^2\right)^2 \right]|P|^2 =|\Omega_{\mathrm{LP}}|^2.
$$

**式（7.4）**

定义 LP 非线性频移

$$
\boxed{\Delta_{\mathrm{LP}}=2K_p|P|^2.}
$$

**式（7.5）**

将 $|P|^2=\Delta_{\mathrm{LP}}/(2K_p)$ 代入式 (7.4)，得到

$$
\left[ \left(\frac{\gamma_{\mathrm{LP}}}{2}\right)^2 +(\delta_{\mathrm{LP}}+\Delta_{\mathrm{LP}})^2 \right] \Delta_{\mathrm{LP}} =2K_p|\Omega_{\mathrm{LP}}|^2.
$$

**式（7.6）**

若驱动振幅平方正比于输入功率，即
$|\Omega_{\mathrm{LP}}|^2=\eta_dP_d$，便可写成论文的形式

$$
\boxed{ \left[ (\Delta_{\mathrm{LP}}+\delta_{\mathrm{LP}})^2 +\left(\frac{\gamma_{\mathrm{LP}}}{2}\right)^2 \right]\Delta_{\mathrm{LP}} =cP_d. }
$$

**式（7.7）**

其中 $c$ 汇总了有效 Kerr
系数、驱动耦合效率和功率归一化等因素。具体数值由实验拟合确定；不能在没有指定端口归一化和驱动场定义时，把
$c$ 简单等同于某一个单独的材料常数。

## 7.3 为什么它是三次方程？

展开式 (7.7)：

$$
\begin{aligned}
\Delta_{\mathrm{LP}}^3
&+2\delta_{\mathrm{LP}}\Delta_{\mathrm{LP}}^2\\
&+\left[
\delta_{\mathrm{LP}}^2+
\left(\frac{\gamma_{\mathrm{LP}}}{2}\right)^2
\right]\Delta_{\mathrm{LP}}
-cP_d=0.
\end{aligned}
$$

**式（7.8）**

这是关于 $\Delta_{\mathrm{LP}}$
的三次方程。对适当的驱动功率和失谐，它可以有三个实数解。

在标准单模耗散 Kerr
模型中，三个解通常对应两个稳定稳态和一个不稳定稳态。严格的稳定性仍应由动力学方程线性化判断，而不是只看三次方程的实根个数。

------------------------------------------------------------------------

# 八、折叠点、稳定性与滞回

## 8.1 双稳态出现的数学条件

为了研究曲线何时出现 S 形结构，令

$$
x=\Delta_{\mathrm{LP}},\qquad \Gamma=\frac{\gamma_{\mathrm{LP}}}{2}.
$$

定义

$$
F(x)=x[(x+\delta_{\mathrm{LP}})^2+\Gamma^2].
$$

**式（8.1）**

稳态方程为 $F(x)=cP_d$。折叠点是 $F(x)$ 对 $x$ 的斜率为零的位置：

$$
\frac{dF}{dx}=0.
$$

展开求导：

$$
3x^2+4\delta_{\mathrm{LP}}x +\delta_{\mathrm{LP}}^2+\Gamma^2=0.
$$

**式（8.2）**

这是关于 $x$ 的二次方程。要存在两个不同的实折叠点，判别式必须大于零：

$$
\begin{aligned}
D
&=(4\delta_{\mathrm{LP}})^2
-12(\delta_{\mathrm{LP}}^2+\Gamma^2)\\
&=4\delta_{\mathrm{LP}}^2-12\Gamma^2>0.
\end{aligned}
$$

因此

$$
|\delta_{\mathrm{LP}}|>\sqrt3\,\Gamma =\frac{\sqrt3}{2}\gamma_{\mathrm{LP}}.
$$

即

$$
\boxed{ |\delta_{\mathrm{LP}}|> \frac{\sqrt3}{2}\gamma_{\mathrm{LP}}. }
$$

**式（8.3）**

此外，还必须使物理频移的符号与 Kerr 系数一致。由
$\Delta_{\mathrm{LP}}=2K_p|P|^2$ 可知 $\Delta_{\mathrm{LP}}$ 与 $K_p$
同号。要使两个折叠点落在物理响应分支上，需要

$$
\boxed{K_p\delta_{\mathrm{LP}}<0.}
$$

**式（8.4）**

并且驱动功率要落在两个折叠点对应的临界功率之间。

## 8.2 折叠点的位置

由式 (8.2) 解得

$$
\boxed{ x_{\pm} = \frac{-2\delta_{\mathrm{LP}} \pm\sqrt{\delta_{\mathrm{LP}}^2-3\gamma_{\mathrm{LP}}^2/4}}{3}. }
$$

**式（8.5）**

把 $x_\pm$ 代回 $F(x)=cP_d$，即可得到两个折叠点对应的驱动功率。式 (8.3)
是出现两个不同折叠点的必要阈值条件；实际观察滞回还要求驱动功率进入对应区间，并且扫描足够接近准静态过程。

当判别式恰好为零时，两个折叠点合并，达到 cusp（尖点）临界条件：

$$
|\delta_{\mathrm{LP}}|=\frac{\sqrt3}{2}\gamma_{\mathrm{LP}}.
$$

此时

$$
x_c=-\frac{2\delta_{\mathrm{LP}}}{3}.
$$

## 8.3 正 Kerr 为什么需要负失谐？

记有效失谐为

$$
\delta_{\mathrm{eff}} =\delta_{\mathrm{LP}}+\Delta_{\mathrm{LP}}.
$$

**式（8.6）**

对于正 Kerr，$K_p>0$，所以随着 LP 占据数增加，

$$
\Delta_{\mathrm{LP}}=2K_p|P|^2>0,
$$

即 LP 发生蓝移。

要形成正反馈，起初驱动频率应高于未移频的 LP 共振频率，即

$$
\delta_{\mathrm{LP}}=\omega_{\mathrm{LP}}-\omega_d<0.
$$

随着占据数增加，LP 蓝移，$\delta_{\mathrm{eff}}$
从负值向零靠近，驱动更接近共振，因而更容易激发
LP。于是占据数进一步增加，频移也进一步增大。

正反馈链条为

$$
\text{占据数增加} \rightarrow \text{LP 蓝移} \rightarrow |\delta_{\mathrm{eff}}|\text{ 减小} \rightarrow \text{激发增强} \rightarrow \text{占据数继续增加}.
$$

对于负 Kerr，频移方向反过来。要让红移把共振频率拉向驱动频率，就需要

$$
K_p<0,\qquad \delta_{\mathrm{LP}}>0.
$$

这正是 `[110]` 取向下双稳态所需失谐符号反转的原因。

## 8.4 正反馈为什么不会使磁子数无限增长？

正反馈只在系统共振频率朝驱动频率靠近的区间内增强响应，并不意味着响应可以无限增长。

从式 (7.4) 可写出

$$
|P|^2= \frac{|\Omega_{\mathrm{LP}}|^2} {(\gamma_{\mathrm{LP}}/2)^2+ (\delta_{\mathrm{LP}}+2K_p|P|^2)^2}.
$$

**式（8.7）**

当正 Kerr、负失谐时，随着 $|P|^2$
增加，有效失谐先趋近于零，响应增强；当非线性频移继续增加并越过共振点后，有效失谐的绝对值又会增大，响应不再继续增强。与此同时，有限耗散持续带走能量。

因此，系统最终必须满足驱动、耗散和非线性频移之间的自洽关系。它可以出现多个稳态解，但不会因为“正反馈”就无限增长。

## 8.5 为什么反向扫描不会立即跳回另一条稳定分支？

在双稳态区间，两个稳定定点同时存在，中间还有一个不稳定定点。系统已经处于高响应稳定态时，小幅改变驱动功率通常只会使这个稳定定点连续移动。

只要该稳定定点仍然存在，系统就没有理由自动跳到另一个稳定定点。沿着当前稳定分支，直到到达折叠点、该稳定解与不稳定解合并并消失，系统才会被迫离开原分支并跳到另一稳定分支。

因此：

- 正向扫描沿一条稳定分支前进，在一个折叠点发生跳变；
- 反向扫描沿另一条稳定分支返回，在另一个折叠点发生跳变；
- 两个切换点不同，构成滞回。

## 8.6 大扰动能否在折叠点之前触发跳变？

**可以，但要区分局部稳定性和吸引域。**

一个稳定定点在局部意义上稳定，并不意味着任意初始状态都会回到它。双稳态系统通常存在两个吸引域，它们之间由不稳定定点对应的分界轨迹（separatrix）分隔。

如果系统处于高响应态，一个足够大的外部扰动可能把状态推过吸引域边界，使系统转而流向低响应稳定态。此时即使高响应定点尚未到达折叠点，也可能发生提前切换。

这属于动力学中的有限扰动触发，不是静态三次方程本身能够判定的。要定量研究，需要求解时间依赖运动方程并分析相空间中的吸引域。

另外，噪声也可能诱导系统在折叠点之前发生随机跃迁；这与确定性的大扰动触发是不同机制。原论文没有系统研究这些噪声诱导过程。

## 8.7 稳定性应如何严格判断？

对单 LP 模型

$$
\dot P= -\left[\Gamma+i(\delta+2K_p|P|^2)\right]P-i\Omega,
$$

在稳态 $P=P_0$ 附近令 $P=P_0+\delta P$，并把 $\delta P$ 与 $\delta P^*$
作为独立线性变量。定义 $n_0=|P_0|^2$，可得线性化矩阵

$$
\begin{aligned}
\frac{d}{dt}
\begin{pmatrix}
\delta P\\
\delta P^*
\end{pmatrix}
&=
\begin{pmatrix}
-\Gamma-i(\delta+4K_pn_0)&-i2K_pP_0^2\\
i2K_pP_0^{*2}&-\Gamma+i(\delta+4K_pn_0)
\end{pmatrix}
\begin{pmatrix}
\delta P\\
\delta P^*
\end{pmatrix}.
\end{aligned}
$$

**式（8.8）**

该矩阵的本征值可写为

$$
\lambda_{\pm} =-\Gamma \pm \sqrt{ 4K_p^2n_0^2-(\delta+4K_pn_0)^2 }.
$$

稳定性由该矩阵本征值的实部决定：所有本征值实部均为负时，稳态线性稳定。标准单模
Kerr 双稳态中，外侧两支为稳定分支，中间一支为不稳定分支。

对于完整的光子–磁子两模模型，需要对
$(\delta\alpha,\delta\alpha^*,\delta\beta,\delta\beta^*)$ 建立
$4\times4$
Jacobian，再检查全部本征值的实部。不能仅凭三次方程有三个实根，就在任意扩展模型中直接断言稳定性。

------------------------------------------------------------------------

# 九、为什么 UP 没有被主要驱动却仍然发生频移？

## 9.1 先澄清“没有直接驱动”

驱动直接作用在磁子上。转换到极化激元基底后，驱动同时包含 LP 和 UP 分量：

$$
\Omega_{\mathrm{LP}}=u\Omega_d,\qquad \Omega_{\mathrm{UP}}=v\Omega_d.
$$

所以 UP 并不是严格零驱动。实验选择驱动频率接近 LP、远离 UP，使 UP
的直接响应较弱，即 $|Q|^2\ll|P|^2$。

## 9.2 UP 的频移来自交叉 Kerr 项

当 $|P|^2\gg|Q|^2$ 时，式 (6.5) 和式 (6.6) 近似为

$$
\Delta_{\mathrm{LP}}\approx2K_p|P|^2,
$$

$$
\Delta_{\mathrm{UP}}\approx K_{pq}|P|^2.
$$

因此

$$
\frac{\Delta_{\mathrm{UP}}}{\Delta_{\mathrm{LP}}} \approx \frac{K_{pq}}{2K_p} = \frac{2u^2v^2K}{2u^4K}.
$$

最终得到

$$
\boxed{ \frac{\Delta_{\mathrm{UP}}}{\Delta_{\mathrm{LP}}} =\frac{v^2}{u^2} \equiv\xi. }
$$

**式（9.1）**

这意味着：即使 UP 自身占据数很小，LP 中的大占据数也可以通过交叉 Kerr
项改变 UP 的共振频率。

## 9.3 Fig. 4 的数值检验

论文给出的偏置点为

$$
\frac{\Delta_0}{2\pi}=149\ \mathrm{MHz}, \qquad \frac{g_m}{2\pi}=41\ \mathrm{MHz}.
$$

由式 (2.6)：

$$
u^2= \frac12\left( 1+\frac{149}{\sqrt{149^2+4(41)^2}} \right) \approx0.938,
$$

$$
v^2\approx0.062.
$$

因此

$$
\xi=\frac{v^2}{u^2}\approx0.066.
$$

理论值约为 $0.065$，实验拟合得到的比例约为
$0.060$–$0.063$，两者符合较好。

这就是 Fig. 4 的关键：驱动主要建立 LP 的磁子占据数，UP 则通过交叉 Kerr
相互作用继承 LP 的非线性频移。

------------------------------------------------------------------------

# 十、额外磁静力模式与小凹陷

补充材料讨论了 Fig. 4(c)、(d) 中 UP
曲线上的小凹陷。作者将其解释为腔光子与另一个磁静力（magnetostatic，MS）模式耦合后产生的额外极化激元响应。

作者用一个额外模式的有效 Kerr 双稳态方程拟合该结构，并取负的有效 Kerr
系数。其 UP 频移可写为

$$
\Delta_{\mathrm{UP}}^{(\mathrm{MS})} =\xi_{\mathrm{MS}}\Delta_{\mathrm{LP}}^{(\mathrm{MS})},
$$

补充材料给出的这一有效拟合中，额外模式的参数包括

$$
\gamma_{\mathrm{LP}}^{(\mathrm{MS})}=85\ \mathrm{MHz}, \qquad \xi_{\mathrm{MS}}=0.0032, \qquad c_{\mathrm{MS}}<0.
$$

相应的频移方程具有与主 LP 双稳态方程相同的结构：

$$
\left[ (\Delta_{\mathrm{LP}}^{(\mathrm{MS})} +\delta_{\mathrm{LP}}^{(\mathrm{MS})})^2 +\left(\frac{\gamma_{\mathrm{LP}}^{(\mathrm{MS})}}{2}\right)^2 \right] \Delta_{\mathrm{LP}}^{(\mathrm{MS})} =c_{\mathrm{MS}}P_d.
$$

并通过

$$
\Delta_{\mathrm{UP}}^{(\mathrm{MS})} =\xi_{\mathrm{MS}}\Delta_{\mathrm{LP}}^{(\mathrm{MS})}
$$

给出额外模式对 UP 的贡献。总的 UP 频移写为

$$
\boxed{ \Delta_{\mathrm{UP}}^{\mathrm{total}} = \Delta_{\mathrm{UP}}^{(\mathrm{Kittel})} + \Delta_{\mathrm{UP}}^{(\mathrm{MS})}. }
$$

**式（10.1）**

这里需要区分三个层次：

1.  **实验观察：** UP 曲线中确实存在小凹陷；
2.  **作者解释：** 额外的磁静力模式具有负 Kerr 系数，并与腔光子耦合；
3.  **解释的边界：**
    这是由有效模型和拟合支持的归因，不等于该模式的微观身份已被唯一确定。

进一步推论：如果额外模式的 Kerr
系数为正，其贡献倾向于向上，而非向下。但能否在实验曲线上分辨出来，还取决于频移大小、线宽、背景响应和测量分辨率。

------------------------------------------------------------------------

# 十一、实验参数与符号表

## 11.1 主要实验参数

| 参数                        | 含义                      | 论文给出的值或说明                     |
|-----------------------------|---------------------------|----------------------------------------|
| $g_m/2\pi$                  | 光子–磁子耦合强度         | $41\ \mathrm{MHz}$                     |
| $\kappa/2\pi$               | 腔光子线宽                | $3.8\ \mathrm{MHz}$                    |
| $\gamma_m/2\pi$             | Kittel 模式线宽           | $17.5\ \mathrm{MHz}$                   |
| $\gamma_{\mathrm{LP}}/2\pi$ | LP 有效线宽               | $10.65\ \mathrm{MHz}$                  |
| $\Delta_0/2\pi$             | 裸腔–磁子失谐（远失谐点） | $149\ \mathrm{MHz}$                    |
| $u^2$                       | LP 磁子占比（远失谐点）   | 约 $0.938$                             |
| $v^2$                       | LP 光子占比（远失谐点）   | 约 $0.062$                             |
| $\xi$                       | UP/LP 频移比              | 理论约 $0.065$，实验约 $0.060$–$0.063$ |

注意：频率表中给出的通常是 $\omega/2\pi$，单位为 Hz；Hamiltonian
和运动方程中使用的是角频率 $\omega$，单位为
rad/s。所有公式必须统一单位，不能把 MHz 数值直接与 rad/s 数值混用。

## 11.2 符号表：最容易混淆的量

| 符号                                                 | 物理含义              | 说明                                  |
|------------------------------------------------------|-----------------------|---------------------------------------|
| $\omega_c$                                           | 裸腔光子频率          | 未考虑耦合导致的模式混合              |
| $\omega_m$                                           | 裸 Kittel 磁子频率    | 可包含静态各向异性修正                |
| $\omega_d$                                           | 驱动角频率            | 外部微波频率                          |
| $\Delta_0=\omega_c-\omega_m$                         | 裸腔–磁子失谐         | 控制 LP/UP 的混合成分                 |
| $\Delta_c=\omega_c-\omega_d$                         | 腔相对驱动失谐        | 旋转坐标系中的腔失谐                  |
| $\Delta_m=\omega_m-\omega_d$                         | 磁子相对驱动失谐      | 旋转坐标系中的磁子失谐                |
| $\delta_{\mathrm{LP}}=\omega_{\mathrm{LP}}-\omega_d$ | LP 相对驱动失谐       | 决定 Kerr 双稳态所需的失谐符号        |
| $\Delta_{\mathrm{LP}}$                               | LP 非线性频移         | $2K_p|P|^2$，不是裸模式失谐           |
| $\Delta_{\mathrm{UP}}$                               | UP 非线性频移         | 包含 UP 自 Kerr 与 LP–UP 交叉 Kerr    |
| $g_m$                                                | 光子–磁子耦合强度     | 反交叉劈裂的一半                      |
| $K$                                                  | 裸磁子 Kerr 系数      | 由磁晶各向异性产生                    |
| $K_p,K_q$                                            | LP、UP 自 Kerr 系数   | $u^4K$、$v^4K$                        |
| $K_{pq}$                                             | LP–UP 交叉 Kerr 系数  | $2u^2v^2K$                            |
| $\kappa$                                             | 腔光子能量衰减率/线宽 | 振幅方程中为 $\kappa/2$               |
| $\gamma_m$                                           | 磁子能量衰减率/线宽   | 振幅方程中为 $\gamma_m/2$             |
| $\gamma_{\mathrm{LP}}$                               | LP 有效线宽           | 振幅方程中为 $\gamma_{\mathrm{LP}}/2$ |
| $\Omega_d$                                           | 磁子驱动振幅          | 振幅归一化依赖具体驱动定义            |
| $P_d$                                                | 驱动功率              | 图中可能用 mW 或 dBm                  |
| $P,Q$                                                | LP、UP 复振幅         | 不是功率                              |
| $u^2,v^2$                                            | 模式成分权重          | 分别决定 LP/UP 的磁子和光子占比       |
| $\xi$                                                | UP/LP 频移比例        | 远失谐且 LP 主导时为 $v^2/u^2$        |
| $c$                                                  | 有效驱动系数          | 汇总 Kerr、驱动耦合和功率归一化       |

**三个最重要的区别：**

- $\Delta_0$：腔光子与磁子的裸模式失谐；
- $\delta_{\mathrm{LP}}$：LP 与外部驱动的失谐；
- $\Delta_{\mathrm{LP}}$：Kerr 非线性引起的 LP 频率移动。

它们不是同一个量，也不能互换。

------------------------------------------------------------------------

# 十二、模型近似、适用范围与局限

## 12.1 本文模型采用的主要近似

1.  **宏观自旋近似：** 将 YIG 球的集体自旋作为一个宏观自旋自由度；
2.  **HP 稀磁子近似：** 磁子数远小于总自旋数，即
    $\langle b^\dagger b\rangle\ll 2S$；
3.  **旋转波近似：**
    保留光子–磁子之间近共振的能量交换项，忽略快速振荡的反旋项；
4.  **平均场近似：** 用复振幅 $\alpha,\beta$
    描述算符的期望值，忽略高阶涨落关联；
5.  **LP 主导近似：** 驱动频率接近 LP、远离 UP 时，取 $|P|^2\gg|Q|^2$；
6.  **单模有效近似：** 主要讨论 Kittel
    模式，额外磁静力模式作为小修正处理。

## 12.2 这些近似意味着什么？

平均场方程可以描述大占据数下的经典非线性响应、稳态分支和滞回，但它不能自动给出：

- 量子涨落大小；
- 噪声诱导的随机跃迁率；
- 两个稳定态之间的量子相干；
- 多个磁静力模式共同作用时的完整动力学；
- 强扰动下吸引域边界的精确位置。

因此，论文中观测到的双稳态和滞回是实验结果；对噪声诱导切换、混沌或更复杂的多模动力学，则需要额外模型和数值分析。

------------------------------------------------------------------------

# 十三、对后续数值工作的直接启示

我们的计算不应一开始就把所有复杂机制都放进去。建议按以下顺序推进。

## 13.1 第一层：线性模型

从

$$
H_0= \omega_ca^\dagger a+ \omega_mb^\dagger b+ g_m(a^\dagger b+ab^\dagger)
$$

出发，计算 LP/UP 本征频率和混合权重，复现反交叉。

需要验证：

- 共振点的劈裂是否为 $2g_m$；
- 共振点的模式成分是否为 50:50；
- 远离共振时 LP/UP 是否逐渐接近裸磁子/光子模式。

## 13.2 第二层：单模 Kerr 稳态模型

使用 LP 方程

$$
\dot P= -\left[ \frac{\gamma_{\mathrm{LP}}}{2} +i(\delta_{\mathrm{LP}}+2K_p|P|^2) \right]P-i\Omega_{\mathrm{LP}}.
$$

先求稳态三次方程，绘制 $\Delta_{\mathrm{LP}}$ 对 $P_d$ 的响应曲线。

需要验证：

- 正 Kerr、负失谐是否出现双稳态；
- 负 Kerr、正失谐是否出现双稳态；
- 失谐绝对值低于阈值时，S 形曲线是否消失；
- 两个折叠点是否符合式 (8.5)。

## 13.3 第三层：时间演化与滞回

对时间依赖的平均场方程进行数值积分，逐渐扫描驱动功率或失谐，比较正向和反向扫描。

这一步与只求解三次方程不同：静态方程给出可能的稳态，而时间积分才能展示系统如何沿稳定分支演化以及何时发生跳变。

## 13.4 第四层：恢复完整光子–磁子模型

最后回到式 (5.5)，同时求解 $\alpha$ 和 $\beta$，并与 LP/UP
基底下的有效模型比较。

这能检查 LP 单模近似在什么失谐和驱动条件下成立，也能研究 UP
的小幅直接驱动及交叉 Kerr 作用。

## 13.5 第五层：额外模式

只有在前四层模型能够稳定复现主要实验结果后，再引入额外磁静力模式。否则参数数量会迅速增加，难以判断某个特征究竟来自
Kittel 模式、额外模式还是数值误差。

------------------------------------------------------------------------

# 十四、阅读后应当真正掌握的结论

1.  **Kerr 非线性有微观来源。** 它来自磁晶各向异性能量中的自旋平方项，经
    HP 变换后产生磁子数平方项。
2.  **极化激元非线性由磁子成分控制。** LP 磁子占比为 $u^2$ 时，其自 Kerr
    系数按 $u^4$ 缩放；共振点因此为裸磁子 Kerr 系数的 $1/4$。
3.  **双稳态来自非线性自洽。**
    占据数改变共振频率，而共振频率又改变驱动效率，稳态方程因而可能具有三个实解。
4.  **双稳态需要正确的失谐符号。** 在本文约定下，正 Kerr 对应负 LP–drive
    失谐，负 Kerr 对应正失谐。
5.  **滞回是动力学路径依赖。**
    系统沿当前稳定分支演化，直到该分支在折叠点消失；足够大的扰动或噪声则可能在折叠点前触发跃迁。
6.  **UP 可以继承 LP 的非线性。** LP 的大占据数通过交叉 Kerr 项引起 UP
    频移，远失谐下两者频移比约为 $v^2/u^2$。
7.  **实验解释要区分证据层级。**
    主要双稳态是实验直接观察；额外小凹陷的磁静力模式解释是由有效模型拟合支持的归因。

------------------------------------------------------------------------

# 十五、参考文献与补充阅读

**1.** Y.-P. Wang, G.-Q. Zhang, D. Zhang, T.-F. Li, C.-M. Hu, and J. Q.
You, “Bistability of Cavity Magnon Polaritons,” *Physical Review
Letters* **120**, 057202 (2018).  
DOI:
[10.1103/PhysRevLett.120.057202](https://doi.org/10.1103/PhysRevLett.120.057202)  
arXiv: [1707.06509](https://arxiv.org/abs/1707.06509)

**2.** Y.-P. Wang et al., “Magnon Kerr effect in a strongly coupled
cavity-magnon system,” *Physical Review B* **94**, 224410 (2016).  
DOI:
[10.1103/PhysRevB.94.224410](https://doi.org/10.1103/PhysRevB.94.224410)  
arXiv: [1609.07891](https://arxiv.org/abs/1609.07891)

**3.** T. Holstein and H. Primakoff, “Field Dependence of the Intrinsic
Domain Magnetization of a Ferromagnet,” *Physical Review* **58**, 1098
(1940).

------------------------------------------------------------------------

**下一阶段：** 阅读 Wang et al. (2016), *Physical Review B* **94**,
224410，进一步追踪磁子 Kerr
非线性的微观来源、驱动功率与磁子频移的关系，以及 Kittel
模式和非均匀磁静力模式之间的差异。
