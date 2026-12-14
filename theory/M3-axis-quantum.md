# 正则轴上的量子场与一个可完整计算的应力张量

共同背景固定为[第五轮正则轴](M4-axis.md)的 $\ell=1$。本轮保留最小耦合自由标量的轴上检验，并增加一个**无质量、共形耦合**自由实标量对照。第二个探针允许求出完整的一圈重整化应力。它改变了探针的曲率耦合，几何和支撑几何的双标量源均保持本轮规定值。

主结果是在下述选态和重整化约定下，共形探针应力在整个径向范围有限。轴心处两个横向压力相等。最小耦合场的应力具体数值仍未完成。两者均不能沿用第五轮的自由圆覆盖压差，因为轴心的圆作用有固定点。

## 1. 保留原最小耦合探针

欧氏度量为
$$
 g_E=d\rho^2+\tanh^2\rho\,d\xi^2+\cosh^2\rho\,d\Omega_2^2 .
$$
令 $r=\tanh\rho$，$\xi$ 周期为 $2\pi$。第五轮的径向本征函数经归一化为
$$
 \widehat R_{nj}(r)=N_{nj}\,r^{a}(1-r^2)^{(1+\nu)/2}
 P_n^{(a,\nu)}(1-2r^2),\quad
 a=|j|,\quad \nu=\sqrt{1+m^2+j^2},
$$
$$
 N_{nj}^2=
 \frac{2(2n+a+\nu+1)n!\,\Gamma(n+a+\nu+1)}
 {\Gamma(n+a+1)\Gamma(n+\nu+1)}.
$$
归一化条件为 $\int_0^\infty r\,\widehat R_{nj}\widehat R_{n'j}\,d\rho=\delta_{nn'}$。轴端取正则支、外端取快支。相应的切片质量平方为 $\Lambda_{nj}=(1+a+\nu+2n)^2>0$。

以 $\mathcal G_\Lambda$ 表示单位二球上 $(-\Delta_{S^2}+\Lambda)^{-1}$ 的核，则
$$
 G_E(x,x')=\frac1{2\pi}\sum_{j\in\mathbb Z,n\ge0}
 e^{ij(\xi-\xi')}\widehat R_{nj}(r)\widehat R_{nj}(r')
 \mathcal G_{\Lambda_{nj}}(\Omega,\Omega').
$$
这是核或分布意义的表达。在求点值或导数之前必须作局域减除，不能直接把双和的截断值称为真空应力。

### 1.1 在轴上还剩哪些模式？

轴心的场值只来自 $j=0$，每个径向阶数的权重为
$$
 W_{0n}=\frac{2n+\sqrt{1+m^2}+1}{\pi}.
$$
取轴心附近正则坐标 $p+iq=\sinh\rho\,e^{i\xi}$。每个 Cartesian 一阶导数只收到 $j=\pm1$ 的贡献，两个横向方向的权重都为
$$
 W_{1n}=\frac{2(2n+\sqrt{2+m^2}+2)(n+1)(n+\sqrt{2+m^2}+1)}{\pi}.
$$
原因是 $j=\pm1$ 的径向函数首项为 $N_{n1}(n+1)r$，而 $r e^{\pm i\xi}=p\pm iq+O(|p+iq|^3)$。高阶 $|j|\ge2$ 模在轴上的一阶导数为零。两个权重序列各乘相应的 $\mathcal G_\Lambda$，不能彼此直接作数值大小比较。

任何对 $j=\pm1$ 对称的平滑谱调节在轴上均给出相同的两个横向梯度方差。协变局域减除保留此相等性。零半径没有删除局部横向导数。

### 1.2 局域正则性与谱隙

$g_E$ 在轴的正则坐标中光滑。径向体积权 $w=\sinh\rho\cosh\rho$ 满足 $w'\ge2w$。对光滑紧支函数，分部积分和 Cauchy 不等式给出
$$
 \int w|f'|^2d\rho\ge\int w|f|^2d\rho .
$$
加上非负的角动量项和质量项，欧氏 Friedrichs 算子有 $-\Delta_{g_E}+m^2\ge1+m^2$。因而无零模红外障碍，正则逆核的奇异部分由光滑四维局域几何控制。欧氏赤道反射延拓给出的局域 Hadamard 态，减除后应力在轴附近光滑。相关的解析 Wick 延拓框架见 [Wrochna (2020)](https://arxiv.org/abs/1808.03859)。

这说明选定正则态时不存在由坐标圆周归零强制产生的 $r^{-4}$ 轴心奇异项。它没有给出最小耦合场的完整应力数值或符号，也没有涵盖奇异选态。

## 2. 一个精确的共形乘积

令
$$
 \beta=\arcsin(\tanh\rho),\quad \theta=2\beta,\quad
 h=\operatorname{sech}^2\rho=\cos^2(\theta/2),\quad
 \Omega=h^{-1/2}.
$$
直接代入得
$$
 \boxed{g=\Omega^2\bar g,\qquad
 \bar g=g_{\mathrm{dS}_2(1)}+
 \frac14(d\theta^2+\sin^2\theta\,d\xi^2).}
$$
欧氏化后 $\bar g_E$ 是 $S^2(1)\times S^2(1/2)$。$\theta=0$ 为原轴心，$\theta=\pi$ 是原无穷远被共形映射到的南极。

增加无质量共形耦合场，洛伦兹方程为 $(\Box-R/6)\Phi=0$。其欧氏算子满足
$$
 P_g=-\Delta_g+R_g/6,\qquad
 P_g(\Omega^{-1}\bar\Phi)=\Omega^{-3}P_{\bar g}\bar\Phi.
$$
在乘积空间 $R_{\bar g}=10$，完整欧氏谱为
$$
 \lambda_{ln}=l(l+1)+4n(n+1)+\frac53,\qquad
 d_{ln}=(2l+1)(2n+1).
$$
所有本征值严格为正。由完整紧积空间的逆核定义态，再经赤道解析延拓、最后乘上两端的 $\Omega^{-1}$，得到
$$
 G_g(x,x')=\sqrt{h(x)h(x')}\,G_{\bar g}(x,x').
$$

### 2.1 原无穷远边界的选择

南极处要求 $\bar\Phi$ 在局部 Cartesian 坐标中光滑。固定圆周谐波 $j$，它的径向首项为 $(\pi-\theta)^{|j|}$，故原场
$$
 \Phi=O(e^{-(1+|j|)\rho}) .
$$
$j=0$ 选择 $e^{-\rho}$ 支，排除 $\rho e^{-\rho}$ 对数支。非零谐波选择快支。此处共形场的渐近有效质量是 $R_\infty/6=-1$，与第 1 节的最小耦合场不同。两种场不能共用同一径向谱表。所选边界的通量为零，径向内积变为乘积球的光滑内积。没有在南极人为另添边界应力。

局域共形应力变换仅在 $\theta<\pi$ 使用。可先令 Weyl 因子在远离待测点的南极邻域平滑截断，再对该点附近的紧支度量变分。局域异常项不受截断影响。最后取径向极限。不能以非紧原空间拥有一个普通的有限全局行列式为前提。

## 3. 明确重整化约定

使用 zeta 行列式处方
$$
 W_{\bar g}=-\tfrac12\zeta'_{\bar g}(0)-\log\mu\,\zeta_{\bar g}(0),
$$
以外部曲率长度为单位。表中主值为 $\mu=1$。未另加有限的 $R^2$ 或 Weyl 平方反项，低阶引力耦合保持经典约定。应力采用
$$
 \langle T_{ab}\rangle=\frac2{\sqrt g}\frac{\delta W}{\delta g^{ab}}.
$$
因此 Weyl 变分为 $\delta_\sigma W=-\int\sqrt g\,\langle T^a{}_a\rangle\delta\sigma$。这一符号与 [Vassilevich 的热核综述，第 2、4、7 节](https://arxiv.org/abs/hep-th/0306138)相同。该处方的共形异常为
$$
 \mathcal A=\frac{R_{abcd}R^{abcd}-R_{ab}R^{ab}+\Box R}{2880\pi^2}.
$$
有限 $R^2$ 反项可以改变 $\Box R$ 的系数。应力的具体有限数值须连同上述处方引用。轴心正则性和两个横向压力相等不依赖这些光滑局域反项的有限选择。

### 3.1 乘积空间的两个常数

为作度量变分，暂把乘积球半径记为 $a,b$，计算完取 $a=1,b=1/2$。这仅是求应力的试探度量。定义
$$
 H(x)=\sum_{l\ge0}(2l+1)e^{-x[l(l+1)+1/3]},\qquad
 K(t)=H(t/a^2)H(t/b^2).
$$
$K$ 是完整的热迹。短时展开
$$
 K(t)=A_0t^{-2}+A_2+O(t),\quad
 A_0=a^2b^2,\quad
 A_2=\frac{b^2/a^2+a^2/b^2}{90}.
$$
$t^{-1}$ 项严格消失。Mellin 延拓直接给出
$$
 \zeta(0)=A_2,\quad
 \zeta'(0)=
 \int_0^1\frac{K(t)-A_0t^{-2}-A_2}{t}dt+
 \int_1^\infty\frac{K(t)}t\,dt-\frac{A_0}2+\gamma_E A_2 .
$$
对 $\log a,\log b$ 求导可在减除后的积分内进行。乘积空间的 mixed 应力在两个球面各向同性，解析延拓后记为 $\bar A,\bar B$。体积 $V=16\pi^2a^2b^2$，则
$$
 \bar A=\frac{\partial_{\log a}\zeta'(0)}{4V}
        +\frac{\log\mu}{2V}\partial_{\log a}\zeta(0),\qquad
 \bar B=\frac{\partial_{\log b}\zeta'(0)}{4V}
        +\frac{\log\mu}{2V}\partial_{\log b}\zeta(0).
$$
在所选半径和 $\mu=1$ 上，数值积分得
$$
 \bar A\simeq0.000377166787141,\qquad
 \bar B\simeq0.000220909644081.
$$
独立的共同尺度恒等式为
$$
 2(\bar A+\bar B)=\frac{34}{2880\pi^2}.
$$
这是异常，不是要求为零的经典迹。改变 $\mu$ 分别给 $\bar A$ 加、$\bar B$ 减 $\log\mu/(96\pi^2)$。

数值积分在短时小区间使用 Euler–Maclaurin 展开，从 $t^1$ 起保留至 $t^{13}$，其余区间直接求快速收敛的谱和。四个切换点给出的常数一致到约 $10^{-13}$。这属于数值交叉检验，尚无含所有舍入与展开余项的区间证书。

## 4. 共形异常不能遗漏

原背景的完整应力由乘积应力与局域共形项共同组成。令 $\sigma=\log\Omega$、$g_s=e^{2s\sigma}\bar g$。有效作用量的局域差为
$$
 W_g-W_{\bar g}=-\int_0^1 ds\int\sqrt{g_s}\,\sigma\,\mathcal A[g_s].
$$
此式用紧支变分理解。共形变换的作用量和应力关系亦可参见 [Brown 与 Ottewill (1985)](https://doi.org/10.1103/PhysRevD.31.2514)。

下面给出本背景的变分过程，避免仅凭迹和守恒猜测完整应力。取 $x=\cos\theta$，用一般试探乘积度量
$$
 \bar g=e^{2a(x)}\gamma_{\mathrm{dS}_2}+e^{2c(x)}dx^2+e^{2b(x)}d\xi^2.
$$
本段的 $a,b,c$ 是函数，与上一节常半径不同。令
$$
 a_s=a+s\sigma,\quad b_s=b+s\sigma,\quad c_s=c+s\sigma,\quad
 \sigma=\tfrac12\log\frac2{1+x}.
$$
把 $e^{-2s\sigma}$ 从截面曲率中提取，定义
$$
 \begin{aligned}
 P_s&=e^{-2c}[a_s''+(a_s')^2-a_s'c_s'],&
 Q_s&=e^{-2a}-e^{-2c}(a_s')^2,\\
 M_s&=e^{-2c}a_s'b_s',&
 N_s&=e^{-2c}[b_s''+(b_s')^2-b_s'c_s'].
 \end{aligned}
$$
对应
$$
 \widetilde R_s=-4P_s+2Q_s-4M_s-2N_s,
$$
$$
 \widetilde I_s=4(2P_s^2+Q_s^2+2M_s^2+N_s^2)
 -2(-P_s+Q_s-M_s)^2-(-2P_s-N_s)^2-(-N_s-2M_s)^2.
$$
对 $\sigma\Box R$ 分部积分两次，去掉变分支集外的边界项。共形差的径向积分密度，除去公共 $-1/(2880\pi^2)$，就是
$$
 F=e^{2a+b+c}\int_0^1
 \left\{\sigma\widetilde I_s+
 e^{-2c}\widetilde R_s
 [\sigma''+\sigma'(2a'+b'-c'+2s\sigma')]\right\}ds .
$$
积分内是 $s$ 的有限阶多项式。对 $a,b,c$ 作 Euler 变分后，才代入
$$
 a=0,\quad b=\tfrac12\log[(1-x^2)/4],\quad
 c=-\tfrac12\log[4(1-x^2)].
$$
分别除以原度量体积权 $(1+x)^{-2}$，并给二维切片变分除以 2，得到下节各局域项。测试还直接对上述 $F$ 作三种紧支有限变分，和完整应力减去乘积部分比较。仅靠迹和守恒无法进行这项检查。

## 5. 完整应力及其轴心极限

按 $(\tau,\phi,\rho,\xi)$ 排列 mixed 分量，
$$
 \langle T^\mu{}_\nu\rangle=\operatorname{diag}(A,A,B,C).
$$
因此能量密度为 $-A$，方位、径向、圆周压力分别为 $A,B,C$。用 $h=\operatorname{sech}^2\rho=1-r^2$，
$$
 \boxed{\begin{aligned}
 A={}&h^2\bar A+
  \frac{2+4h+10h^2-15h^2\log h}{2880\pi^2},\\
 B={}&h^2\bar B+
  \frac{2+4h-30h^2+15h^2\log h}{2880\pi^2},\\
 C={}&h^2\bar B+
  \frac{-6-12h-6h^2+15h^2\log h}{2880\pi^2}.
 \end{aligned}}
$$
取 $h^2\log h=0$ 定义 $h=0$ 极限。所有分量在 $0\le r\le1$ 上有限，轴附近按 $r^2$ 光滑。

| $r$ | 能量密度 $-A$ | 方位压 $A$ | 径向压 $B$ | 圆周压 $C$ |
|---:|---:|---:|---:|---:|
| 0 | −0.000940062252 | 0.000940062252 | −0.000623433553 | −0.000623433553 |
| 0.1 | −0.000929346546 | 0.000929346546 | −0.000613432021 | −0.000624605496 |
| 0.5 | −0.000671349463 | 0.000671349463 | −0.000378907678 | −0.000607583961 |
| 0.9 | −0.000155053266 | 0.000155053266 | 0.000035335570 | −0.000322581511 |
| $1^-$ | −0.000070361933 | 0.000070361933 | 0.000070361933 | −0.000211085799 |

单位为 $L_{\rm ext}^{-4}$，$\hbar=c=1$，$\mu L_{\rm ext}=1$。一个直接可复核、无须知道 $\bar A,\bar B$ 的关系是
$$
 B-C=\frac{(1-h)(1+3h)}{360\pi^2}.
$$
在轴上这个差为零。远处的应力恰为周期 $2\pi$ 的平直无质量标量 Casimir 分量结构；这一吻合用来检查符号和系数，未将平直公式用于轴心。

另外，
$$
 2A+B+C=\frac{h^2}{160\pi^2},\qquad
 (1-r^2)\frac{dB}{dr}+2r(B-A)+\frac{1-r^2}{r}(B-C)=0 .
$$
从原几何直接计算
$$
 R=-6+4h,\quad R_{\mu\nu}R^{\mu\nu}=12-16h+6h^2,\quad
 R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma}=12-16h+40h^2,\quad
 \Box R=-16h^2,
$$
可核对第一式恰是该处方的四维 trace anomaly。第二式是径向应力守恒。两项都允许 $\mu$ 改变。

### 5.1 哪些物理解读可以保留

在这个明确选态的共形标量对照中，轴心没有第五轮自由圆商的应力发散。其局域有限性也与原最小耦合场的正则性一致。一个场的应力数值约为外部曲率长度负四次方的千分之一，但能量密度的符号、有限值及与经典源的精确比较都依赖引力有限反项的约定。改变 $\mu$ 的表列对照展示了这一点。

若引力中的无量纲系数为 $g_N=G_N/L_{\rm ext}^2$，本例在轴心的特定源项量级可读为 $8\pi g_N|A(0)|\simeq0.0236 g_N$。这仅是固定背景上的一圈探针估计。没有求解含此源的 Einstein 方程，没有加入支撑轴的两标量场自身的量子涨落，也未检验半经典稳定性。

### 5.2 与材料样品共同下落的观察者

取材料路线同一条中心测地线，$r_i=0.9$、零圆周动量、初始静止。静态标架与随体标架之间的 Lorentz 因子为
$$
 \Gamma^2=\frac{h}{1-r_i^2}.
$$
因此测得的能量密度和径向压力为
$$
 E_U=-A+(\Gamma^2-1)(B-A),\qquad
 P_U=B+(\Gamma^2-1)(B-A).
$$
径向能流的绝对值为 $\Gamma\sqrt{\Gamma^2-1}|B-A|$，另两压力仍为 $A,C$。此处只列能流大小，避免把径向极坐标穿轴时的符号转换误作物理跳变。

轴心 $\Gamma=1/\sqrt{0.19}$，在上述 $\mu=1$ 处方下，
$$
 E_U\simeq-0.00760549173527,\qquad
 P_U\simeq-0.00728886303639 .
$$
完整应力在穿轴前后连续。相对运动放大了观测者测到的负能量大小，但对本次固定释放点没有产生无穷大。释放点趋向外端导致的无界初始能量不属于这次固定初态实验。对应轴心 $8\pi g_N|E_U|\simeq0.1912g_N$，仍只是所选观测者与处方下的探针量级。不能据此保证材料安全或半经典几何稳定。

## 6. 数据与复核

[求解器](../solver/axis_quantum.py) · [独立测试](../validation/test_axis_quantum.py) · [表格审计](../validation/audit_axis_quantum.py)

- [12 组原最小耦合轴权重](../results/axis_quantum_modes.csv)给出 $m=0,1$ 及六个径向阶数。数值积分独立检验径向正交归一和 $j=\pm1$ 梯度极限。
- [48 组共形应力](../results/axis_quantum_stress.csv)覆盖轴心、近轴点、外区和无穷远极限，分别取 $\mu=1/2,1,2$。
- [四组乘积常数](../results/axis_quantum_constants.csv)检查热积分的切换点敏感性。对两球半径作有限差分，独立核对行列式导数。
- [15 组受调节两点值](../results/axis_quantum_green.csv)验证完整双球谱。cutoff 是乘积空间的热谱调节参数。表中对角值没有做重整化，仍会随 cutoff 归零而发散。这种通常的四维短距奇异与轴心奇异是不同的问题。
- [61 帧共同落体应力](../results/axis_quantum_fall.csv)包括测得能量密度、三个压力和能流大小。独立验证 boost 前后的迹及二次收缩不变。

~~~bash
python -m experiments.axis_quantum --output reproduced
python -m validation.audit_axis_quantum reproduced
python -m unittest validation.test_axis_quantum -v
~~~

本轮完整应力公式来自该几何上的专门计算。所用共形变换、热核减除及异常作用量方法均有既有文献。尚无独立同行评议或首创性判断。
