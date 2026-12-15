# 第十一轮：维数淬灭的态转移、真空权重与不能自动冷却的边界

## 已得到的结论

在已经选定的 null-tachyon 背景上，固定世界面时钟
\(X^+=\alpha'p^+\tau\)、\(\gamma=\beta\alpha'p^+>0\)，把一个实横向场
\(Y\) 的自由二次子系统严格量子化。对圆周长度 \(2\pi\) 的每个非零模式，
得到精确的 Bogoliubov 变换；无需拟合或渐近粒子数猜测：

\[
N_n=|B_n|^2=\frac1{e^{2\pi |n|/\gamma}-1},\qquad n\ne0.
\]

指定非零模的早期 in 真空后，所有非零模均落在晚期 out 真空中的权重为

\[
\boxed{P_\perp(\gamma)=\prod_{n=1}^{\infty}
 (1-e^{-2\pi n/\gamma})\in(0,1)}.
\tag{1}
\]

实场每个正整数 \(n\) 有 cos/sin 两个实振子；漏掉这项计数会把整个乘积
错误开平方。零模没有质量为零的普通振子真空，必须另行准备。有限初始
\(M_i>0\) 的瞬时基态给出精确 Hankel 公式，其真空权重在
\(M_i/\gamma\to0\) 时趋于零。

这把原来的状态门槛变成一个可计算的条件：**晚期轻子空间的存在，并不让任意
早期态自动进入它。** 以下概率是指定辅助 Fock 系统中的投影权重。本文没有把
它们称为经过 GSO、BRST、Virasoro 约束和物理内积处理后的弦穿越概率。

## 1. 文献输入与本轮推导的范围

Hellerman–Swanson 的
[0710.1628，§4.1–4.3](https://arxiv.org/pdf/0710.1628) 给出原始维数变化背景、
重多重态 \((X^9,\psi^9,\widetilde\lambda)\)，并说明晚期重模占据数冻结；能够
留在泡内的弦必须使这些重模均处于基态。该论文还明确描述了带重模激发的弦
被推向泡壁的行为。这个原始物理判断并非本仓库新发现。

本轮新增的是对指定自由子系统进行以下计算：准确的量子 in/out 系数、实场
计数、无限模式乘积和余项、有限初始零模、共同有限初始基态的完整圆周尾界、
无限长度极限，以及费米伙伴不造成概率抵消的辅助计算。

采用

\[
S_Y=\frac12\int d\tau\,d\sigma\,
 [\dot Y^2-(\partial_\sigma Y)^2-M(\tau)^2Y^2],
\quad M=\mu e^{\gamma\tau},\quad \mu,\gamma>0,
\tag{2}
\]

其中常数归一化可由原世界面场重标定吸收。普通周期边界条件下

\[
Y=\frac{y_0}{\sqrt{2\pi}}+
 \frac1{\sqrt\pi}\sum_{n=1}^\infty
 [y_{nc}\cos n\sigma+y_{ns}\sin n\sigma].
\tag{3}
\]

每个系数是独立实振子，满足

\[
\ddot y_n+[n^2+\mu^2e^{2\gamma\tau}]y_n=0.
\tag{4}
\]

这里固定外部背景和时钟，不反过来用世界面频率定义目标时空质量；也没有在
这一计算中积分 \(p^+\)、加入 ghost、电流代数和物理投影。

## 2. 虚阶 Bessel 方程与规范化

令 \(k=|n|>0\)、\(\nu=k/\gamma\)、\(z=M/\gamma\)。式 (4) 成为

\[
z^2y_{zz}+zy_z+(z^2+\nu^2)y=0,
\tag{5}
\]

所以阶数是 \(\pm i\nu\)。使用
\(W_\tau[u,u^*]=u\dot u^*-\dot uu^*=i\) 的量子规范化。

早期正频模式为

\[
u_{\rm in}=C_{\rm in}J_{-i\nu}(z),\qquad
C_{\rm in}=\frac{\Gamma(1-i\nu)}{\sqrt{2k}}
 \left(\frac{\mu}{2\gamma}\right)^{i\nu}.
\tag{6}
\]

由 \(J_{-i\nu}(z)\sim(z/2)^{-i\nu}/\Gamma(1-i\nu)\)，
直接得到 \(u_{\rm in}\sim e^{-ik\tau}/\sqrt{2k}\)。方程没有一阶时间导数，
Wronskian 守恒，因此该渐近规范化使整个演化上的 Wronskian 都等于 \(i\)。

晚期正频模式取

\[
u_{\rm out}=\frac{\sqrt\pi}{2\sqrt\gamma}
 e^{\pi\nu/2-i\pi/4}H_{i\nu}^{(2)}(z).
\tag{7}
\]

因为

\[
H_{i\nu}^{(2)}(z)\sim
 \sqrt{\frac2{\pi z}}e^{-iz-\pi\nu/2+i\pi/4},
\]

它满足 \(u_{\rm out}\sim e^{-iz}/\sqrt{2M}\) 和同一个 Wronskian。
它与前轮 Volterra 构造所用的 out 相位一致：
\([\sqrt{k^2+M^2}-k\operatorname{arsinh}(k/M)]/\gamma-z\to0\)。

对实正 \(z\)，Hankel 共轭要同时改变阶数，不能直接写成同阶共轭。
[NIST DLMF §10.4](https://dlmf.nist.gov/10.4) 的连接关系给出

\[
H_{-i\nu}^{(1)}=e^{-\pi\nu}H_{i\nu}^{(1)},\qquad
H_{-i\nu}^{(2)}=e^{\pi\nu}H_{i\nu}^{(2)},
\]

\[
J_{-i\nu}=\frac12\left(
 e^{-\pi\nu}H_{i\nu}^{(1)}+e^{\pi\nu}H_{i\nu}^{(2)}\right).
\tag{8}
\]

这些关系也可由 \(H^{(1,2)}=J\pm iY\) 及
\(J_{-a}=\cos(\pi a)J_a-\sin(\pi a)Y_a\) 直接复算。

## 3. 精确 Bogoliubov 系数

写成

\[
u_{\rm in}=A_k u_{\rm out}+B_k u_{\rm out}^*.
\tag{9}
\]

代入式 (6)–(8)，包括所有相位，得到

\[
\boxed{
A_k=C_{\rm in}\sqrt{\frac\gamma\pi}
 e^{\pi\nu/2+i\pi/4},\qquad
B_k=C_{\rm in}\sqrt{\frac\gamma\pi}
 e^{-\pi\nu/2-i\pi/4}.}
\tag{10}
\]

Gamma 反射关系与递推关系给出

\[
|\Gamma(1-i\nu)|^2=\frac{\pi\nu}{\sinh\pi\nu},\quad
|C_{\rm in}|^2=\frac\pi{2\gamma\sinh\pi\nu}.
\]

于是

\[
\boxed{
|A_k|^2=\frac1{1-q_k},\quad
|B_k|^2=\frac{q_k}{1-q_k},\quad
\frac{B_k}{A_k}=-i\sqrt{q_k},\quad
q_k=e^{-2\pi k/\gamma}.}
\tag{11}
\]

Wronskian 要求 \(|A_k|^2-|B_k|^2=1\)，与式 (11) 独立一致。
\(\mu\) 只平移质量增长发生的时间并改变相位，不改变这些概率。
把 \(\mu\) 严格设为零会改变边界条件并消灭 out 重质量区，因此不属于这个
时间平移结论。占据数的 Bose–Einstein 形式是这个世界面模式散射问题的结果，
没有由此定义实验室温度，也没有证明热化。

## 4. 真空振幅、概率及两个实模式的计数

对一个实振子，场算符的同一展开给出

\[
a_{\rm out}=A a_{\rm in}+B^*a_{\rm in}^\dagger,\qquad
a_{\rm in}=A^*a_{\rm out}-B^*a_{\rm out}^\dagger.
\]

因此

\[
|0_{\rm in}\rangle=C\exp\left[
 \frac{B^*}{2A^*}(a_{\rm out}^\dagger)^2\right]|0_{\rm out}\rangle,
\qquad |C|^2=\frac1{|A|}.
\tag{12}
\]

这里 \(C\) 是振幅，\(|C|^2\) 是概率。准确分布为

\[
P(2r)=\sqrt{1-q_k}\,
 \frac{(2r)!}{2^{2r}(r!)^2}q_k^r,\qquad P(2r+1)=0.
\tag{13}
\]

一个实振子的真空概率是 \(\sqrt{1-q_k}\)，平均激发数是
\(N_k=q_k/(1-q_k)\)。圆周上每个 \(n>0\) 的 cos/sin 两振子相乘，得到

\[
P_{n,c+s}=1-q^n,\qquad q=e^{-2\pi/\gamma}.
\tag{14}
\]

换成行波模式后，同一状态是 \(+n,-n\) 成对激发的二模压缩态：

\[
P(N_n=N_{-n}=r)=(1-q^n)(q^n)^r.
\tag{15}
\]

这也是圆周平移对称性的检查。每对平均粒子数为 \(2N_n\)。不能先对 \(n>0\)
使用双模公式，再把正负 \(n\) 重复相乘。

## 5. Euler 乘积的存在、尾界与快速极限

式 (14) 对全部正整数模式相乘即式 (1)。由于
\(\sum_{n\ge1}q^n<\infty\)，每个固定有限 \(\gamma>0\) 都有
\(0<P_\perp<1\)，同时 \(\sum_{n\ne0}|B_n|^2<\infty\)。因此非零模式的
这次变换在有限圆周的 Fock 表示中可实现，不是一个有限截断的假象。

令

\[
S_N=\sum_{n=1}^N\log(1-q^n),\qquad
R_N=-\sum_{n>N}\log(1-q^n).
\]

由 \(x\le-\log(1-x)\le x/(1-x)\)，逐项求和得到显式双侧尾界

\[
\boxed{
\frac{q^{N+1}}{1-q}\le R_N\le
 \frac{q^{N+1}}{(1-q)(1-q^{N+1})}.}
\tag{16}
\]

故 \(S_N-R_{\max}\le\log P_\perp\le S_N-R_{\min}\)。代码保留 log 概率；
对极小概率直接取 exp 可能下溢，对极接近 1 的概率浮点显示会舍入为 1。
式 (16) 是解析级的截断界；输出的 binary64 数值没有伪称为区间算术证书。

对大 \(\gamma\)，可用 Dedekind eta 函数

\[
\eta(\tau)=e^{\pi i\tau/12}\prod_{n\ge1}(1-e^{2\pi i n\tau}),\qquad
\eta(-1/\tau)=\sqrt{-i\tau}\,\eta(\tau).
\]

后一关系是
[DLMF §23.18 的模变换](https://dlmf.nist.gov/23.18)，在纯虚轴取正平方根。
代入 \(\tau=i/\gamma\) 后得到本问题的精确恒等式

\[
\boxed{P_\perp(\gamma)=\sqrt\gamma\,
 e^{\pi/(12\gamma)-\pi\gamma/12}P_\perp(1/\gamma).}
\tag{17}
\]

因而

\[
\log P_\perp(\gamma)=\frac12\log\gamma-\frac{\pi\gamma}{12}
 +\frac\pi{12\gamma}+\delta(\gamma),
\quad \delta(\gamma)=\log P_\perp(1/\gamma)<0,
\tag{18}
\]

\[
-\frac{Q}{(1-Q)^2}\le\delta(\gamma)\le-\frac{Q}{1-Q},
\qquad Q=e^{-2\pi\gamma}.
\tag{19}
\]

这给出指数小余项，而不只是观察图像后声称渐近。小 \(\gamma\) 则直接由
式 (16) 得 \(\log P_\perp=-e^{-2\pi/\gamma}+O(e^{-4\pi/\gamma})\)。

| \(\gamma\) | 非零模真空权重 \(P_\perp\) | \(\log P_\perp\) |
|---:|---:|---:|
| 1 | 0.998129069926 | −0.001872682450 |
| 10 | 0.236804258474 | −1.440521392715 |
| 100 | \(4.2789186675\times10^{-11}\) | −23.874735693043 |
| 1000 | \(6.3399263271\times10^{-113}\) | −258.345248360271 |

这些数来自 [quench_state_products.csv](../results/quench_state_products.csv)，
已用直接无限 q 乘积独立审计。

## 6. 零模：不存在早期质量零振子真空

\(n=0\) 的早期 Hamiltonian 趋于自由粒子 \(p_0^2/2\)，没有可归一化的
振子基态。把式 (11) 中 \(n\) 设置成零，会制造一个不合法的初态定义。

一个明确可实现的准备是：在有限 \(\tau_i\)、\(M_i>0\) 取瞬时基态，

\[
f_i=(2M_i)^{-1/2},\qquad \dot f_i=-i\sqrt{M_i/2}.
\tag{20}
\]

零模 out 解是

\[
u_0=\frac{\sqrt\pi}{2\sqrt\gamma}e^{-i\pi/4}H_0^{(2)}(z),
\quad z=M/\gamma.
\]

对任意归一化 Cauchy 数据 \((f,\dot f)\)，Wronskian 投影为

\[
A=-iW[f,u^*],\qquad B=iW[f,u].
\tag{21}
\]

在 \(z_i=M_i/\gamma\) 处代入式 (20)，利用
\(dH_0^{(2)}/dz=-H_1^{(2)}\)，得到

\[
\boxed{N_0(z_i)=\frac{\pi z_i}{8}
 \left|H_1^{(2)}(z_i)-iH_0^{(2)}(z_i)\right|^2,
\quad P_0=(1+N_0)^{-1/2}.}
\tag{22}
\]

由小、大参数 Hankel 展开分别有

\[
N_0(z)\sim\frac1{2\pi z},\qquad
P_0(z)\sim\sqrt{2\pi z}\quad(z\to0^+),
\tag{23}
\]

\[
N_0(z)\sim\frac1{16z^2},\qquad P_0(z)\to1\quad(z\to\infty).
\tag{24}
\]

因此“把初始时刻放得无限早，自然得到完全轻态”的承诺不成立。该极限中的
初始零模波包越来越宽，而没有一个可归一化的质量零基态可作为终点。

| \(M_i/\gamma\) | \(N_0\) | \(P_0\) |
|---:|---:|---:|
| \(10^{-6}\) | 159154.443125 | 0.002506624337 |
| 0.001 | 158.664384680 | 0.079139986926 |
| 0.1 | 1.269872794 | 0.663741909227 |
| 1 | 0.048700670 | 0.976504451386 |
| 10 | 0.000621587 | 0.999689351408 |

可以定义一个合法的混合准备：在同一 \(\tau_i\)，零模取式 (20)，而各非零模
取从质量零远过去演化到 \(\tau_i\) 的 in 真空。此时
\(P_{\rm hybrid}=P_0P_\perp\)。这不是“所有模式在 \(\tau_i\) 的共同瞬时真空”；
两种准备在代码和数据中分开命名。

## 7. 所有模式在共同有限时刻准备：存在性和尾界

若所有模式都在 \(M_i>0\) 时取瞬时基态，令
\(\omega_n=\sqrt{n^2+M_i^2}\)、\(f_n=(2\omega_n)^{-1/2}\)、
\(\dot f_n=-i\omega_n f_n\)。式 (7)、(21) 逐模给出精确
\(N_n(M_i)\)。此时完整圆周概率是

\[
P_{\rm finite}=\frac1{\sqrt{1+N_0}}
 \prod_{n=1}^\infty\frac1{1+N_n(M_i)}.
\tag{25}
\]

它一般不等于式 (1) 乘零模因子，因为非零模初始态不同。

可以证明式 (25) 的正值及尾界，无需猜测大 \(n\) 拟合。沿用
[前轮 Volterra 估计](M5-target-space-probe.md) 的符号，令
\(u_{\rm out}=Z(s)/\sqrt{2\omega}\)、\(ds/d\tau=\omega\)。其结果为

\[
|Z-e^{-is}|,\ |Z_s+ie^{-is}|\le e^{I_n}-1,
\quad |Z|\le e^{I_n},\quad
I_n\le C\frac\gamma n,
\quad C=\frac{1+2/\sqrt5}{6}.
\tag{26}
\]

瞬时初始数据的式 (21) 现在变成

\[
B_n=i\left[\frac12(Z_s+iZ)-\frac{\dot\omega}{4\omega^2}Z\right].
\]

由于 \(\dot\omega/\omega^2=\gamma M_i^2/\omega^3\le\gamma/n\)，

\[
|B_n|\le e^{I_n}-1+\frac\gamma{4n}e^{I_n}
\le\frac{(C+1/4)\gamma}{n}e^{C\gamma/n}.
\tag{27}
\]

所以 \(\sum N_n<\infty\)，任意固定 \(M_i,\gamma>0\) 的式 (25) 都严格正。
对 \(N\ge1\)，省略的负 log 权重满足

\[
\boxed{0\le\sum_{n>N}\log[1+N_n(M_i)]
\le\frac{(C+1/4)^2\gamma^2}{N}
 e^{2C\gamma/(N+1)}.}
\tag{28}
\]

这是统一有效的 \(O(N^{-1})\) 证书，故意不冒充 in 真空的指数尾界。
CSV 用前 24 对模式直接计算，并报告式 (28) 给出的概率区间。

## 8. 圆周无限长度极限

保持世界面时间归一化及 \(\gamma\) 固定，把空间周期改为 \(L\)。
此时 \(k_n=2\pi n/L\)，因此

\[
P_\perp(L,\gamma)=P_\perp\left(\frac{\gamma L}{2\pi}\right).
\tag{29}
\]

用式 (18) 得

\[
\log P_\perp(L,\gamma)=
 -\frac{\gamma L}{24}+\frac12\log\frac{\gamma L}{2\pi}
 +\frac{\pi^2}{6\gamma L}+O(e^{-\gamma L}),
\]

\[
\boxed{\lim_{L\to\infty}\frac1L\log P_\perp(L,\gamma)
 =-\frac\gamma{24},\qquad P_\perp(L,\gamma)\to0.}
\tag{30}
\]

也可独立用积分复算线性系数：

\[
\frac1{2\pi}\int_0^\infty
 \log(1-e^{-2\pi k/\gamma})\,dk=-\frac\gamma{24}.
\]

零点附近的对数奇性可积，故不阻止这个 Riemann 和极限。反之
\(N(k)\sim\gamma/(2\pi k)\)，质量零过去的粒子数密度积分在红外发散。
这两个陈述相容：真空衰减指数密度有限，产生的软量子数密度却发散。
在有限圆周，最低非零动量为 \(2\pi/L\)，没有该非零模红外发散。

这里的 \(L\) 是世界面长度，不是被消去的目标空间方向半径。在弦论中把世界面
坐标整体重标定还会改变时钟参数，不能将上述固定时钟极限解释成新的物理弦
尺寸定理。无穷长自由场的 Fock 表示极限也不能被当作有限圆周上的同一酉算子。

## 9. 费米伙伴：准确的辅助两态检查

在固定背景上，选 \(\psi^+=0\) 后，\(\psi^9\) 与
\(\widetilde\lambda\) 的质量项配成一个 Majorana 系统。对一个非零动量对，
经常数基变换后可写成

\[
i\frac{d}{d\tau}\begin{pmatrix}f\\g\end{pmatrix}
=\begin{pmatrix}M&k\\k&-M\end{pmatrix}
 \begin{pmatrix}f\\g\end{pmatrix},\qquad k>0.
\tag{31}
\]

这只使用文献的二次质量项；完整的 spin structure 和 GSO 约束尚未加入。
上分量满足

\[
\ddot f+(k^2+M^2+i\dot M)f=0.
\]

取 \(z=M/\gamma\)、\(\nu=k/\gamma\)，归一化的正频 out 解为

\[
f_{\rm out}(z)=\frac{e^{-i\pi/4}}{\sqrt2}\,
 z^{-1/2}W_{1/2,i\nu}(2iz),\qquad
g_{\rm out}=\frac{iz f_z-zf}{\nu}.
\tag{32}
\]

[DLMF §13.19](https://dlmf.nist.gov/13.19) 的 Whittaker 大参数式给出
\(f_{\rm out}\sim e^{-iz}\)、\(g_{\rm out}\to0\)。式 (31) 保持正定二分量
范数，故该模式全程归一化为 1。

由 [DLMF 13.14.33](https://dlmf.nist.gov/13.14.E33) 的连接式，在小 \(z\) 处
上分量的两个系数为

\[
f_{\rm out}\sim C\left[
 \frac{\Gamma(-2i\nu)}{\Gamma(-i\nu)}(2i)^{1/2+i\nu}z^{i\nu}
 +\frac{\Gamma(2i\nu)}{\Gamma(i\nu)}(2i)^{1/2-i\nu}z^{-i\nu}
\right],\quad C=\frac{e^{-i\pi/4}}{\sqrt2}.
\tag{33}
\]

\(z^{-i\nu}\) 属于早期正能量自旋子 \((1,1)/\sqrt2\)，
\(z^{i\nu}\) 属于负能量自旋子 \((1,-1)/\sqrt2\)。两个 Gamma 比的模相等；
在 \(\arg(2i)=\pi/2\) 分支上，两个幂的模平方之比为 \(e^{-2\pi\nu}\)。
再用 SU(2) 归一化 \(|A_f|^2+|B_f|^2=1\)，得到

\[
\boxed{N_f(k)=\frac1{e^{2\pi k/\gamma}+1},\qquad
P_{f,\mathrm{pair}}=1-N_f=\frac1{1+e^{-2\pi k/\gamma}}.}
\tag{34}
\]

费米场每对动量只有真空与双占据两种允许配对态。独立的玻色、费米初始真空
在辅助 Fock 张量积中，联合真空概率相乘。以整数非零费米模为例，

\[
P_f=\prod_{n\ge1}(1+q^n)^{-1}
=\frac{P_\perp(\gamma)}{P_\perp(\gamma/2)},
\]

\[
\boxed{P_{b+f}=\frac{P_\perp(\gamma)^2}{P_\perp(\gamma/2)}<P_\perp(\gamma)<1.}
\tag{35}
\]

大 \(\gamma\) 时 \(P_{b+f}\sim\sqrt{2\gamma}e^{-\pi\gamma/8}\)。
零点能量之间的抵消不会把正的激发概率抵消掉。半整数 NS 模要改用相应的
\(k=n+1/2\) 乘积；Ramond 零模要单独指定初态。投影还可能关联不同扇区，
故式 (35) 明确没有宣称是 UHE10 的完整物理真空概率。

对任意联合态，若所需“全重模基态”投影在这个辅助张量积中成立，则
\(\Pi_{Y,0}\otimes\Pi_{f,0}\le\Pi_{Y,0}\otimes I_f\)。所以加入费米伙伴
不能在同一个辅助模型中让玻色条件自动消失。把该不等式带到物理弦 Hilbert
空间，仍须先证明所需投影和范数的对应。

## 10. 什么叫“可进入状态的比例”

无限维 Hilbert 空间没有一个对所有纯态均匀的、可归一化的默认概率分布。
因此没有不依赖准备方式的单个“可进入比例”。准确对象是指定初态的 Born 权重

\[
p_0(\rho)=\operatorname{Tr}\!\left[
 \rho\,U^\dagger\Pi_{\rm out,0}U\right],
\qquad \Pi_{\rm out,0}=|0_{\rm out}\rangle\langle0_{\rm out}|.
\tag{36}
\]

式 (1)、(22)、(25) 分别计算了不同明确准备的这个量。

这个区别有可检验的后果：

- 取恰好是 out 真空反向演化的初态，\(p_0=1\)。因此非绝热粒子产生不是任何
  初态都必须失败的定理。
- 取一个实振子的奇宇称初态，其二次 Hamiltonian 保持宇称，而 out 真空为偶
  宇称，故 \(p_0=0\)。辅助系统中存在精确失败态。
- 对重系统中任意 \(D\) 维初态子空间 \(\mathcal S\)，按该有限维空间的 Haar
  测度取纯态，有
  \(\mathbb E_{\mathcal S}p_0=
  \operatorname{Tr}(P_{\mathcal S}U^\dagger\Pi_{\rm out,0}UP_{\mathcal S})/D
  \le1/D\)。这是假设了具体有限截断与先验后的比例，不是无限维天然测度。
- 对与轻场脱耦的这个重场系统，酉演化不能把所有正交初态都映到同一个重场
  真空。环境、耗散、测量选择或向其他自由度转移信息，需要另加动力学并重新
  计算成功概率；原二次方程没有提供这些过程。

式 (36) 是投影的统计权重，不是系统在演化时自动进行了一次测量。晚期完整态
一般仍有重激发分量。对固定 out 占据数，单个模式的方差尺度是
\(\langle y_n^2\rangle\sim(N_n+1/2)/M\)，因而空间宽度可收缩；与此同时，
相对于真空的激发能量 \(E_n-E_{0,n}\sim M N_n\) 增长。**变窄本身不等于冷却，
也不等于轻态投影概率趋于 1。** 这里特意使用相对于基态的能量：纯玻色子系统
的零点项本身还需要完整理论的正常排序、伙伴和反作用处理。

## 11. 独立核验及可复现命令

主概率接口只用 math/scipy；虚阶 Bessel 与 Whittaker 的独立函数参考使用
mpmath 高精度计算。独立 ODE 没有输入待验证的热分布：

1. 玻色非零模由独立收敛级数在 \(z_i=10^{-3}\) 初始化：
   \(u_{\rm in}=e^{-ik\tau}/\sqrt{2k}
   \sum_{j\ge0}(-z^2/4)^j/[j!(1-i\nu)_j]\)。随后用 DOP853 积分式 (4)，
   在 \(z_f=30\) 用精确 Hankel out 模作 Wronskian 投影。
2. 零模用有限时刻的式 (20) 初始化，独立积分至 \(z_f=40\)，与式 (22) 比较。
3. 费米两分量式 (31) 在 \(z_i=10^{-8}\) 从质量零正能量自旋子开始，积分后
   用式 (32) 的正、负 out 自旋子投影。有限初始化误差有 Duhamel 界：态范数
   误差不超过 \(\int_{-\infty}^{\tau_i}M\,d\tau=z_i\)，概率误差不超过
   \(2z_i\)。这个系统误差单独报告，不与数值积分误差混写。
4. 独立 CSV 审计不导入本轮 solver，重新计算高精度 q 乘积、Hankel 投影和
   边界公式；直接乘积与 eta 快速路径分别核验。

```bash
python -m experiments.quench_state_transfer
python -m unittest validation.test_quench_state_transfer -v
python -m validation.audit_quench_state_transfer
```

数据分为非零模式、真空乘积、零模、玻色 ODE、圆周长度、费米 ODE 和共同有限
时刻准备七张表，共 157 行。单元测试检查规范化相位、Wronskian、两个实模式的
计数、Euler 双侧尾界、模变换、零模极限、两类独立 ODE、费米概率与有限初态尾界。
解析不等式承担无限尾部的结论；有限数值检查不承担证明任意参数或完整弦理论
的任务。

本轮完成的是“在所选模式动力学中，哪些指定初态分量可满足晚期轻态条件”的
机制环节。将其与目标时空传播、实际物理弦态及有限 \(X^+\) 的有效理论误差相连，
仍须保留共同的物理投影和演化桥梁。
