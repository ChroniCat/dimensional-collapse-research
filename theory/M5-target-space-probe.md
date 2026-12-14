# M5 的目标时空探针：费米子态数、热核与传播

## 本轮得到的实质结果

对本项目选定的 UHE10→HE9 维数淬灭背景，六个旁观坐标作半径 R=4ℓs 的普通周期 T⁶ 紧致化。可以不用世界面质量 M(X⁺) 充当实验室质量，而直接选取文献明确存在的**规范化后的无质量 E₈ 伴随费米子场**，计算目标时空单粒子谱及传播。

在树级端点背景、零规范场和选定的质量零 Ramond 分支中，得到三项可检验的目标时空结论：

1. 低于第一非零环面动量阈值 E<1/(4ℓs) 时，每物理偏振的累计态数随目标时空能量分别按 E³ 与 E² 增长。
2. 对相同扩散参数 σ，初态与终态的大空间谱维相差严格为 1。对所有 σ≥320ℓs²，有 0<ds,early−3=ds,late−2<10⁻⁶，六环面的相对热核修正小于 2.5×10⁻⁸；这些不等式有有理数证书。
3. 精确环面零模投影、未经时间带限的目标时空延迟核，初态只支持在光锥壳上，终态在光锥内部也有非零尾。Dirac 传播子由该波核作一次一阶微分得到。另已证明单个 Y 世界面场的晚期模式与全圆周延迟核误差界；这尚未变成目标时空传播误差。

这里的“树级”指时空弦耦合的最低阶；不否认生成端点的世界面量子反作用已经被计入。以上比较是两个渐近端点的物理谱。尚未给出有限 X⁺ 时刻到 HE9 传播子的算子误差界，也未把时空弦圈、自能和背景漂移合并进 10⁻⁶ 的精度预算。

## 1. 一手文献给出的可用粒子

Hellerman–Swanson，[A stable vacuum of the tachyonic E8 string，0710.1628](https://arxiv.org/abs/0710.1628)，[PDF](https://arxiv.org/pdf/0710.1628)，§5.1 及表 1–2 明确给出：

- HE9 的最低 Ramond 态是 SO(8,1) 的 Majorana 自旋子，属 E₈ 的 248 维伴随表示；规范化后的费米子场满足质量零 Dirac 方程。
- 该自旋子有 16 个离壳实分量、8 个壳上物理偏振。初始 UHE10 有相反手性的两份伴随 Majorana–Weyl 场。
- 最低 NS 态可正规化且具有标准动能归一化的激发具有质量平方 V̂²=1/(4α′)，不能把所有最低 NS 场也当作普通质量零探针。

原文还指出，九维单个 Majorana 场的标量和所需 dilaton 向量双线性因费米统计而消失；这解释了规范化为何没有给它带来 NS 模那样的正质量移位。本文不需要假设一个额外的虚构质量零标量。

以下热核、环面态数、余项和传播公式是由这个已发表的端点 Dirac 方程直接推导。它们不是把原文世界面重场质量重新命名为目标时空能量。

## 2. 两个端点的时间切片须分别选对

初始背景的大坐标为 (X⁰,X¹,X²,Y)，旁观坐标为六个环面方向。取初始惯性时间

\[
t_{\rm in}=X^0,\qquad
\Sigma_{\rm in}=\mathbb R^3_{(X^1,X^2,Y)}\times T^6 .
\]

在晚期背景中，采用主文已核验的惯性坐标

\[
\mathsf T=AX^-,\quad \mathsf S=BX^+-AX^-,
\quad B=\frac{\beta\ell_s}{2},\quad A=B^{-1}.
\]

计入重场反作用后的端点度规及 dilaton 是

\[
ds^2=-d\mathsf T^2+d\mathsf S^2+(dX^2)^2+ds_{T^6}^2,
\qquad
\widehat\Phi=\widehat\Phi_0+\frac{\mathsf S}{2\ell_s}.
\]

故

\[
\Sigma_{\rm out}=\mathbb R^2_{(\mathsf S,X^2)}\times T^6 .
\]

这里有一个必须保留的区别：\(\mathsf T=AX^-\) 在**未发生度规反作用的初始背景**中是空坐标，其等值面不是初始空间的类空切片。不能把同一个 \(\mathsf T=\mathrm{const}\) 面从早期一直用到晚期，再声称已求得一个随物理时间变化的空间热核。

本节比较各端点自己的惯性观察者和类空切片。大空间维数 3 与 2 不依赖这些端点内的惯性系选择；有限过渡阶段的共同时间叶分解及状态映射仍需要另行构造。

## 3. Canonical 场、dilaton 测度与规范不变的谱迹

记规范化后的费米子场为 χ。晚期自由方程为

\[
i\Gamma^\mu\partial_\mu\chi=0 .
\]

所有环面方向取周期自旋结构，背景规范联络为零。若使用带通常弦框架动能前因子 e⁻²Φ 的场 ψ，可用

\[
\chi=e^{-\Phi}\psi
\]

作规范化。其自然单粒子范数与规范化场的范数相同：

\[
\|\psi\|_\Phi^2=\int_\Sigma d^{d+6}x\,e^{-2\Phi}\psi^\dagger\psi
=\int_\Sigma d^{d+6}x\,\chi^\dagger\chi .
\]

所以乘以 e⁻Φ 是从加权 Hilbert 空间到普通 L² 空间的酉映射。晚期 Φ 与 \(\mathsf T\) 无关，映射不会额外引入随时间变化的 Hamiltonian。

令规范化场的空间 Dirac Hamiltonian 为

\[
\mathsf H=-i\alpha^j\partial_j,\qquad
\{\alpha^i,\alpha^j\}=2\delta^{ij},\qquad
\boxed{\mathsf H^2=-\Delta_{\Sigma}\,\mathbf1}.
\]

在加权场表示中，应使用酉共轭后的算符

\[
\mathsf H_\Phi=e^\Phi\mathsf H e^{-\Phi},\qquad
\mathsf H_\Phi^2=e^\Phi(-\Delta)e^{-\Phi}.
\]

对常梯度 \(V=\nabla\Phi\)，后者为

\[
-\Delta+2V\cdot\nabla-|V|^2.
\]

它在加权内积中仍非负，并没有物理负质量。若误用加权**标量** Laplacian

\[
-e^{2\Phi}\nabla\cdot(e^{-2\Phi}\nabla)
=-\Delta+2V\cdot\nabla,
\]

规范化后会得到 \(-\Delta+|V|^2\)，于是多出原文 NS 扇区的质量移位。两种算符不能混用。

若 KΦ 用 e⁻²Φ(y)dy 作为积分测度，热核之间有

\[
K_\Phi(\sigma;x,y)=e^{\Phi(x)+\Phi(y)}K_0(\sigma;x,y).
\]

因此对角迹密度满足

\[
e^{-2\Phi(x)}\operatorname{tr}K_\Phi(\sigma;x,x)
=\operatorname{tr}K_0(\sigma;x,x).
\]

规范化消除了虚假的 dilaton 权重维数。不能在错误的测度中计算返回概率后，把额外的指数因子解释成空间维数。

E₈ 伴随费米子本身带规范荷，但对角的协变热核色迹是规范不变量：核在局部规范变换下共轭，取迹消去共轭因子。这里把它除以颜色与自旋偏振数。初态和终态的偏振总数不同，只改变整体常数，不改变下述谱维。对双点传播子，可连接规范平行输运线再取色迹；在零规范背景的最低阶，该线为单位矩阵。

## 4. 空间 Dirac 平方热核与严格端点谱维

设 d 为非紧空间维数，d=3 对应初态，d=2 对应终态。六个圆周都取半径 R，体积

\[
\mathcal V_6=(2\pi R)^6.
\]

每一归一化自旋/颜色分量的能量平方是

\[
E^2=|k|^2+\sum_{i=1}^6\frac{n_i^2}{R^2},
\qquad k\in\mathbb R^d,\quad n_i\in\mathbb Z .
\]

这里 E 是相应惯性时间的**目标时空频率**。此式没有出现世界面质量 M。

对角热迹密度为

\[
\boxed{
K_d(\sigma)
=\frac{(4\pi\sigma)^{-d/2}}{\mathcal V_6}
\sum_{n\in\mathbb Z^6}e^{-\sigma|n|^2/R^2}
=\frac{(4\pi\sigma)^{-d/2}}{\mathcal V_6}\,\vartheta(a)^6},
\]
\[
a=\frac{\sigma}{R^2},\qquad
\vartheta(a)=1+2\sum_{n=1}^\infty e^{-an^2}.
\]

乘以 \(\mathcal V_6\) 则得到每单位大空间体积的迹密度。σ 的量纲是长度平方；它是能谱滤波参数，不是经过的目标时空时间。

定义

\[
d_s(\sigma)=-2\frac{d\log K_d}{d\log\sigma}.
\]

直接微分得到

\[
\boxed{
d_s=d+\delta_6(a),\qquad
\delta_6(a)=
\frac{24a\sum_{n\ge1}n^2e^{-an^2}}
{1+2\sum_{n\ge1}e^{-an^2}}>0}.
\]

因此有限 σ 时完整圆周谱的隐藏方向仍给出**严格正**修正，不能把 d_s 恰写成 2。两端使用同一 R 与 σ 时，

\[
\boxed{d_{s,\mathrm{in}}(\sigma)-d_{s,\mathrm{out}}(\sigma)=1}
\]

精确成立。并且

\[
\lim_{\sigma/R^2\to\infty}d_{s,\mathrm{in}}=3,\qquad
\lim_{\sigma/R^2\to\infty}d_{s,\mathrm{out}}=2.
\]

Poisson 重求和给出 \(\vartheta(a)=\sqrt{\pi/a}\,\vartheta(\pi^2/a)\)，所以形式上的短扩散极限是 9 与 8。这里只把它作为该单粒子算符的检查，不宣称它是完整弦理论在弦尺度以下的普遍紫外谱维。本文主尺度 σ≫α′、R²，选定的质量零分支可作低能传播探针。

### 4.1 有限扩散尺度的明确余项

令 q=e⁻ᵃ。由 n²≥n 和正项级数，

\[
1<\vartheta(a)\le\frac{1+q}{1-q},
\qquad
\sum_{n\ge1}n^2e^{-an^2}
\le\frac{q(1+q)}{(1-q)^3}.
\]

因此以零 KK 模热核 \(K_d^{(0)}=(4\pi\sigma)^{-d/2}/\mathcal V_6\) 为参照，

\[
0<\frac{K_d}{K_d^{(0)}}-1
\le\left(\frac{1+q}{1-q}\right)^6-1,
\]
\[
0<d_s-d\le
\frac{24a q(1+q)}{(1-q)^3}.
\]

大 a 的主项分别是 12e⁻ᵃ 与 24ae⁻ᵃ；所有误差这里来自六个旁观圆周的非零动量态。

### 4.2 R=4ℓs、σ≥320ℓs² 的有理证书

取 a=20。严格的正项 Taylor 下界给出

\[
e^{20}>
\sum_{k=0}^{37}\frac{20^k}{k!}
>485000000,
\qquad q<q_0=\frac1{485000000}.
\]

代入上一节解析界，得到

\[
\left(\frac{1+q_0}{1-q_0}\right)^6-1
<2.5\times10^{-8},
\]
\[
\frac{480q_0(1+q_0)}{(1-q_0)^3}<10^{-6}.
\]

这两个比较可全部用整数与有理数完成；不用浮点指数当证书。a≥20 时 q、各 q 的递增函数及 ae⁻ᵃ 都下降，所以同一界对所有更大 σ 成立。

数值上，在 a=20：

\[
\delta_6(20)\simeq9.8935\times10^{-7},\qquad
K_d/K_d^{(0)}-1\simeq2.4734\times10^{-8}.
\]

相应滤波长度 \(\sqrt\sigma=4\sqrt{20}\ell_s\approx17.89\ell_s\)，典型频率 \(1/\sqrt\sigma\approx0.0559/\ell_s\)，低于真实环面 KK 间隙 \(1/R=0.25/\ell_s\)。

这个精度没有包含有限 X⁺ 的淬灭余项、时空弦圈、背景漂移或测量窗口截断。不能把“环面余项小于 10⁻⁶”转述成“完整弦论预测的总误差小于 10⁻⁶”。

## 5. 直接用目标时空能量计数：E³→E²

热核可以看作单粒子能谱的 Laplace 变换。一个更直接、无需给 σ 指定实验解释的观测量是每单位大空间体积、每归一化偏振的累计态数

\[
\boxed{
\mathcal N_d(E)=
\frac{\omega_d}{(2\pi)^d}
\sum_{n\in\mathbb Z^6}
\left(E^2-\frac{|n|^2}{R^2}\right)_+^{d/2}},
\qquad
\omega_d=\frac{\pi^{d/2}}{\Gamma(d/2+1)} .
\]

每单位全部空间体积则再除以 \(\mathcal V_6\)。这里 \((x)_+=\max(x,0)\)。若只计正能量物理偏振而不计复化 Hamiltonian 的所有分量，差别是固定的偏振系数；本文始终除去这个系数。

在严格能窗

\[
0<E<1/R=1/(4\ell_s)
\]

中，只有 n=0 能贡献，所以

\[
\boxed{
\mathcal N_{\rm in}(E)=\frac{E^3}{6\pi^2},\qquad
\mathcal N_{\rm out}(E)=\frac{E^2}{4\pi}},
\]
\[
\boxed{
\frac{d\log\mathcal N_{\rm in}}{d\log E}=3,\qquad
\frac{d\log\mathcal N_{\rm out}}{d\log E}=2}.
\]

这不是用世界面 M 构造的阈值，而是目标 Hamiltonian 的确切 KK 能量条件。在本探针分支与最低时空弦圈阶数内，能窗中的非零环面动量贡献恰为零；与热核的指数小尾相比，这一判据使用的是锐能量筛选。

前后系数的物理量纲分别是每三维和每二维大体积的态数密度，不能直接比较两个数值大小来判断维数。可比较的是能量的对数斜率。普通周期边界条件在此不可省略；反周期自旋结构会移走质量零环面态并改变低能结论。

本量选择的是最低 Ramond 分支的响应。若把其他弦态全部纳入迹或让相互作用混合各分支，须另作谱与误差分析。主文对 R=4ℓs 的非零绕数正质量下界仍适用，但不是本式自动包含的绕数求和。

## 6. 零 KK 模的实际延迟传播

定义规范化环面零模

\[
\chi_0(t,x)=\mathcal V_6^{-1/2}
\int_{T^6}d^6y\,\chi(t,x,y).
\]

因为 \(\chi(t,x,y)=\mathcal V_6^{-1/2}\chi_0(t,x)+\cdots\)，积分后的动能规范化为 1，\(\chi_0\) 分别满足 3+1 与 2+1 维质量零 Dirac 方程。若用固定环面坐标处的点探针代替归一化零模，零模传播子会多出 \(\mathcal V_6^{-1}\)，不会改变传播支持集。

取 Lorentz 符号 \(\eta=(-,+,\ldots,+)\)，\(\mathcal D=i\Gamma^\mu\partial_\mu\)，则

\[
\mathcal D^2=\partial_t^2-\nabla^2.
\]

令 \(G^{(d)}_{\rm ret}\) 满足

\[
(\partial_t^2-\nabla^2)G^{(d)}_{\rm ret}
=\delta(t)\delta^{(d)}(x),\qquad G_{\rm ret}=0\;(t<0).
\]

相应 Dirac 延迟核为

\[
S_{\rm ret}^{(d)}=\mathcal D\,G_{\rm ret}^{(d)}.
\]

以 r=|x|，两个端点的波核分别为

\[
\boxed{
G_{\rm ret}^{(3)}(t,r)=
\frac{\theta(t)\delta(t-r)}{4\pi r}},
\]
\[
\boxed{
G_{\rm ret}^{(2)}(t,r)=
\frac{\theta(t-r)}{2\pi\sqrt{t^2-r^2}}}.
\]

初态波核与其 Dirac 微分都仅在光锥壳上有支持。终态在 t>r 的锥内有非零响应；微分后的费米子核同样有锥内尾。这一陈述针对**精确内部零模投影、未对目标时间作频率带限**的核。

第 5 节的锐目标能窗和本节的零 KK 投影是两种不同测试。若再把本节的核限制到 E<1/(4ℓs)，时间上的非局域滤波会把原本 3+1 维的 δ 光锥核也涂抹开；不能把这种仪器带限产生的尾当作二维证据。有限脉冲、带宽和探测分辨率应分别卷积进入相应端点核。

这是可由传播响应定义的大空间降维信号，不是单独画一个世界面束缚宽度。它比较两个端点的规范化探针，并不证明任意初始费米子波包都能无损穿越淬灭前沿。初态两份手性场到终态一份 Majorana 的状态投影、前沿散射及已有横向激发仍属于过渡动力学。

## 7. 弱耦合局域性、正规化与时空圈修正

晚期 \(\widehat\Phi=\widehat\Phi_0+\mathsf S/(2\ell_s)\) 在固定 \(\mathsf S\) 处不随时间增大。因此可选取固定弱耦合条带，并在其中持续进行固定能窗的重复观测。但整个 \(\mathsf S\to+\infty\) 方向仍有强耦合区。

谱与热核使用的是 canonical L² 的广义平面波分解；单个平面波不是正规化态，任意 L² 波包才是。加权弦场的对应波包可在一侧增长，但其 e⁻²Φ 加权范数与 canonical 范数一致。不能仅凭未经规范化的场坐标幅度增长宣称不稳定，也不能把强耦合区域的相互作用忽略为零。

全空间热核有任意远的 Gaussian 尾，因此只说“对角点在弱耦合区”不足以证明整个热迹不受未知强耦合完成影响。第 4–6 节全线谱与延迟核都是**所指定树级全背景算符**的结论。固定弱耦合条带没有成为反射边界，也不是全局量子完成。

若需要局域的操作定义，可把一个源–探测器实验的有限因果菱形全部放在弱耦合区域中，自由双曲方程的区域依赖性可控制该预设背景上的有限时段线性响应。但固定 S 观察者从某个初始面向遥远未来延伸时，其整个过去光锥仍可包含 S→+∞ 的强耦合区域。局部 gs 恒定不能排除强端来波、状态依赖或其对背景的反作用，因此不能单独保证全未来传播不依赖未知完成。严格锐能量筛选与紧支撑时间窗不能同时实现，实际仪器的能宽和时窗也须分别控制。

世界面 α′ 一致性与时空弦圈是不同展开。紧致化后相互作用、量子自能和背景漂移可能改变 Hamiltonian。原文未紧致 HE9 的稳定性论述不能直接提供本 T⁶ 观测的数值自能界；低维零模的完整保护条件也未在这里证明。

例如，如果某个未控制的共同物理质量改变量为 δm²，则其热核会多出 \(e^{-\sigma\delta m^2}\)，原始谱维多出 \(2\sigma\delta m^2\)。因此即使质量改变量很小，也不能把 σ→∞ 的树级公式无条件外推到相互作用理论。要在完整理论中保留本文的有限尺度精度，至少需要独立控制 \(\sigma|\delta m^2|\)、动能修正、曲率与核的局部变化。

本文没有证明圈修正必然给费米子生质量；它明确标出仍需证明的保护或误差界。将弦耦合选得很小提供可用的参数，而不等于已经给出所有系数和长期累积效应的统一上界。

## 8. 有限 X⁺ 的目标传播余项：现有文献还不能直接给出

0710.1628 §4.3 在积分掉世界面重多重态后，说明超过边际维数的局域算符带有随 X⁺ 衰减的指数系数，并确定晚期留下的 metric 与 dilaton 修正。这支持端点有效世界面理论的识别。

然而，要证明某个固定目标能窗里的

\[
\|\Pi_E[S_{\rm ret}(X^+)-S_{\rm ret}^{\rm HE9}]\Pi_E\|
\le C(E)e^{-\kappa X^+}
\]

或相应热核余项，需要额外构造并估计：

- 有限 X⁺ 的物理、规范固定或 BRST 等价的目标传播子，以及与 HE9 Hilbert 空间的态映射；
- 世界面不可重整化算符对该目标可观测量的系数、求和收敛性和统一余项；
- 可用的共同时间切片、波包能宽、转动/混合与非绝热粒子产生；
- 相同观测区域内的时空圈和强耦合边界影响。

现有使用的两篇维数淬灭文献没有给出上述 C(E)、κ 与算子范数定理。本轮因此**不声称存在已认证的有限 X⁺ 目标传播截止时间**。M=μeᵝˣ⁺ 的增长，不能直接代入目标空间热核写成 \(e^{-\sigma M^2}\)；那会把世界面尺度与目标时空 Hamiltonian 混为一谈。

本轮推进到的具体位置是：晚期的真正目标空间探针、低能量判据和端点环面余项已闭合；以下还建立了世界面 Y 场的全圆周传播余项。过渡阶段的 BRST/vertex 物理投影、p⁺ 积分及目标传播收敛率仍未闭合。

## 9. 新引理：世界面 out 模与延迟核的统一晚期误差

这一节是基于文献精确线性模式方程的新推导，严格留在世界面层面。取世界面空间坐标 \(\sigma_{\rm ws}\sim\sigma_{\rm ws}+2\pi\)、时间 τ，采用 p⁺>0 的 light-cone 时钟

\[
X^+=\alpha'p^+\tau,\quad
\gamma=\beta\alpha'p^+>0,\quad
M(\tau)=\mu e^{\gamma\tau}.
\]

在 Y 的线性玻色分量、或使相应源项消失的 ψ⁺=0 light-cone 分量中，整数模式 n 满足

\[
y_n''+\omega_n^2y_n=0,\qquad
\omega_n(\tau)=\sqrt{n^2+M(\tau)^2}.
\]

这里世界面圆周半径已定为 1，n、M、γ 使用相应的世界面单位。这一线性方程来自 0710.1628 式 (4.5)，并与 [0612051](https://arxiv.org/abs/hep-th/0612051) 的 Bessel 模式分析一致。它不等于任意目标顶角或完整费米 BRST 场的方程。

### 9.1 正确归一化的 WKB 残差

定义

\[
f=\frac{M^2}{\omega_n^2}\in[0,1],\qquad
s_n'=\omega_n.
\]

可取显式相位

\[
s_n(M)=\frac1\gamma\left[
\sqrt{M^2+n^2}-|n|\operatorname{arsinh}\frac{|n|}{M}
\right],
\]

其 n=0 极限为 M/γ，且未来与 M/γ 的差趋于零。瞬时 WKB 模为

\[
y_n^{\rm WKB}=\frac{e^{-is_n}}{\sqrt{2\omega_n}}.
\]

其残差不是假设，而是直接微分：

\[
(y_n^{\rm WKB})''+\omega_n^2y_n^{\rm WKB}
=Q_n y_n^{\rm WKB},
\]
\[
Q_n=\frac34\left(\frac{\omega_n'}{\omega_n}\right)^2
-\frac12\frac{\omega_n''}{\omega_n}
=\gamma^2\left(\frac54f^2-f\right).
\]

二次函数在 f∈[0,1] 上有

\[
\boxed{|Q_n|\le\gamma^2/4}.
\]

同时常见的局域绝热参数满足

\[
\frac{|\omega_n'|}{\omega_n^2}
=\frac{\gamma M^2}{(n^2+M^2)^{3/2}}
\le\frac{\gamma}{M}.
\]

只检查这个局域参数仍不足以给解的误差；下一步才给出累积控制。

### 9.2 未来 Volterra 方程与 out 解

令 \(y_n=z_n/\sqrt{2\omega_n}\)。相位变量中，

\[
\frac{d^2z_n}{ds^2}+z_n=-q_n(s)z_n,\qquad
q_n=\frac{Q_n}{\omega_n^2}.
\]

定义

\[
I_n(\tau)=\int_\tau^\infty\frac{|Q_n(t)|}{\omega_n(t)}\,dt
=\int_{s(\tau)}^\infty|q_n(v)|\,dv.
\]

由于 \(\omega_n\ge M\) 且 \(M'=\gamma M\)，

\[
\boxed{I_n(\tau)\le\frac{\gamma}{4M(\tau)}}.
\]

选择未来归一化 \(z_n^{\rm out}\sim e^{-is}\)，它满足

\[
z_n^{\rm out}(s)=e^{-is}
+\int_s^\infty\sin(s-v)\,q_n(v)z_n^{\rm out}(v)\,dv .
\]

Volterra 迭代的第 k 项由 \(I_n^k/k!\) 控制，故未来解存在、唯一，并满足

\[
\boxed{
|z_n^{\rm out}(s)-e^{-is}|\le e^{I_n(\tau)}-1
\le\exp\!\left[\frac{\gamma}{4M(\tau)}\right]-1},
\]
\[
\boxed{
|\partial_s z_n^{\rm out}(s)+ie^{-is}|\le e^{I_n(\tau)}-1}.
\]

第二式来自对同一个积分式求导；cos 核也不超过 1。因为 q 为实数，Wronskian 恒定，未来归一化给出

\[
W_\tau[y_n^{\rm out},y_n^{{\rm out}*}]=i .
\]

n=0 时可独立用精确函数检查：

\[
y_0^{\rm out}=
\frac{\sqrt\pi}{2\sqrt\gamma}e^{-i\pi/4}
H_0^{(2)}(M/\gamma).
\]

此式的大 M 归一化、Wronskian 及模/导数误差都已数值核对。

对任意紧的非零动量区间 \(p^+\in[p_{\min},p_{\max}]\subset(0,\infty)\)，在固定 X⁺ 上，上述界对**所有整数 n**统一为

\[
\boxed{
\exp\!\left[\frac{\beta\alpha'p_{\max}}
{4\mu e^{\beta X^+}}\right]-1}.
\]

例如要把该世界面 out 模的归一化误差压到 ε，充分条件是

\[
X^+\ge\frac1\beta\log
\frac{\beta\alpha'p_{\max}}
{4\mu\log(1+\epsilon)} .
\]

这个门槛只用于上述世界面模式范数。没有上界的全部 p⁺>0 不受同一个有限门槛统一控制；p⁺=0 的 light-cone 规范也不包含在证明内。该定理不把任意初态变成 out 真空，已有激发仍可以保持非零占据。

### 9.3 单个模式的真正延迟核及符号

取单位 τ 导数跳跃的 Cauchy 归一化

\[
(\partial_\tau^2+\omega_n(\tau)^2)G_n(\tau,\tau')
=\delta(\tau-\tau'),\qquad
G_n=0\quad(\tau<\tau').
\]

在 \(W[y,y^*]=i\)、\(y\sim e^{-is}/\sqrt{2\omega}\) 约定下，

\[
G_n(\tau,\tau')=
-2\theta(\tau-\tau')\operatorname{Im}
\left[y_n^{\rm out}(\tau)y_n^{{\rm out}*}(\tau')\right].
\]

前面的负号确保 \(\partial_\tau G_n|_{\tau=\tau'+}=+1\)。相应近似是

\[
G_n^{\rm WKB}=
\theta(\tau-\tau')\frac{\sin[s_n(\tau)-s_n(\tau')]}
{\sqrt{\omega_n(\tau)\omega_n(\tau')}}.
\]

乘积误差由
\((e^{I_\tau}-1)e^{I_{\tau'}}+(e^{I_{\tau'}}-1)
=e^{I_\tau+I_{\tau'}}-1\) 控制，因此

\[
\boxed{
|G_n-G_n^{\rm WKB}|
\le
\frac{e^{I_n(\tau)+I_n(\tau')}-1}
{\sqrt{\omega_n(\tau)\omega_n(\tau')}}}.
\]

这是绝对误差界；不能在 sin 接近零的地方将其改成相对误差界。延迟核本身不依赖选择哪一个归一化量子真空；out 基只是构造和估计该 Cauchy 核的方法。

时间变量和源归一化已经指定为世界面 τ。变换到 X⁺ 变量或再与目标时空源耦合时必须处理相应的 Jacobian，不能直接保留同一 δ 源与数值界。

### 9.4 全世界面圆周核的绝对求和

只用与 n 无关的 I≤γ/(4M) 还不足以绝对求和。对于 n≠0，可再精确变换变量 \(u=M/|n|\)，得到

\[
I_n(M)=\frac{\gamma}{4|n|}
\int_{M/|n|}^\infty
\frac{u|u^2-4|}{(1+u^2)^{5/2}}\,du .
\]

令 \(t=\sqrt{1+u^2}\)，在 t=√5 处分段积分。全积分给出

\[
\boxed{
I_n(M)\le \frac{c\gamma}{|n|},\qquad
c=\frac{1+2/\sqrt5}{6}},
\]

同时仍有 I≤γ/(4M)。因此大 n 的单模延迟核误差为 O(γ/n²)，可以绝对求和。

具体地，取 τ≥τ′，\(M_0=M(\tau')\ge1\)，\(N=\lceil M_0\rceil\)。在固定 2π 圆周上，

\[
G_Y(\tau,\sigma_{\rm ws};\tau',\sigma'_{\rm ws})
=\frac1{2\pi}\sum_{n\in\mathbb Z}
e^{in(\sigma_{\rm ws}-\sigma'_{\rm ws})}G_n(\tau,\tau').
\]

其 WKB 近似用同样方式定义；各核本身可按分布求和，而差值由下式绝对控制：

\[
\boxed{
\sup_{\sigma_{\rm ws},\sigma'_{\rm ws}}
|G_Y-G_Y^{\rm WKB}|
\le\frac{\gamma e^{\gamma/(2M_0)}}{2\pi}
\left[\frac1{2M_0^2}+\frac{N}{M_0^2}+\frac{4c}{N}\right]}.
\]

证明中，n=0 给出括号内 \(1/(2M_0^2)\)，1≤|n|≤N 给出 N/M₀²，剩余正负 n 用 \(\sum_{n>N}n^{-2}\le1/N\) 给出 4c/N。界对两个世界面空间位置和所有更晚 τ 统一，且为 O(γ/M₀)。将 γ 换成 βα′pmax 就得到任意固定 p⁺ 紧区间的统一控制。

至此已控制的是**单个线性玻色 Y 场的全世界面圆周核**。仍没有积分 p⁺，没有加入其他耦合场及物理 BRST 条件，也没有构造目标时空顶角关联函数。不能将此已完成的全圆周求和误写成目标传播核已经完成；也不再把世界面 Fourier 求和本身列作未完成步骤。

## 10. 瞬时目标能隙的候选换算：代数成立，物理算符不等式仍缺

晚期坐标变换允许验证一个有用的条件命题。对相位

\[
-E\mathsf T+k_{\mathsf S}\mathsf S
=Bk_{\mathsf S}X^+
-\frac{E+k_{\mathsf S}}B X^-,
\]

保留 \(p^+=-p_-=(E+k_{\mathsf S})/B>0\)。如果某个受控的瞬时物理态确实满足

\[
E^2-k_{\mathsf S}^2=k_x^2+m_{\rm inst}^2,\qquad
m_{\rm inst}^2\ge0,
\]

则 \(P=Bp^+\) 给出

\[
\boxed{
E=\frac P2+\frac{k_x^2+m_{\rm inst}^2}{2P}
\ge\sqrt{k_x^2+m_{\rm inst}^2}}.
\]

冻结的世界面谐振子的一份激发需要 \(\Delta H_{\rm ws}=\omega_n\ge M\)。因此**如果进一步能证明**合法物理 Hilbert 空间中的 Virasoro/BRST 约束导出

\[
m_{\rm inst}^2\ge C M/\alpha',\qquad C>0,
\]

就会得到目标能隙至少按 \(\sqrt M/\ell_s\) 增大；应是 √M，而不是直接把 M 当作目标质量。

本轮未证明上述前提。随时间变化的 light-cone Hamiltonian、dilaton 对应力张量的改进、正常序常数、真空反作用及物理态投影都要同时处理；不能把冻结世界面振子能量直接代入通常平直弦的质量壳条件。即使瞬时能隙命题成立，它也不自动给非绝热投影或目标延迟核余项。此条件推导只定位下一条需要补齐的算符不等式。

## 11. 文件与验证

新增文件互不改动主维数淬灭实现：

- solver/string_target_probe.py：端点热核、环面指数余项、有理证书、目标能量态数和二维延迟波核。
- solver/worldsheet_quench_bounds.py：out/WKB 模、精确零模、单模和全圆周 Volterra 界。
- experiments/string_target_probe.py：生成三表共 86 行。
- validation/test_string_target_probe.py：6 项测试，含 8/9 空间 Clifford 矩阵、独立整数动量和、低能态数、延迟核 Fourier 变换和 dilaton 酉测度。
- validation/test_worldsheet_quench_bounds.py：4 项测试，含残差正积分、p⁺ 区间界、Hankel Wronskian、延迟核源符号及全圆周解析尾和。
- validation/audit_string_target_probe.py：不导入求解器或生成器，独立重算 30 行热核、20 行谱态数和 36 行世界面模式核。
- results/string_target_heat.csv、results/string_target_states.csv、results/string_target_worldsheet.csv。第三表的 M、γ、时间间隔和核明确属于世界面。

复算：

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.string_target_probe
OPENBLAS_NUM_THREADS=1 python -m unittest validation.test_string_target_probe validation.test_worldsheet_quench_bounds -v
OPENBLAS_NUM_THREADS=1 python -m validation.audit_string_target_probe results
~~~

本轮 10 项测试全通过；独立审计最大热核相对差 2.00×10⁻¹⁵、谱维修正绝对差 8.89×10⁻¹⁶、累计态数相对差 2.23×10⁻¹⁶。36 个世界面模式样例中，独立 Cauchy 解与 WKB 的差均低于解析界，最大“误差/界”为 0.10706。严格的 10⁻⁶ 端点环面界来自正级数与有理不等式；世界面余项来自 Volterra 证明和绝对尾和，均不由浮点采样替代。
