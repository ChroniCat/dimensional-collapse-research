# M5 第十一轮：改进约束、纵向重建与完整玻色圆周的增长能隙

## 0. 本轮结论与适用范围

上轮的条件式 `m_inst² >= C M_ws/α′` 不能直接升级为完整异质弦物理质量定理。本轮把它拆成了可以验证的三个问题，并完成其中两个层次：

1. **原模型的经典约束。** 从 UHE10 的作用量和 null dilaton 改进出发，在所有世界面费米子取零的一致经典子扇区，证明任意满足 level matching 的横向解都有显式的周期纵向补全。圆周平均给出目标 `X⁺` 演化生成元与横向 Hamiltonian 的精确关系。改进项经纵向源方程恰好补上质量势，不能省略。
2. **固定背景中完整 Y 玻色圆周的量子二次型。** 完成全部整数 Fourier 模求和，并证明与 out 真空正交的子空间有随 M 增长的能隙。对固定 γ>0，若

   \[
   M\ge\max\{1,10\gamma,62\gamma^2/5\},
   \]

   则严格有

   \[
   \boxed{Q_{\rm out}(H_Y-E_{\rm out})Q_{\rm out}
          \ge \frac M2 Q_{\rm out}.}
   \]

   这里 `Q_out=1−|0_out><0_out|`，只是 **Y 玻色场的整个圆周 Fock 空间** 的投影；并非完整弦的 BRST 投影。
3. **仍未完成的物理桥。** 尚未构造完整 heterotic 费米子、ghost、GSO 与相互作用 BRST 上同调的共同 Hilbert 空间，也没有把这个二次型变成统一目标时间 `𝕋` 上的传播定理。不能据此把 Y 振子能量、目标瞬时质量以及目标观测能量三者等同。

本文同时给出一个确切警示：`H−<0_out|H|0_out>` 在**整个**单模 Hilbert 空间上通常有负谱。增长能隙成立于明确指定的 out 激发子空间，与该负谱并不矛盾。

所有 M、γ、n 与圆周长度均为世界面量；本文取世界面圆周长 `2π`、`ℏ=1`。目标长度量纲由 α′保留。本文新增推导、证明和代码；原文模型输入列于文末。

## 1. 从原作用量开始

令 `Y=X⁹`，`Zᴵ` 为其他横向坐标。初始目标度规为

\[
ds^2=-2dX^+dX^-+dY^2+\sum_I dZ_I^2,
\qquad
\Phi=\Phi_0+V_-X^-,\qquad V_-=-\frac1{\alpha'\beta}.
\]

[HS07] 的式 (3.1)–(3.7)、(4.3)–(4.5) 给出 dilaton 耦合和超势

\[
W=\sqrt{2/\alpha'}\,\mu e^{\beta X^+}\widetilde\lambda Y,
\]

\[
\mathcal L_{\rm int}
=-\frac{\mu^2}{4\pi\alpha'}e^{2\beta X^+}:Y^2:
+\frac{i\mu}{2\pi}e^{\beta X^+}
 \widetilde\lambda(\psi^Y+\beta Y\psi^+).
\]

`qβ=√2/α′`、`V₋=−q/√2` 固定了上面的改进系数。以下经典引理把所有费米子设为零；这是原场方程的一致限制，不是删去量子异质弦中的费米子。

采用 `∂±=(∂τ±∂σ)/2`。若原文使用相反的世界面时间或交换手征标签，可以交换 ±；下述玻色约束与平均关系不变。在该子扇区，作用量的平直世界面部分为

\[
\mathcal L_B=\frac1{4\pi\alpha'}
\left[-2\dot X^+\dot X^-+2X^{+\prime}X^{-\prime}
+\dot Y^2-Y'^2-M(X^+)^2Y^2
+\sum_I(\dot Z_I^2-Z_I'^2)\right],
\quad M=\mu e^{\beta X^+}.
\]

从 `ΦR/(4π)` 变分得到的改进应力张量是

\[
T_{\pm\pm}=-\frac1{\alpha'}\partial_\pm X\cdot\partial_\pm X
+V_-\partial_\pm^2X^-.
\]

势能不显含于 `T±±` 并不表示它不影响物理能量：势能出现在纵向源方程与 trace 条件。这个结构也可由 [F08] 式 (2.12)–(2.15) 的度规变分独立核对；该文的 bosonic 指数约定不同，不能照抄其 `V₋` 数值。

## 2. `X⁺=aτ` 的经典补全定理

选择

\[
X^+=x_0^++a\tau,\qquad a=\alpha'p^+>0,
\quad\gamma=\beta a,\quad M'=\gamma M.
\]

这里 `p⁺` 是实的圆柱/经典目标动量。它与线性 dilaton 顶角的复平面动量有背景荷位移，见第 4 节。

原模型的玻色方程成为

\[
\ddot Y-Y''+M^2Y=0,\qquad
\ddot Z_I-Z_I''=0,\qquad
\ddot X^--X^{-\prime\prime}=\beta M^2Y^2.
\tag{2.1}
\]

令 `C±=−α′T±±`。约束为

\[
\boxed{C_\pm=-a\partial_\pm X^-
+\frac1\beta\partial_\pm^2X^-
+(\partial_\pm Y)^2+\sum_I(\partial_\pm Z_I)^2=0.}
\tag{2.2}
\]

定义局域横向能量及动量密度

\[
h=\frac12\left[\dot Y^2+Y'^2+M^2Y^2
+\sum_I(\dot Z_I^2+Z_I'^2)\right],
\qquad
j=\dot YY'+\sum_I\dot Z_IZ_I'.
\]

把 (2.1) 代入约束之和，并取约束之差，得到

\[
\boxed{a\dot X^--\frac1\beta X^{-\prime\prime}=h,
\qquad
aX^{-\prime}-\frac1\beta\dot X^{-\prime}=j.}
\tag{2.3}
\]

这一步保留了 dilaton 改进项；若省略它，第一式将错误地缺少 `M²Y²/2`。

### 2.1 任意空间 Fourier 模的显式重建

以 `f_n=(2π)⁻¹∫e^{-inσ}f(σ)dσ` 定义 Fourier 系数。周期纵向补全的必要条件是

\[
j_0=0,
\tag{2.4}
\]

即闭弦 level matching。若它成立，则对每个 `n≠0`，唯一的纵向形状及速度为

\[
\boxed{
X^-_n=\frac{\beta}{\gamma^2+n^2}
\left(h_n+\frac{\gamma}{in}j_n\right),\qquad
\dot X^-_n=\frac{\beta}{\gamma^2+n^2}
\left(\gamma h_n+in j_n\right).}
\tag{2.5}
\]

零模满足 `aẊ⁻₀=h₀`；`X⁻₀` 的加法常数任意。没有实 Fourier 共振分母，因为 `γ²+n²>0`。

**相容性证明。** 记 `P=M²Y²`。横向方程直接给出

\[
\dot h=j'+\gamma P,\qquad \dot j=(h-P)'.
\tag{2.6}
\]

对 (2.5) 第一式求导得到其第二式；再次求导得到
`Ẍ⁻ₙ=−n²X⁻ₙ+βPₙ`。零模也满足同一源方程。于是 (2.5) 同时满足两个 Virasoro 约束和纵向方程，不只是对某一时刻的代数求解。对有限 Fourier 横向数据，所有乘积与重建都完全有限；适当光滑性下可取 Fourier 极限。

### 2.2 不能一般再把 `X⁻` 取成空间常数

取某一时刻

\[
Y=A\cos(n\sigma),\qquad \dot Y=0,
\qquad n\ge1.
\]

它满足 `j₀=0`，而 (2.5) 给出

\[
X^-(\sigma)-X^-_0
=\frac{\beta A^2(M^2-n^2)}{4(\gamma^2+4n^2)}\cos(2n\sigma).
\tag{2.7}
\]

一般 `M≠n` 时，该二倍波数不能为零。因此已固定统一 `X⁺` 时钟后，一般振动弦的 `X⁻` 仍须依赖 σ。本文将 [HS07] §4.2 对轨迹代表的简述限定在与完整约束相容的意义内；不据此断言原论文全部结论失效。上轮只使用统一 `X⁺` 的 Y 模式计算不受影响。

这个区别对目标观测有实际作用：晚期 `𝕋∝X⁻`，所以振动弦上的各点通常不处于同一 `𝕋`。圆周平均动量关系不能自动成为统一目标 `𝕋` 切片上的粒子传播方程。

## 3. 可证明的目标 `X⁺` 能量关系

定义圆周横向 Hamiltonian

\[
H_\perp=\frac1{2\pi\alpha'}\int_0^{2\pi}h\,d\sigma,
\]

以及由原平直目标作用量定义的集体动量

\[
p^+=\frac a{\alpha'},\qquad
P_{X^+}\equiv-p_+=\frac{\langle\dot X^-\rangle_\sigma}{\alpha'}.
\]

圆周平均 (2.3) 消去全导数，严格得到

\[
\boxed{P_{X^+}=\frac{H_\perp}{\alpha'p^+},
\qquad 2p^+P_{X^+}=\frac{2H_\perp}{\alpha'}.}
\tag{3.1}
\]

这是原模型在上述经典扇区的**目标 light-cone 生成元关系**，而非世界面频率的口头换名。`P_X+` 不是守恒能量，因为背景依赖 `X⁺`；这里的等式也不声称其右端已是目标粒子的 Lorentz 不变质量。

一致子扇区中的横向约化量子机械若采用同一参考真空，两态之差的候选对应是

\[
2p^+\,\Delta\langle P_{X^+}\rangle
=\frac2{\alpha'}\Delta\langle H_\perp\rangle.
\tag{3.2}
\]

式 (3.2) 只有在量子约束、真空反项与物理态嵌入也被建立后才是完整弦的关系。本轮的量子正性定理直接作用于其右侧 Y 场部分，不声称已完成左侧的 BRST 构造。

晚期原文的 `ΔG₊₊=α′β²/4`、`ΔV₊=β/4` 来自积分掉重场的真空有效作用量。不能把该 metric correction 直接再次加进仍保留全部重场的 bare Hamiltonian。若另行构造了晚期有效物理 Hamiltonian，则其坐标能量变换还必须使用该有效度规和 dilaton 归一化。

## 4. 背景荷与局部 light-cone 规范的真实条件

`V₋≠0` 时，`X⁺` 不是普通的无背景荷共形标量。由 OPE

\[
T(z)X^\mu(w)\sim
\frac{\alpha'V^\mu/2}{(z-w)^2}+\frac{\partial X^\mu(w)}{z-w}
\]

可见残余重参数变换含 `ε′`。超流在一个手征约定中为

\[
G=i\sqrt{2/\alpha'}\,[\psi\cdot\partial X-\alpha' V\cdot\partial\psi],
\]

所以 `δψ⁺` 也含导数 `α′V⁺∂ε`。[HK07] 式 (2)、(3)、(15) 明确展示了这项；其 light-cone 坐标未除 `√2`，不能直接抄其数值系数。

在线性 dilaton 自由端，顶角平面动量 p 满足

\[
L_0\supset\frac{\alpha'}4(p^2+2iV\cdot p),
\]

可归一化动量为 `k=p+iV`，从而

\[
p^2+2iV\cdot p=k^2+V^2.
\tag{4.1}
\]

这是 e^{-2Φ} 测度对应的背景荷位移；[F08] 附录 A 的 BRST 条件提供独立核对。圆柱的实零模应以 k 标记，而不是把复平面 p 未经变换当作实物理动量。

在圆柱实 `k⁺>0` 下，非零纵向振子与超纵向振子的约束系数分别正比于

\[
k^++\frac{in}{\alpha'\beta},\qquad
k^++\frac{2ir}{\alpha'\beta},
\tag{4.2}
\]

其中 n 为整数，r 为 NS 半整数或 R 整数。它们没有零点。等价的局部规范算子分别含 `γ+∂σ` 和 `γ+2∂σ`，在相应周期/反周期函数空间上可逆。因此本轮没有发现 null dilaton 本身对 `X⁺=aτ, ψ⁺=0` 的局部阻碍；**正确结论是需要改进后的规范变换，并保留纵向约束**。

特别地，在 `ψ⁺=0` 后，超流约束仍含

\[
-\frac a2\psi^-+\frac1\beta\partial\psi^-
+\sum_I\psi^I\partial X^I,
\]

一般不能同时令 `ψ⁻=0`。本轮不把 [HK07] 的 alternative gravitino gauge 当作 superconformal gauge 加 subsidiary light-cone gauge；两者的 ghost 与度规/dilaton Jacobian 不同。

式 (4.2) 是自由端及局部规范可逆性的检查。相互作用中 `X⁻` 不是自由手征场，不能直接沿用自由纵向振子展开来宣布完整 BRST quartet 证明完成。`p⁺=0`、全局规范覆盖、完整物理内积与量子正常序仍须另行处理。

## 5. out 真空减法的负谱反例

对一个标准归一化实振子

\[
\ddot f+\omega^2f=0,\quad
f\dot f^*-\dot ff^*=i,\quad
\omega=\sqrt{n^2+M^2},
\]

在 out 基展开坐标算符，瞬时 Hamiltonian 可写为

\[
H=A(N_{\rm out}+1/2)
+\frac12(Ba_{\rm out}^2+B^*a_{\rm out}^{\dagger2}),
\]

\[
A=|\dot f|^2+\omega^2|f|^2,\qquad
B=\dot f^2+\omega^2f^2,
\qquad A^2-|B|^2=\omega^2.
\tag{5.1}
\]

`A≥ω`，而 `E_out=A/2`。瞬时谱底为 `ω/2`，因此

\[
\boxed{\inf\operatorname{spec}(H-E_{\rm out})=(\omega-A)/2\le0.}
\tag{5.2}
\]

一般非绝热时严格为负。以精确 Hankel 零模、`M=10, γ=1` 为例，`A≈10.0124317362`，上述谱底约为 `−0.0062158681`。这不是数值不稳定，而是两个真空选择不同。

与此同时，out **数态** 的相对能量期望严格满足

\[
\langle N|H|N\rangle-\langle0|H|0\rangle
=NA\ge N\omega\ge NM.
\tag{5.3}
\]

不能把 (5.3) 写成全空间算符不等式 `H−E_out≥MN_out`：pairing 项在一般叠加态上不能丢弃。瞬时真空减法则有真正的 `H−E_inst=ωN_inst≥0`，但其投影随时间变化。

## 6. 指定 out 激发子空间上的正能隙引理

### 6.1 一般真空比较引理

设自伴算符 `K=H−E_inst≥0` 有唯一真空 `|0_inst>`，且

\[
K\ge g(1-|0_{\rm inst}\rangle\langle0_{\rm inst}|),\quad g>0.
\]

取任意归一化参考真空 `|v>`，令 `D=<v|K|v>`。对任意归一化 `ψ⊥v`：

\[
\boxed{\langle\psi|H-\langle v|H|v\rangle|\psi\rangle\ge g-2D.}
\tag{6.1}
\]

**证明。** `1−|<0_inst|v>|²≤D/g`。把 `|0_inst>` 投影到 v 的正交补，得到 `|<0_inst|ψ>|²≤D/g`，于是 `<ψ|K|ψ>≥g−D`。再减去 D 即得结论。这是压缩算符的二次型界，不要求 v 是 H 的本征态。

单模取 `g=ω`、`D=(A−ω)/2`，得 gap `≥2ω−A`。另外 Cauchy 直接给

\[
\langle H-E_{\rm out}\rangle
\ge Ax-|B|\sqrt{x(x+1)},\quad x=\langle N_{\rm out}\rangle,
\]

以及较粗的二次型界

\[
H-E_{\rm out}\ge(A-|B|)N_{\rm out}-|B|/2.
\]

这些关系解释了为什么全谱可有小负值，而指定 out 激发子空间仍可有正 gap。

### 6.2 完整 Y 圆周需要 UV 可求和的真空能差

对实 Y 场，`n=0` 一份实振子，每个 `n≥1` 两份实振子。瞬时总 Hamiltonian 的最低激发能为 M。令

\[
D_{\rm tot}=D_0+2\sum_{n\ge1}D_n,
\qquad D_n=\omega_n|b_n|^2,
\]

其中 `bₙ` 是 out 模相对于瞬时正频基的 Bogoliubov 系数。若该和有限，则可把 (6.1) 推广到完整圆周：

\[
\boxed{Q_{\rm out}(H_Y-E_{\rm out})Q_{\rm out}
\ge(M-2D_{\rm tot})Q_{\rm out}.}
\tag{6.2}
\]

这里的表达可先在有限截止下定义，再用有限 `D_tot` 取极限；只使用真空能**差**，不分别操作两个无穷大的零点能。`Σ|bₙ|²≤D_tot/M` 还确保归一化的压缩真空乘积存在。

直接采用上轮 `Iₙ=O(γ/n)` 的误差界会得到不可求和的粗估计 `Dₙ=O(γ²/n)`。以下通过精确积分中的振荡抵消去掉这个人为 UV 缺口。

## 7. 新的可求和相位抵消界

设

\[
s=\int^\tau\omega dt,\quad z=\sqrt{2\omega}f,
\quad r=\frac{\dot\omega}{2\omega^2}
=\frac{\gamma M^2}{2\omega^3},
\]

\[
Q=\gamma^2(5f_0^2/4-f_0),\quad
f_0=\frac{M^2}{\omega^2},\quad q=\frac Q{\omega^2}.
\]

不要把此处的实比值 `f₀` 与复模式函数 f 混淆。Liouville 方程及 out 边界条件给

\[
z_{ss}+(1+q)z=0,\qquad
z(s)=e^{-is}-\int_s^\infty\sin(t-s)q(t)z(t)dt.
\]

记 `I(s)=∫ₛ∞|q|dt`。上轮已证明 `|z−e^{-is}|≤eᴵ−1`。这里保留正负频组合，得到

\[
\frac{z-iz_s}{2}
=-\frac i2 e^{is}\int_s^\infty e^{-it}q(t)z(t)dt.
\tag{7.1}
\]

将 `z=e^{-it}+v` 分开。自由项 `∫q e^{-2it}dt` 分部积分一次；余项使用 `∫|q|(eᴵ−1)dt=eᴵ−1−I`。于是

\[
\left|\frac{z-iz_s}{2}\right|
\le\frac{|q(s)|+\operatorname{TV}_{[s,\infty)}q}{4}
+\frac{e^I-1-I}{2}.
\tag{7.2}
\]

瞬时负频系数为 `b=[z−i(z_s−rz)]/2`，故

\[
\boxed{|b_n|\le
\frac{|q|+\operatorname{TV}q}{4}
+\frac{e^{I_n}-1-I_n}{2}
+\frac{r_ne^{I_n}}2.}
\tag{7.3}
\]

也可与直接界 `|bₙ|≤eᴵ−1+rₙeᴵ/2` 取较小值。注意 `rₙ` 已含 **1/2**；再由 b 的定义产生最后一项的第二个 **1/2**，否则真空能差会差四倍。

### 7.1 总变差可以显式计算

对 n>0，令 `u=M/n`：

\[
q=\frac{\gamma^2}{n^2}F(u),\qquad
F(u)=\frac{u^2(u^2-4)}{4(1+u^2)^3}.
\]

F 的两个有限正极值在 `u²=5±√21`，两极值绝对值之和为

\[
K=\frac{7\sqrt{21}}{225}=0.1425690216\ldots.
\]

沿 u 单调增加的未来轨迹，有

\[
|q|+\operatorname{TV}q\le\frac{2K\gamma^2}{n^2}.
\tag{7.4}
\]

更紧值只需把当前 F、之后经过的极值及终点 0 的绝对差相加。n=0 时 `q=γ²/(4M²)` 单调降为零，故该量恰为 `γ²/(2M²)`。

上轮的精确残差积分和界为

\[
I_n=\frac\gamma{4n}\int_{M/n}^\infty
\frac{u|u^2-4|}{(1+u^2)^{5/2}}du
\le\frac{c\gamma}{n},\quad
c=\frac{1+2/\sqrt5}{6},\qquad I_0=\frac\gamma{4M}.
\]

由于 `eᴵ−1−I≤I²eᴵ/2`，(7.3) 的高模行为是

\[
|b_n|=O(\gamma^2/n^2+\gamma M^2/n^3),
\quad D_n=O(\gamma^4/n^3+\gamma^2M^4/n^5).
\]

因此完整圆周真空能差可求和；这里无需假设高 n 的粒子产生恰为零。

### 7.2 有限项加解析尾项

选整数 `N≥max(1,M)`，令

\[
A_N=\frac K2+\frac{c^2e^{c\gamma/N}}4,
\qquad B_N=\frac{e^{c\gamma/N}}4.
\]

对 n>N，`ωₙ≤√2 n`，并可使用

\[
|b_n|\le A_N\frac{\gamma^2}{n^2}
+B_N\frac{\gamma M^2}{n^3}.
\]

结合 `(x+y)²≤2(x²+y²)` 及两个积分尾和，得到

\[
\boxed{
2\sum_{n>N}D_n
\le\frac{2\sqrt2 A_N^2\gamma^4}{N^2}
+\frac{\sqrt2 B_N^2\gamma^2M^4}{N^4}.}
\tag{7.5}
\]

有限项逐项使用 (7.3)，加 (7.5) 即为代码中的 `D_bound`。这不是将高模删除；所有未显式求和的模均由解析尾项覆盖。

例如 `M=10, γ=1, N=10`：有限部分上界的浮点值为 `0.0837461589`，尾项上界为 `0.0944160182`，故完整公式给出的 gap 下界约为 `9.6436756458`。这些小数是解析界的普通浮点评估，不宣称它们本身为区间算术证书。增大截止只会改进计算精度需求，不改变模型。

## 8. 不依赖浮点的持续增长证书

固定 γ>0，令 `M≥max(1,10γ)`、`N=ceil(M)`。对有限的 `|n|≤N`，可用统一

\[
\epsilon=\gamma/M\le1/10,\quad
\delta=e^{\epsilon/4}-1,\quad
d=2\delta+(\epsilon/2)e^{\epsilon/4}
\le\frac{40}{39}\epsilon.
\]

于是 `Dₙ≤ωₙd²/4`。由 `N≤2M`、`2N+1≤5M` 得

\[
\sum_{|n|\le N}D_n
\le\frac{2000\sqrt5}{1521}\gamma^2
<\frac{4500}{1521}\gamma^2.
\]

另一方面 `K<1/7, c<1/3, e^{cγ/N}≤30/29`，因此 `A_N<11/100`、`B_N<3/10`。利用 `√2<3/2`，尾项小于

\[
\left(\frac{363}{10^6}+\frac{27}{200}\right)\gamma^2.
\]

以下比较完全是有理数运算：

\[
\frac{4500}{1521}+\frac{363}{10^6}+\frac{27}{200}
<\frac{31}{10}.
\]

所以 `D_tot≤31γ²/10`，再用 (6.2) 得

\[
Q_{\rm out}(H_Y-E_{\rm out})Q_{\rm out}
\ge\left(M-\frac{31\gamma^2}{5}\right)Q_{\rm out}.
\]

当

\[
M\ge\max\{1,10\gamma,62\gamma^2/5\}
\tag{8.1}
\]

时，右侧至少为 `M/2`。由于 M 随 X⁺ 单调指数增长，该条件一旦达到，此后持续成立。若 `0<p⁺≤p_max⁺`，用 `γ_max=βα′p_max⁺` 代入 (8.1) 即可给整个受限动量族的共同门槛；不声称对无界全部 p⁺ 有统一有限门槛。

**这个结果补上的是什么？** 上轮只有模式/传播核的世界面误差估计。本轮还得到完整 Y 玻色场、正确 out 激发投影与 UV 求和后的增长二次型下界。它比“冻结谐振子频率变大”更强，但仍没有跨过第 0 节第三项的完整物理投影问题。

## 9. 对原候选目标质量命题的最终裁定

| 命题 | 本轮状态 |
|---|---|
| 原模型经典 `T±±` 可忽略 dilaton improvement | 错；会漏掉质量势并错误处理纵向形状 |
| `V₋≠0` 必然禁止 `X⁺=aτ,ψ⁺=0` | 未发现此局部障碍；正确 FP/BRST 系数无实零点 |
| 一般振动弦还可令 `X⁻` 无 σ 依赖 | 不可一般成立；(2.7) 是明确反例 |
| 经典平均目标生成元由 `H⊥/(α′p⁺)` 给出 | 在本文一致经典扇区证明成立 |
| `H_Y−E_out` 在完整 Y Fock 空间为正 | 错；(5.2) 给负谱 |
| `Q_out(H_Y−E_out)Q_out` 有完整圆周增长 gap | 成立；(8.1) 以后至少 `M/2` |
| 异质弦完整物理 `m_inst²≥CM/α′` | 尚未证明；不能把 Y 投影换名为 BRST 投影 |
| 已有统一目标 `𝕋` 时间的降维传播核 | 尚未构造 |

若未来在相同正常序/真空约定下证明 (3.2) 的物理算符版本，并证明 Y 的 out 激发子空间正确嵌入完整物理态，那么 (8.1) 将给**相对** light-cone 能量平方尺度 `2p⁺ΔP_X+≥M/α′`。这清楚定位剩余桥梁；并不先行把它写成绝对目标粒子质量，也不自动给目标 `𝕋` 观测量的传播界。

## 10. 实现和独立验证

- `solver/lightcone_constraints.py`：纵向 Fourier 重建、直接改进约束、相位抵消界、全圆周真空能差尾项和统一门槛。
- `experiments/lightcone_constraints.py`：分别积分横向与纵向源方程，输出 27 行约束数据和 12 行全圆周 gap 数据。
- `validation/test_lightcone_constraints.py`：6 项测试。包括直接源方程演化与约束保持、二倍波数反例、有限 Fock 矩阵对负谱/正交 gap 的检验、mpmath 虚阶 Hankel 的独立抽查、总变差积分、长尾求和和有理常数证书。
- `validation/audit_lightcone_constraints.py`：不导入 solver，以独立正积分复算保存表中的有限项，核对完整解析尾项、约束残差、行数与 LF。
- `results/lightcone_constraints.csv`、`results/lightcone_bosonic_gap.csv`：全部使用 LF。

虚阶 Hankel 检验采用 `H²_{iν}(x)=[J_{−iν}(x)−e^{−πν}J_{iν}(x)]/sinh(πν)` 的稳定形式；生产界不使用精确 Hankel 数值。选定非零空间模的源方程积分，直接 `T±±` 余项最大约 `1.1×10⁻¹²`，纵向重建与独立演化的差约 `10⁻¹⁴`。数值验证支持符号证明，未替代完整 BRST 构造。

复算：

```sh
python -m experiments.lightcone_constraints
python -m unittest validation.test_lightcone_constraints -v
python -m validation.audit_lightcone_constraints
```

## 11. 一手资料

- **[HS07]** S. Hellerman and I. Swanson, *A Stable Vacuum of the Tachyonic E8 String*, [arXiv:0710.1628](https://arxiv.org/abs/0710.1628)。模型作用量、null dilaton、精确淬灭与一圈背景改变量。
- **[HS06]** S. Hellerman and I. Swanson, *Dimension-changing exact solutions of string theory*, [hep-th/0612051](https://arxiv.org/abs/hep-th/0612051)。§2.2 与 §3 的经典轨迹、异质弦作用量和重模激发的纵向反作用。
- **[HK07]** P. Hořava and C. A. Keeler, *Closed-String Tachyon Condensation and the Worldsheet Super-Higgs Effect*, [arXiv:0709.2162](https://arxiv.org/abs/0709.2162)。局部超对称的 dilaton 导数项与 alternative gauge 的 Jacobian；本文没有将该 alternative gauge 与 superconformal light-cone subsidiary gauge 混用。
- **[F08]** A. R. Frey, *Backreaction in Closed String Tachyon Condensation*, [arXiv:0805.0570](https://arxiv.org/abs/0805.0570)。式 (2.12)–(2.15) 的改进应力张量与附录 A 的线性 dilaton BRST 条件，用作独立核对；其弱 tachyon 有效场论不能当成本模型强淬灭区的完整量子答案。
