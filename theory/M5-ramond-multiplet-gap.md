# 第十一轮附录：完整辅助 Ramond 重多重态的持续增长能隙

## 1. 结论与边界

本附录把 [M5-lightcone-constraints.md](M5-lightcone-constraints.md) 的完整 Y 玻色圆周能隙，推广到固定 null-tachyon 背景、选定世界面时钟下的全部重多重态

\[
Y+(\psi^Y,\widetilde\lambda).
\]

采用普通周期 Y 和整数 Ramond 费米模式，世界面圆周长 `2π`，`M=μe^{γτ}>0`。两个实手征费米子合成一个 massive Majorana 系统。**这里只构造这个重子系统的辅助 Fock 空间；没有加入 GSO、BRST、ghost、电流代数或 spacetime genus 反作用。** 本结果不覆盖 NS 边界条件，也不建立完整物理弦质量定理。

令 `Q_out` 为整个重多重态的 out 真空正交投影。证明：

\[
\boxed{
M\ge\max\{1,10\gamma,82\gamma^2/5\}
\quad\Longrightarrow\quad
Q_{\rm out}(H_{\rm heavy}-E_{\rm out})Q_{\rm out}
\ge\frac M2 Q_{\rm out}.}
\tag{1.1}
\]

该条件一旦达到，此后持续成立。新增关键步骤是费米 out 真空相对于瞬时真空的全圆周能量差满足

\[
\boxed{D_F\le\gamma^2\qquad
(M\ge\max\{1,10\gamma\}).}
\tag{1.2}
\]

其 UV 尾由两次分部积分给出可求和的解析上界，没有使用大 n 数值拟合。

## 2. 原模型输入、Ramond 模计数与零模

[0710.1628 式 (4.3)–(4.5)](https://arxiv.org/abs/0710.1628) 的二次耦合，在选定 `ψ⁺=0` 后使 `ψY` 与 `λ̃` 形成同一质量 M 的左右实费米系统。如何实施这个规范以及不能丢弃的纵向约束，已在主约束文件第 4 节限定。这里直接研究该固定背景二次子系统。

对一个正整数动量 n，费米 `+n,−n` 对的瞬时能谱为

\[
-\omega_n,\quad0,\quad0,\quad+\omega_n,
\qquad \omega_n=\sqrt{n^2+M^2}.
\]

其中偶宇称真空与双占据态组成会混合的二态块；两个单占据态属于另外的奇宇称扇区。不是每个 n 只有两个 Fock 态。若 out 真空相对于瞬时基的配对系数为 b，则每个 ±n 粒子的占据均为 `|b|²`，每一对的真空能量差是

\[
D_{F,n}=2\omega_n|b_n|^2.
\tag{2.1}
\]

实 Y 在每个 n>0 有 cos/sin 两份实振子，瞬时零点能之和为 `+ωₙ`；Majorana 动量对的真空能为 `−ωₙ`。因此在同一整数模截止下，两者逐项抵消。

Ramond 零模有两份实费米生成元，合成一个复费米振子：

\[
H_{F,0}=M(c_0^\dagger c_0-1/2),\qquad
H_{B,0}=M(a_0^\dagger a_0+1/2).
\]

它们的零点能同样抵消；首次激发各需 M。对 `M>0` 选定质量符号后，费米零模本征方向不随时间变化，因此 out 与瞬时费米零模真空相同，`D_F,0=0`。这不是在质量零的无限过去指定了一个唯一 Ramond 初态；那里有零模简并，初态准备仍需另外规定。

上述模式计数使瞬时辅助重系统 Hamiltonian 非负，真空唯一，且完整圆周的首次激发能为 M。周期费米与周期玻色共同截止下的零点抵消，并不表示完整弦的 metric/dilaton 真空改变量或 BRST 正常序常数也已经被处理。

## 3. 瞬时本征基中的精确 SU(2) 方程

一个非零动量对可在常数基变换后表示为

\[
i\dot\Psi=\begin{pmatrix}M&k\\k&-M\end{pmatrix}\Psi,
\qquad k>0.
\tag{3.1}
\]

它与 [M5-state-transfer.md](M5-state-transfer.md) 第 9 节的精确 Whittaker 系统一致；本附录不需要用 Whittaker 渐近式证明 UV 界。

定义

\[
\omega=\sqrt{k^2+M^2},\qquad
\theta=\arctan(k/M),\qquad \dot s=\omega.
\]

以半角实旋转

\[
R(\theta)=\begin{pmatrix}
\cos(\theta/2)&-\sin(\theta/2)\\
\sin(\theta/2)&\cos(\theta/2)
\end{pmatrix}
\]

对角化 (3.1)，并写成

\[
\Psi=R(\theta)
\begin{pmatrix}A(s)e^{-is}\\B(s)e^{is}\end{pmatrix}.
\]

精确方程为

\[
A_s=q(s)e^{2is}B,\qquad
B_s=-q(s)e^{-2is}A,\qquad
q=\frac{\theta_s}{2}=-\frac{\gamma kM}{2\omega^3}.
\tag{3.2}
\]

归一化保持 `|A|²+|B|²=1`。选择正能 out 边界条件 `A(∞)=1,B(∞)=0`，则当前的负能量混合幅度恰为 `|b_inst,f|=|B(s)|`，且

\[
B(s)=\int_s^\infty q(t)e^{-2it}A(t)dt.
\tag{3.3}
\]

这里的 prime/subscript s 均表示相位 s 导数，而非世界面 τ 导数。该区分决定以下所有 γ、ω 与 1/2 系数。

令 `u=M/k`，则

\[
q=-\frac\gamma{2k}\frac{u}{(1+u^2)^{3/2}},\qquad
\frac{ds}{du}=\frac{k\sqrt{1+u^2}}{\gamma u}.
\]

由此得到两个精确量：

\[
q_{\max}=\frac\gamma{3\sqrt3 k},\qquad
J(s):=\int_s^\infty q(t)^2dt
=\frac\gamma{12k}(1+u^2)^{-3/2}
=\frac{\gamma k^2}{12\omega^3}.
\tag{3.4}
\]

`|q|` 先升后降，仅在 `u=1/√2` 达峰，随后降为零。

## 4. 一次分部积分与全未来幅度界

对 (3.3) 分部积分，利用 `A_s=q e^{2is}B` 和 `|A|≤1`，得到

\[
|B(s)|\le\frac{|q(s)|+\operatorname{TV}_{[s,\infty)}q}{2}
+\frac12\int_s^\infty q(t)^2|B(t)|dt.
\tag{4.1}
\]

由于 `(|q|+TV q)/2≤q_max`，对整个未来取上确界，若 `k>γ/24`，有

\[
\sup_{t\ge s}|B(t)|
\le\frac{\gamma/(3\sqrt3 k)}{1-\gamma/(24k)}.
\tag{4.2}
\]

特别地，`k≥γ` 时

\[
B_*\le C_*\frac\gamma k,\qquad
C_*:=\frac{24}{23\cdot3\sqrt3}<\frac14.
\tag{4.3}
\]

这个估计本身不足以使能量加权的全圆周和收敛。它将作为下一次分部积分中反馈项的控制，而不是最终 UV 尾界。

## 5. 二次分部积分给出可求和 UV 上界

在第一次分部积分产生的 `∫e^{-2it}q'(t)A(t)dt` 中再做一次分部积分，得到

\[
|B(s)|\le\frac{|q(s)|}{2}
+\frac{|q'(s)|+\operatorname{TV}_{[s,\infty)}q'}4
+B_*\left[\frac14\int_s^\infty|qq'|dt+\frac12J(s)\right].
\tag{5.1}
\]

由于 q、q′ 在未来降为零，边界项存在；q′、q″ 的绝对积分有限。所有被估计的反馈项都来自精确 SU(2) 方程，未设 `A=1`。

显式计算相位导数：

\[
q'=-\frac{\gamma^2}{2k^2}G(u),\qquad
G(u)=\frac{u(1-2u^2)}{(1+u^2)^3}.
\]

G 的两个有限正极值在

\[
u^2=\frac{11\pm\sqrt{97}}{12}.
\]

其正极大值小于 `1/5`，负极小值绝对值小于 `1/6`。这些是可直接核验的根式不等式；测试用 `9.848²<97<9.85²` 的有理包围证明，不使用极值的浮点拟合。因而

\[
|q'|+\operatorname{TV}q'\le\frac{11\gamma^2}{30k^2},
\qquad
\int_s^\infty|qq'|dt\le q_{\max}^2=\frac{\gamma^2}{27k^2}.
\tag{5.2}
\]

代入 (4.3)、(5.1)，在 `k≥γ` 时有

\[
|B(s)|\le\frac{\gamma kM}{4\omega^3}
+\left[\frac{11}{120}
+\frac14\left(\frac1{24}+\frac1{108}\right)\right]
\frac{\gamma^2}{k^2}.
\]

方括号严格小于 `1/8`，且 `k/ω³≤1/k²`。因此

\[
\boxed{|b_{\rm inst,f}(k)|
\le\frac{\gamma M/4+\gamma^2/8}{k^2},\qquad k\ge\gamma.}
\tag{5.3}
\]

于是 `2ω|b|²=O(k^{-3})` 可求和。这一步解决的是能量加权 UV 尾，不能仅以非加权 `Σ|b|²` 收敛代替。

## 6. 低模式的局部界与整个费米圆周

若 `M/k≥1/√2`，则未来 `|q|` 单调下降。此时 (4.1) 的首项恰为 `|q(s)|`，同一上确界论证给出

\[
\boxed{|b_{\rm inst,f}(k)|
\le\frac{\gamma kM/(2\omega^3)}{1-\gamma k^2/(24\omega^3)}}
\tag{6.1}
\]

只要求分母为正。

以下令 `M≥max(1,10γ)`、`N=floor(M)`。所有 `1≤n≤N` 都满足局部单调条件，且分母至少 `239/240`。用 `ωₙ≥M` 和

\[
\sum_{n=1}^Nn^2=\frac{N(N+1)(2N+1)}6\le M^3
\]

得到有限低段

\[
\sum_{n=1}^N2\omega_n|b_n|^2
\le\frac12\left(\frac{240}{239}\right)^2\gamma^2.
\tag{6.2}
\]

高段 `n>N` 有 `n>M≥10γ`、`ωₙ≤√2n`，故 (5.3) 给

\[
\boxed{\sum_{n>N}2\omega_n|b_n|^2
\le\frac{\sqrt2(\gamma M/4+\gamma^2/8)^2}{N^2}.}
\tag{6.3}
\]

由于 `N≥M/2`、`γ/M≤1/10`、`√2<3/2`，该尾项进一步小于 `1323γ²/3200`。最后用完全有理数比较

\[
\frac12\left(\frac{240}{239}\right)^2+\frac{1323}{3200}<1
\]

得到 (1.2)：`D_F≤γ²`。Ramond 零模没有遗漏；其贡献已在第 2 节证明为零。

可计算的紧界使用有限段逐项的 (6.1)，加上完整尾项 (6.3)。例如 `M=10,γ=1,N=10`，有限段上界的浮点值约 `0.0634390148`，尾项约 `0.0974481533`，总上界约 `0.1608871681`。这些小数是解析界的普通浮点评估，未宣称为区间认证。

## 7. 与 Y 玻色圆周合并

主约束文件已经证明，在相同参数范围内

\[
D_B\le\frac{31}{10}\gamma^2.
\]

玻色和费米系统在这个辅助二次模型中是张量积。共同 out 真空是其乘积，瞬时基态能量逐模抵消；out 真空相对于瞬时真空的能量差相加：

\[
D_{\rm heavy}=D_B+D_F\le\frac{41}{10}\gamma^2.
\]

先采用共同整数模截止，再取极限。两个真空能差的可求和界确保这一步有定义；并非从两个独立无穷常数形式相减。

完整瞬时重系统满足

\[
H_{\rm inst}\ge M(1-|0_{\rm inst}\rangle\langle0_{\rm inst}|).
\]

应用主文件的真空比较引理，得到

\[
Q_{\rm out}(H_{\rm heavy}-E_{\rm out})Q_{\rm out}
\ge\left(M-\frac{41}{5}\gamma^2\right)Q_{\rm out}.
\tag{7.1}
\]

这即给出 (1.1)。对任意固定 `0<p⁺≤p_max⁺`，可将 `γ_max=βα′p_max⁺` 代入门槛，得到该动量族的共同晚期阈值。没有对无界全部 p⁺ 宣称同一有限阈值。

若采用较紧的逐模界，`M=10,γ=1` 的完整重多重态 gap 下界约为 `9.3219013097`；保守的统一半 gap 证书则从 `M≥16.4` 开始。两者分别承担指定参数的较紧评估与所有更晚时刻的统一保证。

### 7.1 有限能量态的选择界

上述结论还能转成一个直接的状态界。令
\(K=H_{\rm heavy}-E_{\rm inst}\ge M Q_{\rm inst}\)，
\(D=\langle0_{\rm out}|K|0_{\rm out}\rangle\)。两个秩一真空投影满足

\[
\|P_{\rm inst}-P_{\rm out}\|
=\sqrt{1-|\langle0_{\rm inst}|0_{\rm out}\rangle|^2}
\le\sqrt{D/M}.
\]

若归一化态 \(\psi\) 属于 K 的二次型域、瞬时重场能量期望不超过 E，则

\[
\|Q_{\rm out}\psi\|\le\|Q_{\rm inst}\psi\|
+\|(P_{\rm inst}-P_{\rm out})\psi\|
\le\sqrt{E/M}+\sqrt{D/M}.
\]

因此在 \(M\ge\max(1,10\gamma)\) 时，

\[
\boxed{\langle Q_{\rm out}\rangle_\psi
\le\min\left\{1,
\frac{(\sqrt E+\sqrt{41/10}\,\gamma)^2}{M}\right\}.}
\tag{7.2}
\]

对密度矩阵可将同一三角不等式作用于 \(Q\rho^{1/2}\) 的 Hilbert–Schmidt
范数，得到相同结论。固定 E 与 γ 时，这个上界趋于零。
若还张量一个轻扇区，将真空投影写成 \(P_{\rm heavy}\otimes I_{\rm light}\)
即可复用同一证明，允许任意轻态及重轻纠缠。

这说明**一族保持有界瞬时重场能量的态**会越来越接近 out 真空通道。
它不保证任意给定初态在酉演化中保持该能量界；已有 out 激发可随 M 增长而变得
越来越昂贵。本节 E 仍是辅助重系统的能量，不是未经构造的 BRST 物理目标能量。

## 8. 这项延伸仍未证明什么

- 零点能抵消发生在相同整数模计数的辅助重系统。NS 半整数模式会改变计数与 Casimir 项，本附录不把 Ramond 结论原样移植过去。
- `Q_out` 选出与整个辅助重多重态真空正交的状态。它不是 BRST 上同调中的物理投影；GSO 还可能关联重、轻和电流代数扇区。
- `H_heavy−E_out` 在整个 Hilbert 空间仍可有小负谱；正性结论针对上述压缩子空间，不意味着任意初态会自动进入真空。
- 固定背景、统一世界面 `X⁺` 时钟的结果，尚未成为目标 `𝕋` 时钟上的传播定理，也未证明自洽引力和全 genus 背景保持。

本附录确实补齐了一个原先缺少的环节：持续增长 gap 不再只对 Y 玻色场成立，而已对同频整数 Ramond 重多重态的**所有圆周模式**成立，并正确包含费米 UV 尾与 Ramond 零模。

## 9. 文件与验证

- `solver/ramond_multiplet_gap.py`：费米单模界、完整 Majorana 圆周能差及与 Y 玻色场合并后的 gap。
- `experiments/ramond_multiplet_gap.py`：`run(output=None)`，CLI 支持 `--output`；生成 12 行 LF CSV。
- `validation/test_ramond_multiplet_gap.py`：4 项测试，使用独立 Whittaker 模、正积分与总变差、CAR Fock 矩阵计数、有理常数证书及完整尾界。
- `validation/audit_ramond_multiplet_gap.py`：`audit(folder=None)`，CLI 支持 `--folder`，独立复算保存表的费米有限和、解析尾和与总 gap 算术。
- `results/ramond_multiplet_gap.csv`。

复算：

```sh
python -m experiments.ramond_multiplet_gap
python -m unittest validation.test_ramond_multiplet_gap -v
python -m validation.audit_ramond_multiplet_gap
```
