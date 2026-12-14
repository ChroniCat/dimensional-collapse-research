# 独立审查 · HE9 的六维 spectator 环面紧致化

审查对象是本轮所选的延伸：以 [Hellerman–Swanson, arXiv:0710.1628](https://arxiv.org/abs/0710.1628) 的 UHE10→HE9 解为起点，将 $X^3,\ldots,X^8$ 六个旁观方向作普通周期识别。原来的维数淬灭机制及其九维终态属于该论文；本记录推导选定紧致化的后果，未声称重新发现该机制。通用维数淬灭构造另见作者更早的 [hep-th/0612051](https://arxiv.org/abs/hep-th/0612051)。

本审查使用 0710.1628 的费米子、GSO 和 $\mathbb Z_2^5$ 电流代数约定。固定矩形 $T^6$、$B_{ij}=0$、无 Wilson 线、无 Scherk–Schwarz 条件、无环面平移与 GSO／内部 orbifold 的绑定。dilaton 方向和被淬灭的 $X^9$ 不紧致化。改变这些条件必须重新审查。

## 1. 因子化与精确性

原相互作用只含 $X^+,X^9,\psi^+,\psi^9,\widetilde\lambda$；$X^3,\ldots,X^8$ 与对应的右运动费米子不进入相互作用。把自由 spectator 的连续零模积分改成整数动量、绕数和，并不改变其局域 OPE、中心荷、振子配分函数或相互作用图。因此重场的定向传播图和世界面单圈终止性质不变，既有的全 $\alpha'$ 结论在这个张量因子构造中保留。

每个圆的动量为
$$
 p_{Li}=\frac{n_i}{R_i}+\frac{w_iR_i}{\alpha'},\qquad
 p_{Ri}=\frac{n_i}{R_i}-\frac{w_iR_i}{\alpha'},\qquad
 n_i,w_i\in\mathbb Z.
$$
于是
$$
 \frac{\alpha'}4(p_L^2-p_R^2)=n\cdot w\in\mathbb Z.
$$
这给出偶自对偶 $\Gamma_{6,6}$ 格的平移识别；$T$ 变换相位为整数，$S$ 变换由 Poisson 求和与原自由零模因子的替换配合实现。特别地，不能只向非紧致配分函数乘一个未规定 $\tau_2$ 归一化的格和就声称已检查模不变性：应把六个非紧致零模因子替换成六个紧致 boson 配分函数，保留振子及 ghost 因子。常见的模不变格和记号是 $\Gamma_{6,6}=\tau_2^3\sum q^{\alpha'p_R^2/4}\bar q^{\alpha'p_L^2/4}$。

内部 $\mathbb Z_2^5$ 各扭曲 sector 都乘同一个 spectator 因子，原有模变换相位和 GSO 投影不变。此处“扭曲 sector”指构造 $E_8$ 电流代数的内部费米子扭曲，不是额外引入的环面反射或半平移。规范格与环面格不混合是此论证的关键限制。

这是全 $\alpha'$ 的世界面背景陈述，不是所有 string genus 阶数或整个强耦合区的完成。把世界面图的单圈精确与目标时空弦圈级数的单圈／全圈结果混同，会超出证明。

## 2. 从振子配分函数重建截距

下面从原文 §5.1 的振子内容重算，不借用临界十维的截距数值。HE9 在去除再参数 ghost 与 superghost 后有每侧 7 个 boson 振子、右侧 7 个实费米子、左侧 31 个实费米子。将其中六个 boson 紧致化不删除它们的振子，因此这些数目不变。

一个实 boson 的真空 $q$ 指数是 $-1/24$，实 NS 费米子是 $-1/48$，实 R 费米子是 $+1/24$；由 $\eta$ 及 $\vartheta/\eta$ 的首项直接得到。NS→R 改变一个实费米子的真空指数 $+1/16$。每个非平凡 $\mathbb Z_2^5$ 元素翻转 16 个左费米子，所以产生的指数改变量恰好为 1。

定义 $e_L=N_L+E_{L0}$、$e_R=N_R+E_{R0}$，其中 $N_{L,R}\ge0$ 为相应 sector 的振子激发级数。四类真空指数为

| sector | $E_{L0}$ | $E_{R0}$ | 推导 |
|---|---:|---:|---|
| NS，内部 untwisted | $-15/16$ | $-7/16$ | 左 $-7/24-31/48$；右 $-7/24-7/48$ |
| NS，内部 twisted | $+1/16$ | $-7/16$ | 左侧在上一行加 1 |
| R，内部 untwisted | $1$ | $0$ | 左 $-7/24+31/24$；右 $-7/24+7/24$ |
| R，内部 twisted | $0$ | $0$ | 16 个左 R 费米子改成 NS，左侧减 1 |

这些是规范化可归一扰动的质量谱约定。已包含 spacelike linear dilaton 对 NS 规范化谱的效应；不要再给所有 sector 统一附加一个 $V^2$，因为最低 R 态质量为零。NS 的标准重力振子态有 $(N_L,N_R)=(1,1/2)$，从而 $e_L=e_R=1/16$，重现 $M^2=1/(4\alpha')$，可作为约定交叉检查。

对剩余非紧致方向的规范化实动量定义 $M^2=-k_{\rm noncompact}^2$。物理态满足
$$
 \boxed{M^2=p_L^2+\frac4{\alpha'}e_L
              =p_R^2+\frac4{\alpha'}e_R,\qquad
 e_L-e_R+n\cdot w=0.}
$$
内部扭曲改变 $E_{L0}$，并不改变 $n,w$ 为整数。零绕数时，level matching 与未紧致 HE9 相同，质量只增加 $\sum_i n_i^2/R_i^2$，因此继承其无 tachyon 性。

## 3. 保守的全振子绕数界

取左右质量壳条件的平均，而不是单独对 $p_L$ 作估计。后者可因动量与绕数抵消，不能下界为绕数能量。
$$
 M^2=\sum_i\left(\frac{n_i}{R_i}\right)^2
       +\sum_i\left(\frac{w_iR_i}{\alpha'}\right)^2
       +\frac2{\alpha'}(N_L+N_R+E_{L0}+E_{R0}).
$$
表中最小的 $E_{L0}+E_{R0}$ 为 $-11/8$，故即使暂不利用任何投影，仍有
$$
 \boxed{\alpha'M^2\ge
       \sum_i(w_iR_i/\sqrt{\alpha'})^2-\frac{11}{4}.}
$$
代码使用 $-3$ 是有效的更松下界；先前讨论的 $-4$ 也有效。非零整数 $w$ 至少有一个分量绝对值不小于 1，所以 $R_{\min}>\sqrt3\sqrt{\alpha'}$ 已满足代码的严格正质量充分条件，而 $R_{\min}>2\sqrt{\alpha'}$ 是再保守的选取。这些是充分条件，不是临界半径。

这项界控制全部振子层与任意整数动量，而不是有限绕数扫描。一个有限格点扫描只能核对实现，不能代替上述全局不等式。

## 4. 更强的推论：选定无混合环面对任意正半径均无 tachyon

在本记录的严格限制下，可以使用内部投影和 level matching，去掉上一节的充分半径门槛。以下是对原谱结构的推论，不是 0710.1628 原文声称已经完成的环面分类。

**R sector。** 两种内部 sector 都有 $e_R\ge0$，因此 $M^2=p_R^2+4e_R/\alpha'\ge0$。

**NS，内部 twisted。** 有 $e_L\ge1/16$，因此 $M^2\ge1/(4\alpha')$，与半径无关。

**NS，内部 untwisted。** 右运动 NS 激发满足 $N_R\in\frac12\mathbb Z_{\ge0}$。若 $N_R\ge1/2$，则 $e_R\ge1/16$，也有 $M^2\ge1/(4\alpha')$。余下只能是 $N_R=0$。此时 level matching 为
$$
 N_L-\frac12+n\cdot w=0,
 \qquad N_L=\frac12-n\cdot w.
$$
因为 $n\cdot w$ 为整数，$N_L$ 必须是非负半奇整数。$N_L=1/2$ 的唯一左运动候选是单个 $\widetilde\lambda^A_{-1/2}$。31 个 $\widetilde\lambda^A$ 对 $\mathbb Z_2^5$ 都是非平凡 character，故每一个都被至少一个内部投影排除；被淬灭的中性 $\widetilde\lambda$ 已不在 HE9 Hilbert 空间中。于是 $N_L\ge3/2$，给出 $e_L\ge9/16$，质量更不可能为负。

综上，指定环面上的全部物理 NS 态都满足
$$
 \boxed{M_{\rm NS}^2\ge\frac1{4\alpha'},\qquad
        M_{\rm R}^2\ge0,\qquad R_i>0.}
$$
我们在证明中有意允许比实际 GSO 子空间更多的激发；继续施加投影只能删除态，不会制造新的负质量态。此结论依赖以下两个不可省略的事实：环面不改变内部投影，以及 $n\cdot w$ 是整数。引入 Wilson 线或 shift-orbifold 后，电荷投影、动量格与 level matching 会耦合，以上推理不能照搬。

“任意半径无 tachyon”并不意味着任意半径下同一实验能量都只看到两个大空间方向。宏观二维实验还要求分辨率远大于六个圆的尺度，或能量低于对应 KK／绕数阈值；若半径很大，KK 态自然变轻。

## 5. 后期坐标、中心荷及统一弱耦合区域

记 $\ell_s=\sqrt{\alpha'}$、$q\beta=\sqrt2/\alpha'$。后期 lightcone 部分的度量与 dilaton 梯度为
$$
 G_{ab}=\begin{pmatrix}\alpha'\beta^2/4&-1\\-1&0\end{pmatrix},
 \qquad V_a=\left(\beta/4,-q/\sqrt2\right),
 \qquad a,b\in\{+,-\}.
$$
直接求逆给
$$
 V^2=\frac1{4\alpha'},\qquad 6\alpha'V^2=\frac32.
$$
$X^9$ 加相应费米子在左右每侧各移除 $3/2$ 的中心荷，dilaton 在每侧补回 $3/2$，故最后仍是 $(c_L,c_R)=(26,15)$。紧致 spectator 保留局域场内容，因此不参与此中心荷差额。

设
$$
 B=\frac{\beta\ell_s}2,\quad A=\frac1B,\quad
 T=AX^-,\quad S=BX^+-AX^-.
$$
由于 $AB=1$，
$$
 -dT^2+dS^2=-2dX^+dX^-+\frac{\alpha'\beta^2}4(dX^+)^2,
$$
并且
$$
 \Phi=\Phi_0+\frac S{2\ell_s},\qquad
 M_{\rm ws}=\mu\exp\left[\frac{2(T+S)}{\ell_s}\right].
$$
因此固定 $S$ 的后期观察者具有恒定 $g_s=e^\Phi$，而被淬灭方向的世界面质量参数持续增大。不存在“晚期时间一长就必然在每个位置强耦合”的障碍。

对 $S\in[S_{\min},S_{\max}]$，选择 $\Phi_0+S_{\max}/(2\ell_s)$ 足够负，使整个区域的耦合持续弱；对任意指定的世界面质量门槛 $M_*$，
$$
 T\ge\frac{\ell_s}{2}\log\frac{M_*}{\mu}-S_{\min}
$$
保证整个区域的 $M_{\rm ws}\ge M_*$，并在后续全部时间成立。$M_{\rm ws}$ 不是未经规范说明便能识别为实验室目标时空能量的量；代码正确地将二者区分。

该坐标表示针对后期有效背景，有限 $X^+$ 仍有被积分掉重场产生的高维数算子。它也没有消除 $S\to+\infty$ 的强耦合端。固定弱耦合区域只是原背景的一部分，不自动成为与强耦合区隔绝的完整时空；若给该区域添加反射边界或新的端帽，必须另解边界理论。

## 6. 半径参数不是普通无质量可归一 modulus

普通 $T^6$ 的常数半径是背景 CFT 的连续参数，通常不能由单值坐标变换消除。紧致化后不能逐字照搬未紧致 HE9 的“没有任何模参数”说法。但参数族的存在与可归一、零质量传播扰动是不同问题。

取一个物理环面形状／半径极化 $\chi$，例如以降维后的 shifted dilaton 为独立场时的 $\delta\log R_i$。在固定背景的二次 NS 作用量中，其动能有正系数并带权
$$
 I_\chi=-\frac C2\int dT\,dS\,dx\ e^{-2\Phi_3}
               \eta^{ab}\partial_a\chi\partial_b\chi,
 \qquad C>0,
 \quad \Phi_3=\mathrm{const}+vS,\quad v=\frac1{2\ell_s}.
$$
这里 $\Phi_3=\Phi_9-\tfrac14\log\det G_{ij}$，背景常数环面使其梯度仍为 $v$。定义规范化场 $\psi=e^{-\Phi_3}\chi$，在无边界的完整 $S\in\mathbb R$ 上积分分部，得到
$$
 I_\chi=-\frac C2\int dT\,dS\,dx\left[(\partial\psi)^2+v^2\psi^2\right].
$$
更精确地，空间算子
$$
 L_\chi=-e^{2\Phi_3}\partial_S(e^{-2\Phi_3}\partial_S)-\partial_x^2
$$
定义在加权空间 $L^2(e^{-2\Phi_3}dSdx)$。幺正映射 $\chi\mapsto e^{-\Phi_3}\chi$ 把它化为
$$
 -\partial_S^2-\partial_x^2+v^2,
$$
其标准完整空间自伴实现具有谱 $[v^2,\infty)$。所以环面半径、形状等 NS 零 KK 模的规范化线性扰动仍有 $M^2\ge1/(4\alpha')$，不是无质量传播的 radion。非零 KK 动量只增加正项，与第 4 节的完整弦谱结论相容。

常数背景变形 $\chi=\chi_0$ 对应 $\psi=e^{-\Phi_3}\chi_0$，其 $S$ 方向范数
$$
 \int_{-\infty}^{\infty} e^{-2vS}|\chi_0|^2dS
$$
在弱耦合端 $S\to-\infty$ 已经发散，故不属于上述可归一 Hilbert 空间。半径背景族是真实存在的，但其切向量是非归一背景变更；不能将之称作普通质量零的动力学模。最低 R 费米子仍可无质量，所以“NS 扰动有正间隙”也不能写成“全部低能自由度都有正间隙”。

这段论证针对完整非紧致 dilaton 方向的标准无边界线性谱。若把 $S$ 截成有限区间、加入 brane 或选新边界条件，常数物理半径扰动可能成为可归一态，谱也会改变。弱耦合 patch 的观察论证并没有授权这种额外截断。

最后，环面参数在树级／精确世界面背景中的可变性不证明弦圈修正下的势仍平坦。紧致化会改变弦圈配分函数和低能红外行为，因此原 HE9 的高 genus 讨论不能未经计算直接推广为这一 $2+1$ 大维有效理论的全量子稳定性。当前严谨结论是选定背景的模不变性、全 $\alpha'$ 淬灭、树级物理无 tachyon 谱与可归一 NS 质量间隙。

## 7. 对本轮代码的审读结论

`solver/string_quench.py` 的 `late_frame`／`inverse_frame`、`central_charge` 与 `uniform_worldsheet_gate` 符合第 5 节公式。`oscillator_mode` 解的是规范固定后的世界面零空间波数振子方程；Bessel 渐近给出的作用量极限 $\mathrm{rate}(c_1^2+c_2^2)/\pi$ 与其能量定义一致。`late_state` 的宽度是单位归一谐振子的 RMS，不能未经还原动能归一化直接称为目标 $X^9$ 的绝对物理宽度。

`winding_bound` 的 $-3$ 证书由第 3 节严格推出，但不是全部谱的精确最小质量。负的下界只代表此粗界不够强，不代表有 tachyon；第 4 节的投影论证在当前无混合假设下给出更强结果。中心荷数字、有限格点扫描、Bessel 数值吻合都不能单独证明完整 string background 的一致性；一致性在本记录中由明确的原理论与 spectator 因子构造承担。
