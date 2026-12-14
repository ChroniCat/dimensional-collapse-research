# 第十轮：闭弦快子凝聚与一个大空间方向的持续退出

## 结论和来源范围

已发表的弦论中存在比“物体压薄”更接近本项目目标的机制：**dimension quenching，维数淬灭**。本轮采用 Hellerman–Swanson 的 UHE10 → HE9 精确世界面解作为基础，再检验六个旁观空间方向的普通环面紧致化。由此得到一个有明确条件的模型：**三个大空间方向 → 两个大空间方向**，被消去的方向原来是非紧致的。

原始机制、UHE10 与 HE9 理论及其投影并非本仓库发现。文献输入为：

- S. Hellerman, I. Swanson, [Dimension-changing exact solutions of string theory](https://arxiv.org/abs/hep-th/0612051), JHEP 09 (2007) 096，尤其异质弦部分。
- S. Hellerman, I. Swanson, [A stable vacuum of the tachyonic E8 string](https://arxiv.org/abs/0710.1628)，§4 的维数变化解与 §5 的 HE9 谱。

本轮新增的是对目标维数的具体选取、环面各绕数扇区的无快子检查、固定弱耦合区域中的持续性判据，以及可复现的代数和模式演化核验。这里的“精确”指文献模型的世界面 α′ 修正；不是对现实宇宙、任意物体或全局非微扰量子引力的证明。

## 1. 选择会消失的非紧致方向

令初始目标时空坐标为

$$
(X^+,X^-,X^2,Y=X^9)\times(X^3,\ldots,X^8),
\quad X^\pm=(X^0\pm X^1)/\sqrt2.
$$

只对六个旁观坐标作识别

$$
X^i\sim X^i+2\pi R_i,\quad i=3,\ldots,8.
$$

取矩形 $T^6$、零 $B$ 场、零 Wilson 线及普通周期条件；不引入 Scherk–Schwarz 扭转，也不把平移与 GSO 投影绑定。快子和 dilaton 都独立于这六个方向。世界面作用量里的六个自由坐标可直接取商；其振子中心荷不变，零模求和换成常规 $\Gamma_{6,6}$ 动量–绕数格。原有局部顶角、传播子的空向结构与量子修正不因此改变。

因此，文献的目标时空维数变化与这组周期识别相容：

$$
\mathbb R^{1,3}\times T^6
\longrightarrow
\mathbb R^{1,2}\times T^6
\quad\text{（晚期世界面理论）}.
$$

这里总空间维数为 $9\to8$；大空间方向为 $3\to2$。六个隐藏方向没有消失。这个计数必须同时报告，不能把该构造说成完全没有额外方向的四维理论定理。

## 2. 机制来自横向自由度变重及其反作用

使用文献 §4 的输入

$$
\Phi=\Phi_0-\frac q{\sqrt2}X^-,\quad
q\beta=\frac{\sqrt2}{\alpha'},\quad
T(X)=\sqrt{\frac2{\alpha'}}\,\mu e^{\beta X^+}Y.
\tag{1}
$$

快子超势使世界面上的 $Y,\psi^Y,\widetilde\lambda$ 获得随 $X^+$ 指数增长的质量参数

$$
M(X^+)=\mu e^{\beta X^+}.
\tag{2}
$$

势的零点是 $Y=0$。在 $X^+\to+\infty$ 的低能世界面终态，这组重场退出。与此同时，积分掉重场产生

$$
\Delta V_+=\frac\beta4,\qquad
\Delta G_{++}=\frac{\alpha'\beta^2}{4}.
\tag{3}
$$

不能只删除一个坐标而忽略 (3)。直接计算得到

$$
\widehat V_+=\frac\beta4,\quad
\widehat V_-=-\frac1{\alpha'\beta},\quad
\widehat G^{+-}=-1,\quad
\widehat G^{--}=-\frac{\alpha'\beta^2}{4},
$$

$$
\widehat V^2
=-2\widehat V_+\widehat V_-
  -\frac{\alpha'\beta^2}{4}\widehat V_-^2
=\frac1{4\alpha'},\qquad
6\alpha'\widehat V^2=\frac32.
\tag{4}
$$

右移动的一个实玻色子和一个实费米子失去 $3/2$ 中心荷；左移动对应组合也失去 $3/2$。Dilaton 在两侧分别补回 $3/2$，所以总中心荷仍为 $(26,15)$。这不是把一致性条件当作额外假设补上，而是具体重场反作用的结果。忽略度量修正会算出错误的中心荷。

## 3. 固定弱耦合区域中可以一直持续

式 (3) 的晚期二维空向度量为

$$
ds^2=-2dX^+dX^-+\frac{\alpha'\beta^2}{4}(dX^+)^2.
$$

设 $\ell_s=\sqrt{\alpha'}$，作变量变换

$$
B=\frac{\beta\ell_s}{2},\quad A=\frac1B,\qquad
\mathsf T=AX^-,\quad \mathsf S=BX^+-AX^-.
\tag{5}
$$

利用 $AB=1$ 可直接核验

$$
ds^2=-d\mathsf T^2+d\mathsf S^2,\qquad
\widehat\Phi=\widehat\Phi_0+\frac{\mathsf S}{2\ell_s},\qquad
M=\mu\exp\!\left[\frac{2(\mathsf T+\mathsf S)}{\ell_s}\right].
\tag{6}
$$

因此固定 $\mathsf S$ 的未来观察者有恒定弦耦合 $g_s=e^{\widehat\Phi}$，同时重场质量参数不断增加。维数退出不要求这条观察者世界线必然在晚期进入强耦合。

更精确地，对固定区域 $\mathsf S\in[S_-,S_+]$，若

$$
e^{\widehat\Phi_0+S_+/(2\ell_s)}\le g_{\max}\ll1,
$$

则这一区域在全部未来时间内保持弱耦合。给定任何固定的**世界面**质量门槛 $M_c>0$，

$$
\mathsf T\ge\frac{\ell_s}{2}\log\frac{M_c}{\mu}-S_-
\quad\Longrightarrow\quad
M(\mathsf T,\mathsf S)\ge M_c
\quad\text{并对所有未来时间成立。}
\tag{7}
$$

这给出在指定晚期区域的统一、永久门槛。$M$ 不是已经标定成实验室能量的目标时空质量；不能把 (7) 直接换成“某个 eV 探针此时看不到第三维”。有限时刻还存在重场，严格的坐标自由度退出是渐近终态。全空间的 $\mathsf S\to+\infty$ 仍有强耦合区，(7) 没有解决其非微扰完成。弱耦合观测区域并不与强端因果隔离；局部 $g_s$ 恒定本身不能证明全部未来的物理传播不依赖未知强端状态或边界条件。

## 4. 紧致化会不会重新引入快子？

需要检查新出现的绕数态，而不能只重复未紧致 HE9 的无快子结论。这里给出对上述普通矩形 $T^6$ 的直接谱检查。

令

$$
p_{Li}=\frac{n_i}{R_i}+\frac{w_iR_i}{\alpha'},\qquad
p_{Ri}=\frac{n_i}{R_i}-\frac{w_iR_i}{\alpha'},
\quad n_i,w_i\in\mathbb Z.
$$

记 $e_L=N_L+E_{L0}$、$e_R=N_R+E_{R0}$。在文献使用的规范化、可正规化态的质量约定下，物理态满足

$$
\mathcal M^2=p_L^2+\frac4{\alpha'}e_L
              =p_R^2+\frac4{\alpha'}e_R,
\qquad e_L-e_R+n\cdot w=0.
\tag{8}
$$

七个横向实玻色子、七个右实费米子与三十一个左实费米子的零点能给出：

| 扇区 | $E_{L0}$ | $E_{R0}$ |
|---|---:|---:|
| NS，未扭曲 | $-15/16$ | $-7/16$ |
| NS，$\mathbb Z_2^5$ 扭曲 | $+1/16$ | $-7/16$ |
| R，未扭曲 | $1$ | $0$ |
| R，扭曲 | $0$ | $0$ |

每个实玻色子贡献 $-1/24$，NS 实费米子 $-1/48$，R 实费米子 $+1/24$。非平凡左扭曲把十六个实费米子的周期性翻转；上表由这些数值直接相加。

**推论：对所有 $R_i>0$，这组普通紧致化的 HE9 后态没有快子。**

- R 扇区有 $e_R\ge0$，由 (8) 得 $\mathcal M^2\ge0$。
- 扭曲 NS 扇区有 $e_L\ge1/16$，故 $\mathcal M^2\ge1/(4\alpha')$。
- 未扭曲 NS 若 $N_R\ge1/2$，同样有 $e_R\ge1/16$。
- 剩下 $N_R=0$。能级匹配强迫 $N_L=1/2-n\cdot w$ 是非负半奇整数。$N_L=1/2$ 只可能是一个左实费米子激发；HE9 的三十一个费米子每个均被某个 $\mathbb Z_2^5$ 投影排除。下一个可能值为 $N_L\ge3/2$，于是 $e_L\ge9/16>0$。

这覆盖全部整数动量和绕数，不是有限枚举。关键是动量格的普通整数匹配和原有投影；加入 Wilson 线、平移扭曲或改变自旋条件后必须重做证明。

另有不依赖最后一步投影细节的保守检查：左右平均 (8) 得

$$
\alpha'\mathcal M^2\ge
\sum_i\left(\frac{w_iR_i}{\ell_s}\right)^2-\frac{11}4
\ge\sum_i\left(\frac{w_iR_i}{\ell_s}\right)^2-3.
\tag{9}
$$

选择演示半径 $R_i=4\ell_s$ 后，每个非零绕数态的这个松下界已至少为 13。零绕数态继承母理论的匹配，并只增加非负 KK 动量能。脚本中的 728 个绕数样本只是 (9) 实现的检查，不是对无穷谱的证明。

## 5. 已有横向激发不会免费转化成完整二维物体

在世界面 light-cone 规范里，令 $X^+=\alpha' p^+\tau$，$\gamma=\beta\alpha'p^+>0$。零空间波数的经典横向模式满足

$$
\ddot y+\mu^2 e^{2\gamma\tau}y=0,\qquad
z=\frac\mu\gamma e^{\gamma\tau},\qquad
y=c_1J_0(z)+c_2Y_0(z).
\tag{10}
$$

由 Bessel 渐近式，$|y|$ 的包络按 $M^{-1/2}$ 衰减，但

$$
\frac{\mathcal E}{M}\to
\frac\gamma\pi(c_1^2+c_2^2),\qquad
\mathcal E=\frac12(\dot y^2+M^2y^2).
\tag{11}
$$

非零激发的能量随 $M$ 增大，而不是跟着厚度一起消失。完整弦约束使带这些激发的弦被推向运动前沿；进入终态内部的弦必须处在被消去模式的基态。这一点与原文的状态分析一致。

因此，本机制不承诺把任意三维物体完整地保存在二维终态。基态宽度、非零激发的演化、目标时空物体的信息与组成是不同问题，不能混为同一个动画。

## 6. 已闭合与仍需解决的部分

已经得到一个**指定理论中的持续大空间维数减少机制**：明确的快子超势、匹配中心荷的反作用、可正规化谱无快子的晚期背景、普通 $T^6$ 下的大空间计数，以及固定弱耦合区域中的持续性。独立审查见 [string_quench_review.md](../validation/string_quench_review.md)。

尚未解决的是：

1. 从现实四维真空或标准模型出发，如何产生这样的相变；母 UHE10 本身有快子，其物质谱不是现实标准模型。
2. 在有限目标时空时间真正去掉一个坐标，而非渐近退出；有限 $X^+$ 的重场仍存在。
3. 对全局强耦合区的非微扰完成，以及紧致后时空弦圈修正的完整自洽解。世界面 α′ 精确性不自动等于这些结论。
4. 任意普通物体通过相变时的信息、能量和可存活状态；式 (11) 已说明不能假定横向激发自动无损消失。
5. 更一般紧致化、边界条件及大扰动下的终态选择；无快子不等于所有非线性/非微扰稳定性都已证明。

六个半径可标记不同全局背景；不能据此声称所有半径均被势固定。沿非紧 dilaton 方向的可正规化半径扰动与恒定全局半径变更有不同范数条件，详见独立审查。本轮随后在 [目标时空探针](M5-target-space-probe.md) 中建立了端点费米子热核、态数与传播观测，并给出有限时间的世界面模式及指定圆周核误差界；仍未把后者提升为有限过渡阶段的物理目标时空传播核，不能直接把世界面质量参数当作实验室能标。

## 复现

```bash
python -m experiments.string_quench
python -m unittest validation.test_string_quench -q
```

代数的中心荷恒等式使用精确有理数检查；经典模式另用 ODE 求解与 Bessel 闭式解比较。两类计算均不是对整个弦论的计算机形式化证明。
