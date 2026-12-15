# 第十一轮：把持续降维的三个门槛分别闭合

日期：2026-12-15。基线为远端 main 的
`29f5bac9448dd2c93220f84a90fd2d7bd4ecdbdcf2ea41fbbdcd2ca089bb8332`。
本轮延续已授权的研究和提交，不重建或改写第十轮历史。

## 本轮实际完成了什么

第十轮已经有 Casimir 捕获、弦维数淬灭端点、世界面 Volterra 控制和端点目标探针。
最关键缺口是：世界面重模式的控制如何成为物理目标传播，以及初态是否能进入轻通道。
本轮没有把这些不同问题压缩成一个未经证明的“质量变大即维数消失”。

完成四项相互衔接但适用范围不同的工作：

1. 原 UHE10 一致经典扇区的完整纵向重建；固定背景完整 Y 玻色圆周及辅助 Ramond 重多重态的增长能隙。
2. 指定自由重场初态的精确 in/out 变换、真空权重及零模条件。
3. 四维目标 Dirac 场中具有自然零点能抵消的轻态分支，以及全部未来的二维传播界。
4. 两个弦端点中，紧时间/紧空间支持的局域场响应及其可重复实验、条件误差预算。

## 1. 原模型的经典物理桥

在原 null dilaton 背景中，令 \(X^+=a\tau\)、\(a=\alpha'p^+>0\)、\(\gamma=\beta a\)。
保留改进应力张量，纵向约束变为

\[
a\dot X^--\beta^{-1}X^{-\prime\prime}=h,\qquad
aX^{-\prime}-\beta^{-1}\dot X^{-\prime}=j.
\]

周期解要求 \(j_0=0\)。此条件成立后，对每个 \(n\ne0\)，

\[
X^-_n=\frac{\beta}{\gamma^2+n^2}
\left(h_n+\frac{\gamma j_n}{in}\right),\qquad
\dot X^-_n=\frac{\beta}{\gamma^2+n^2}(\gamma h_n+in j_n).
\]

横向局域守恒方程验证该重建同时满足纵向源方程和两个 Virasoro 约束。
圆周平均给出真实的经典目标 light-cone 生成元关系

\[
P_{X^+}=H_\perp/(\alpha'p^+).
\]

质量势来自 dilaton 改进项和纵向源方程的结合，省略改进会漏项。一般振动弦的
\(X^-\) 仍依赖圆周位置；因此这个平均关系尚不是统一晚期目标时间的传播方程。

## 2. 量子全圆周的增长能隙

用 out 真空定义的减法不是全空间正性：单模的
\(\inf\operatorname{spec}(H-E_{\rm out})=(\omega-A)/2\)
一般为负。可用的正确命题是 out 真空正交子空间上的压缩二次型。

若瞬时 Hamiltonian 有 gap \(g\)，参考真空在其上的能量 excess 为 \(D\)，则

\[
Q_v(H-E_v)Q_v\ge(g-2D)Q_v.
\]

本轮对全部圆周模式完成了 \(D\) 的求和。关键新步骤是在 Volterra 积分中保留
振荡相位并分部积分，得到

\[
|b_n|=O(\gamma^2/n^2+\gamma M^2/n^3),\qquad
D_n=O(\gamma^4/n^3+\gamma^2M^4/n^5).
\]

这样消除了旧粗界的人为 UV 对数发散，有限截止之外还有解析尾项。
用精确有理数比较证明：

\[
M\ge\max\{1,10\gamma,62\gamma^2/5\}
\implies Q_{\rm out}(H_Y-E_{\rm out})Q_{\rm out}\ge\tfrac M2Q_{\rm out}.
\]

这是完整实 Y 玻色场的 Fock 空间结论，不限于采样模式。本轮随后继续纳入费米伙伴，
完成了下一节的重多重态扩展；完整异质弦的 ghost、GSO、BRST 物理内积仍需继续，
不能只改定理名称。

### 2.1 本轮追加闭合：完整辅助 Ramond 重多重态

[新增附录](../theory/M5-ramond-multiplet-gap.md)在同一背景与整数周期边界下处理
\(Y+(\psi^Y,\widetilde\lambda)\)。正整数的费米动量对有四个 Fock 态，瞬时能谱
为 \((-\omega,0,0,+\omega)\)；每对的 out 真空能差是 \(2\omega|b_F|^2\)。
Ramond 零模是一份复费米振子，\(M>0\) 时本征方向不转动，真空能差为零。

对瞬时 SU(2) 基的精确方程做两次分部积分，得到

\[
|b_F(n)|\le\frac{\gamma M/4+\gamma^2/8}{n^2},\qquad n\ge\gamma.
\]

结合低模的局部单调界，证明完整费米和 \(D_F\le\gamma^2\)，故

\[
D_{\rm heavy}=D_B+D_F\le\frac{41}{10}\gamma^2.
\]

同一整数模截止下的瞬时 B/F 零点能逐项抵消，瞬时最低激发为 M。真空比较引理给

\[
\boxed{M\ge\max\{1,10\gamma,82\gamma^2/5\}
\implies Q_{\rm out}(H_{\rm heavy}-E_{\rm out})Q_{\rm out}\ge\tfrac M2 Q_{\rm out}.}
\]

样例 \(M=10,\gamma=1\) 的更紧解析公式给 gap 下界的浮点评估约为 9.3219013097。
无需浮点评估的统一半 gap 证书从 \(M\ge16.4\) 开始。该附录仍限于辅助 Ramond
重 Fock 空间，尚未实施 GSO/BRST，也没有覆盖 NS spin structure。

进一步利用两个真空投影的夹角，任意瞬时重场能量期望不超过 E 的归一化态满足
\(\langle Q_{out}\rangle\le\min\{1,(\sqrt E+\sqrt{41/10}\gamma)^2/M\}\)。
这给出有限能量态族趋近轻通道的条件界；它没有承诺一个任意初态的能量会自动有界。

## 3. 能否进入轻态：精确权重

对每个 \(n\ne0\) 的指定早期 in 真空，

\[
|B_n|^2=(e^{2\pi |n|/\gamma}-1)^{-1},\qquad
P_\perp=\prod_{n\ge1}(1-e^{-2\pi n/\gamma}).
\]

正整数的 cos/sin 两个实振子已正确计数。Euler 乘积尾项和 eta 模变换提供双侧
截断界及大 \(\gamma\) 渐近。\(\gamma=1,10,100\) 的概率分别约为
0.998129、0.236804、\(4.27892\times10^{-11}\)。这些概率针对一个明确定义的
辅助初态，不是所有初态中某种默认“比例”。

零模在无限早过去没有可归一化的质量零基态。若有限 \(z_i=M_i/\gamma>0\)
准备瞬时基态，则

\[
N_0=\frac{\pi z_i}{8}|H_1^{(2)}(z_i)-iH_0^{(2)}(z_i)|^2,
\qquad P_0=(1+N_0)^{-1/2}\sim\sqrt{2\pi z_i}.
\]

共同有限初态与“零模有限、非零模 in 真空”的混合准备分开处理。前者也已给出
完整圆周正权重和解析 \(O(N^{-1})\) log 尾界。

费米伙伴的 Whittaker 解独立给
\(N_f=(e^{2\pi k/\gamma}+1)^{-1}\)。指定整数非零模的联合真空权重相乘，
不会因零点能抵消而变成 1。奇宇称初态还有完全零的真空投影反例，故持续束缚
本身不构成任意态的冷却或耗散机制。

## 4. 完成一个真实目标场演化的全部未来界

取四维目标 Dirac 质量剖面 \(m(u,Y)=\Omega_0e^{\beta u}Y\)。在 \(p>0\)
光前扇区，约束分量可精确消去；演化分量满足

\[
i\partial_u\phi=\frac{D^2}{2p}\phi,\qquad
D=k\sigma_1-i\sigma_2\partial_Y+\sigma_3m,
\]

\[
D^2=(k^2-\partial_Y^2+m^2)I+\sigma_1m_Y.
\]

\(\sigma_1=-1\) 分支自动产生
\(-\partial_Y^2+\Omega^2Y^2-\Omega\)，其基态质量平方严格为零；其他横向模
的瞬时质量平方为 \(2n\Omega\)。这把零点能抵消连接到了一个实际的一阶目标场
方程，没有手工假设所有振子都变重之后仍会留下无质量场。

精确 Hankel 高斯解、相位圆盘界和等距嵌入证明：若
\(\epsilon_0=\beta p_{\max}/\Omega(u_0)\le1/10\)，则

\[
\|W_0(u)^*U(u,u')W_0(u')-U_{2+1}(u,u')\|
\le\frac65\epsilon_0\qquad(u\ge u'\ge u_0).
\]

这个范数是守恒光前 good-component 范数；固定 \(p\) 带在 \(v\) 上非局域。
完整四分量由约束重建，不能未经解释把同一个界搬到普通等时四分量 \(L^2\)。

\(\beta=1,p_{\max}=2,\Omega(u_0)\ge240\) 给永久 1% 界。独立 Riccati 初值
演化、Bessel 基本矩阵和原一阶 Dirac 残差核验均通过。

### 源与引力检查没有省略

固定平直时空中，\(\varphi=\Omega(u)Y/g,\Psi=0\) 是无势标量–Yukawa 理论的
一个经典解，因为 \(\Box\varphi=0\)。但它不是有限总能量的局域初态，轴上应力
\(T_{00}=\Omega^2/(2g^2)\) 增长。恢复非零 \(G\) 后，要求的曲率相对横向尺度
按 \(G\Omega/g^2\) 增长。简单 pp-wave 的 \(R_{YY}=0\) 与源要求的正值矛盾。

因此本轮得到的是有完整控制的目标场低维通道，以及其自然的自旋来源；尚未得到
含引力、自主、有限能量初态可以永久产生真正空间维数消失的理论。

## 5. 只用有限因果区域区分端点

在两端各自正确的惯性切片上，选内部 \(T^6\) 零模的 canonical massless Dirac
局域场。空间球包半径 \(a\)、时间半宽 \(\delta\)、间距 \(L\)、延迟 \(T\)
满足 \(T-2\delta>L+2a\) 时：

\[
A_3=0,\qquad A_2>0.
\]

这是完整局域 CAR 核的符号校准传递幅度，保留正负频率；不是正能量紧支撑
单粒子波包，也不是探测概率。默认协议 \((a,\delta,L,T)=(1,1/2,4,8)\) 给
\(A_2\simeq0.00542613675\)，严格解析下界约为 0.00291376474。

两端 KK 泄漏范数至多 0.02，局域 Hermitian 势范数至多 \(10^{-5}\) 时，仍有

\[
|A_3|\le0.00049,\qquad\operatorname{Re}A_2\ge0.00242259923.
\]

实验所需 diamond 的 \(S\) 范围固定，故 stationary free endpoint 内可任意晚
重复同一有限实验。没有用这个有限依赖域定理断言未知过去状态或全部量子圈与强端
永远解耦。弱耦合因子也没有被直接当作已计算的自能误差。

## 6. 验证、文件与下一跳

五个新增核心模块有 31 项测试，另复跑直接依赖的 4 项旧 Volterra 测试，合计
35 项通过。联合保存数据审计覆盖 20 表、323 行；20 张表和 1 张数值图均完成
隔离目录逐字节重建。数值图的 4 组来源与范围分开标示。重建入口及 manifest：

```bash
python -m unittest validation.test_lightcone_constraints validation.test_ramond_multiplet_gap validation.test_quench_state_transfer validation.test_local_dimension_probe validation.test_null_waveguide validation.test_worldsheet_quench_bounds -q
python -m experiments.round11 --output reproduced11 --jobs 4
python -m validation.audit_round11 reproduced11 --compare-with results --write-report
```

所有解析界都有推导；浮点表格的独立一致性不冒充区间算术。交叉审阅记录位于
[round11-review.md](../validation/round11-review.md)。精确待续条件位于
[round11-checkpoint.md](round11-checkpoint.md)。
