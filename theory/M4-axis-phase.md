# M4：静态无核的严格证书与例外模的辛边界检查（第八轮）

## 1. 本轮闭合的问题

本轮沿用第六、七轮的同一作用量和同一 $\ell=1$ 正则轴解。第七轮常数切片谐波、圆周波数 $j=0$ 的静态响应只有数值行列式证据；本轮将其升级为 **有完整端点基底、全阶余项界和精确有理区间的无核证明**。

同时，对上一轮导致 ordinary Friedrichs 域障碍的慢 Lie 方向，构造五个局部规范不变量，并计算本模型的 Iyer–Wald 表面形式。它相对于一个明确的标量伙伴类具有零辛配对和零有限时间外端通量。这一步不把该辅助 Friedrichs 域偷偷改成完整物理相空间，也没有完成全部渐近相空间或全部例外谐波分类。

| 问题 | 本轮结果及范围 |
|---|---|
| 常数 $Y,j=0$、轴光滑、固定源、BF 无对数的静态核 | 严格为零；精确连接证书见第 2–4 节 |
| 嵌入谐波是否局部纯 Lie | 五个完整的局部线性规范不变量，适用于有限半径内部 |
| 第七轮慢 $|j|=1$ Lie 方向的辛边界项 | 对第 6 节指定的伙伴类与 bulk potential，边界配对及有限时间通量为零 |
| 完整渐近相空间、混合/其他扇区、大边界轨道的荷 | 尚未完成 |
| 全部 $j\ne0$ 常数谐波、完整线性或非线性稳定性 | 尚未证明 |

## 2. 将常数扇区约束严格化为五维系统

记

$$
R=e^X=\sinh\rho,\quad x={R^2\over1+R^2},\quad h=1-x,
\quad m=xh,\quad x'=2m,\quad w'=\sqrt{m/2}.
$$

固定背景、势函数和原方程见 [第七轮 §2、§6](M4-axis-exceptional.md)。对常数 $Y$、$j=0$，取同一基底共形代表

$$
\delta g_{AB}=2\chi g_{AB},\qquad
\delta g_{ij}=2\psi g_{ij},\qquad \delta w=w'V.
$$

角场方程及第二 Einstein 约束先给出 $D'=0$；固定角场源再给出 $D=0$。这里未用 ordinary 谐波退化后消失的混合方程。

上一轮的三条二阶方程是

$$
\begin{aligned}
\psi''&=-4x\psi'-2m\psi+4x\chi+2xmV,\\
V''&=-2hV'+8mV-2\psi'-4x\chi,\\
\chi''&=-\psi''-2x\psi'-mV'-2mhV+2x(1+x)\chi.
\end{aligned}
$$

剩余 Einstein 约束可解为

$$
\chi'=2\chi-{\psi'\over x}-h\psi-mV+{h\over2}V'.
$$

令 $P=\psi'/x$、$W=V'/x$，$F=(\chi,\psi,V,P,W)^T$，便得到

$$
\boxed{F'=M(x)F,\qquad
M(x)=\begin{pmatrix}
2&-h&-m&-1&m/2\\
0&0&0&x&0\\
0&0&0&0&x\\
4&-2h&2m&-2(1+x)&0\\
-4&0&8h&-2&-4h
\end{pmatrix}.}
$$

在 $0<x<1$，这与原受约束系统等价：第二、三行恢复 $\psi'=xP,V'=xW$；第四、五行恢复 $\psi'',V''$；对第一行求导并代入其余四行，恰恢复原 $\chi''$，没有新增方程或丢失的约束。原方程满足约束的解也逐行满足此系统。轴光滑的偶径向振幅满足 $\psi',V'=O(x)$，所以除以 $x$ 没有排除光滑解。

直接四维 Ricci 与物质方程的独立 jet 测试另外核验了此等价关系；无核结论不依靠这些浮点残差，而依靠以下精确连接构造。

## 3. 两端允许空间是完整的三维与二维空间

### 3.1 轴端

写 $M=M_0+M_1x+M_2x^2$。方程为 $2x(1-x)F_x=M(x)F$，属于正则奇点系统。轴指标矩阵 $M_0/2$ 满足

$$
\det(\lambda I-M_0/2)=\lambda^4(\lambda+2),\qquad
\dim\ker M_0=3.
$$

因此完整的五维局部解空间包含三个解析正则解、一个零指标 Jordan 对数支和一个 $x^{-2}$ 奇支。后两支的度量或场的 Cartesian 组合不光滑，轴条件排除它们。正则奇点展开穷尽局部解，不存在另一个在轴无限阶归零的非零解。

这种排除不是只看辅助变量发散：零指标 Jordan 链可取本征向量 $(1,0,0,2,-2)$ 和广义向量 $(0,-2,0,0,1)$，于是 $\chi$ 本身含 $\log x$。$-2$ 指标的首向量为 $(0,0,0,0,1)$，意味着 $W\sim x^{-2}$，由 $V_x=W/(2h)$ 得 $V\sim-1/(2x)$，实际物质扰动 $\delta w=w'V$ 也奇异。

三个正则解以以下 $F(0)$ 归一化：

$$
e_\chi=(1,0,0,2,-2),\quad
e_\psi=(0,1,0,-1,\tfrac12),\quad
e_V=(0,0,1,0,2).
$$

### 3.2 外端

改用 $z=h=1-x$，指标矩阵为 $-M(1)/2$，且

$$
\det(\lambda I+M(1)/2)=\lambda^3(\lambda^2-\lambda-1),
\qquad\dim\ker M(1)=2.
$$

全部五个局部分支为：两个零指标本征支、一个零指标 Jordan 对数支，以及 $h^{\alpha_\pm}$，其中

$$
\alpha_\pm={1\pm\sqrt5\over2}.
$$

零指标的两个本征向量是纯 $\psi_0$ 和纯 $V_0$；广义向量 $(0,0,0,0,-2)$ 满足 $[-M(1)/2]q=(0,0,1,0,0)$，所以对数支确实在 $V$ 中含 $\log h$，对应物质场的 BF 对数系数。

本轮明确沿用上一轮静态问题的边界选择：固定领先切片度量代表、固定角场源、排除 radion 增长支、BF 临界场取无对数支。它们依次排除零指标的 $\psi_0$ 源、已经置零的 $D$、$\alpha_-<0$ 支和 BF 对数支。剩余两个允许解为

$$
F_{\rm BF}(h)=\sum_{n\ge0}b_nh^n,\qquad b_0=(0,0,1,0,0),
$$

$$
F_+(h)=h^\alpha\sum_{n\ge0}d_nh^n,\quad
\alpha={1+\sqrt5\over2},\quad
d_0=(1,-\alpha,\alpha-3,2\alpha+2,4\alpha-2).
$$

保留每个主分支在耦合系统中强制产生的次领项。例如

$$
b_1=(1,-\tfrac32,-\tfrac12,3,1),\quad
b_2=(0,-\tfrac38,-\tfrac{13}{16},\tfrac32,\tfrac{13}4).
$$

精确径向 Lie 解 $(\chi,\psi,V)=(h,x,1)$ 确实属于三维轴正则空间；它在外端改变 $\psi_0$，因此由固定源条件排除，而非先当作“小规范”删掉。这一处理保留了上轮的物理边界问题。

不同 BF 边界处方可能定义不同问题。有关 AdS 外端自伴延拓与边界条件的关系，可参照 [Ishibashi–Wald (2004)](https://arxiv.org/abs/hep-th/0402184)；该文提供一般背景，不替代本模型的端点计算。

## 4. 有全阶余项界的连接行列式

### 4.1 精确递推

轴端 $c_0\in\{e_\chi,e_\psi,e_V\}$ 满足

$$
(2nI-M_0)c_n=[2(n-1)I+M_1]c_{n-1}+M_2c_{n-2}.
$$

外端置

$$
A_0=-(M_0+M_1+M_2),\quad A_1=M_1+2M_2,\quad A_2=-M_2,
$$

则 $h^\alpha\sum c_nh^n$ 的统一递推为

$$
[2(n+\alpha)I-A_0]c_n=
[2(n-1+\alpha)I+A_1]c_{n-1}+A_2c_{n-2}.
$$

轴递推也采用此形式，只需 $A_k=M_k,\alpha=0$。每步矩阵在 $n\ge1$ 可逆；不存在被忽略的正整数共振。所有系数严格属于 $\mathbb Q(\sqrt5)$，程序以一对精确 `Fraction` 表示 $a+b\sqrt5$，并以整数平方根给出 $\sqrt5$ 的有理包络。

### 4.2 无限尾项由一个可检查的不等式控制

使用向量无穷范数及其诱导矩阵范数，设 $q=3/2$，$\alpha\in[\alpha_l,\alpha_u]$。对 $n=N+1$ 检查

$$
L_n=2(n+\alpha_l)-\|A_0\|_\infty>0,
$$

$$
H_n=2(n-1+\alpha_u)+\|A_1\|_\infty+
\|A_2\|_\infty/q\le qL_n.
$$

Neumann 级数给出逆矩阵范数上界 $L_n^{-1}$。$H_n-qL_n$ 随 $n$ 严格递减，所以该一次检查覆盖所有后续阶。取

$$
K=\max(\|c_N\|_\infty,q\|c_{N-1}\|_\infty),
$$

由递推归纳得到 $\|c_{N+k}\|_\infty\le Kq^k$。在共同中点 $x=h=1/2$，每个分量的整个无限尾满足

$$
\boxed{\left|\sum_{n>N}c_n2^{-n}\right|\le3K2^{-N}.}
$$

这不是比较两次截断所得的经验误差，而是覆盖全部未计算系数的解析界。

### 4.3 非零行列式推出无核

在中点构成矩阵

$$
\widehat C=
(F_\chi,F_\psi,F_V,F_{\rm BF},2^\alpha F_+).
$$

最后一列去掉正因子 $(1/2)^\alpha$，使矩阵计算完全留在 $\mathbb Q(\sqrt5)$ 及有理包络内。**下列数值是这个归一化连接行列式**；实际未缩放行列式是 $(1/2)^\alpha\det\widehat C$。两者零性相同，数值不同，也不应与上一轮另一组 $2\times2$ 响应基底的 $0.8105\ldots$ 行列式混称。

对 5! 项行列式排列展开作有理区间运算。$N=64$ 已严格给出

$$
-22.253274741171578<\det\widehat C<-22.253274741171526,
$$

最大分量余项小于 $1.009\times10^{-16}$。用简单有理数表达即

$$
\boxed{-22.254<\det\widehat C<-22.253<0.}
$$

三维轴允许空间与二维外端允许空间因此在五维解空间内无非零交集。得到本轮定理：

> 对固定 $\ell=1$ 正则轴解，在第 2 节常数切片谐波、$j=0$、基底共形代表的原受约束线性系统中，若轴 Cartesian 光滑，领先切片与角场源固定，外端 radion 取快支、BF 场无对数，则唯一静态解为零。

这不等价于动力学谱的完整正性，也未覆盖 $j\ne0$ 或其他渐近边界条件。$N=48,64,80$ 的严格包络分别存入数据表；仅 $N=64$ 已足够证明结论，较高阶用于核验可复现的收敛。

## 5. 嵌入谐波的局部规范不变量

对 $D_iD_jY=-\gamma_{ij}Y$，允许一般标量型扰动

$$
\delta g_{AB}=2x\begin{pmatrix}a&iJ\\iJ&c\end{pmatrix}Ye^{ij\xi},
\quad \delta g_{ij}=2\psi g_{ij}Ye^{ij\xi},\quad
\delta w=vYe^{ij\xi},\quad\delta a=iDYe^{ij\xi},
$$

并保留混合项 $\delta g_{Xi}=K_XD_iY e^{ij\xi}$、
$\delta g_{\xi i}=iK_\xi D_iY e^{ij\xi}$。$K_X,K_\xi$ 是实际坐标分量的系数，未再提出 $L^2$。

两种背景物质场先提供局部基底坐标。置

$$
t={v\over w'},\quad t'={v'-(1-2x)v\over w'},\quad
q=\psi-xt,\quad q'=\psi'-2mt-xt'.
$$

五个不变量为

$$
\begin{aligned}
I_a&=a-t'-ht,&I_c&=c-ht+jD,\\
I_J&=J-\tfrac12(jt+D'),&
I_X&=K_X-xt+q'/h,\\
I_\xi&=K_\xi-xD+jq/h.
\end{aligned}
$$

其不变性与局部完备性都可直接检查。任意基底生成元 $(T,iS)$ 和切片梯度生成元 $fD^iY$ 的 Lie 振幅为

$$
\begin{aligned}
a&=T'+hT,&c&=hT-jS,&J&=(jT+S')/2,\\
\psi&=xT-f,&v&=w'T,&D&=S,\\
K_X&=xT+f'/h,&K_\xi&=xS+jf/h.
\end{aligned}
$$

代入五个 $I$ 均为零。反过来，先减去 $(t,iD)$ 的基底 Lie 变化，再用 $f=-q$ 消掉切片迹，余下完整的局部代表正好由这五个分量给出。因此五者全零当且仅当该扇区扰动在内部局部纯 Lie。

轴处应使用物质场空间的 Cartesian 坐标 $(w\cos a,w\sin a)$；它与基底 Cartesian 坐标的 Jacobian 在轴及所有有限半径非退化，因而上述极坐标分式不构成新的轴奇点。外端 Jacobian 退化，**局部不变量为零不能单独证明全局允许规范或边界荷为零**。第七轮两个精确 Lie 族的五个不变量均为零；它们在边界的待遇仍须分别计算。

## 6. 慢 Lie 方向的真实辛边界项

### 6.1 固定势与需要的恒等式

使用该作用量自身的 bulk symplectic potential；不在本节引入边界反项或新的相空间边界条件。以 $H_{\mu\nu}=\delta g_{\mu\nu}$、$H=g^{\mu\nu}H_{\mu\nu}$ 表示度量变分，取

$$
\theta^\mu={1\over2}(\nabla_\nu H^{\mu\nu}-\nabla^\mu H)
-2\nabla^\mu w\,\delta w-2B\nabla^\mu a\,\delta a,
$$

$$
(Q_\Xi)_{\mu\nu}=-\tfrac12\epsilon_{\mu\nu\rho\sigma}
\nabla^\rho\Xi^\sigma,\qquad k_\Xi=\delta Q_\Xi-\iota_\Xi\Theta.
$$

坐标取向为 $(X,\xi,\tau,\phi)$，$\sqrt{-g}=x\cosh\tau/h$。生成元在变分时固定，不把它当作依赖动态场的规范参数。

[Iyer–Wald (1994), 式 (73)–(75)](https://arxiv.org/pdf/gr-qc/9403028) 给出：背景与变分分别满足原方程和线性方程时，

$$
\omega(\delta\Phi,\mathcal L_\Xi\Phi)=d k_\Xi.
$$

这条式子不要求 $\Xi$ 为 Killing 场；该文随后在式 (76) 令左侧为零才另外使用 Killing 假设。下面使用前一条一般恒等式，不能把“纯 Lie”本身当作零辛配对的理由。

### 6.2 原场方程进入表面形式的具体位置

令生成元为第七轮的混合抵消形式

$$
\Xi^X=-{f_g'\over m}Y_ge^{ij_g\xi},\quad
\Xi^\xi=-{ij_gf_g\over m}Y_ge^{ij_g\xi},\quad
\Xi^i=f_gD^iY_ge^{ij_g\xi}.
$$

伙伴扰动取第 5 节的标量型形式，**在本命题中要求 $K_X=K_\xi=0$**，谐波写为 $Y_he^{ij_h\xi}$。直接计算得到

$$
\theta^X={[(1+x)a-hc-j_hJ-2x\psi-c'-2\psi'-2w'v]Y_h\over x},
\qquad \theta^\tau=h(a+c+\psi)\partial_\tau Y_h.
$$

上式省略共同的 $e^{ij_h\xi}$。同一取向下，固定生成元的 Komar 变分为

$$
\begin{aligned}
(\delta Q_\Xi)_{\xi\phi}={e^{i(j_g+j_h)\xi}\cosh\tau\over h}
\big\{&(-af_g'+j_gJf_g)Y_g\partial_\tau Y_h\\
&+[f_g\{x(a-c-2\psi)-\psi'\}-(c+\psi)f_g'-j_gJf_g]
Y_h\partial_\tau Y_g\big\}.
\end{aligned}
$$

将两式相减，表面二形式恰为

$$
\boxed{(k_\Xi)_{\xi\phi}=
e^{i(j_g+j_h)\xi}\cosh\tau\left[
\mathcal A(Y_g\partial_\tau Y_h-Y_h\partial_\tau Y_g)
 +{f_g\mathcal C\over h}Y_h\partial_\tau Y_g\right],}
$$

$$
\mathcal A={(c+\psi)f_g'+j_gJf_g\over h},\qquad
\mathcal C=c'+\psi'-a+(1-2x)c+j_hJ+2w'v.
$$

这首先是离壳代数恒等式。对 **非恒定切片谐波**，原混合 Einstein 方程给出 $\mathcal C=0$。常数切片谐波没有该独立方程，不能擅自把此项去掉。独立测试使用任意离壳振幅，从完整度量 jets 直接算 $\delta$Komar 与 $\iota_\Xi\Theta$，没有重用这个简化公式；它也核对了非零有限 $\tau$ 下的 $\cosh\tau$ 因子。

### 6.3 明确伙伴类下的零荷与零有限时间通量

取慢支 $|j_g|=1$，

$$
f_g=R(1+R^2)^{-(2+\sqrt2)/2},\quad
f_g'=[1-(2+\sqrt2)x]f_g.
$$

定义本命题的伙伴类：满足原线性方程、轴 Cartesian 光滑、混合分量为零、切片谐波非恒定；归一化振幅 $c,\psi,J$ 在外端有界；切片函数及一阶导数在任意所考察的紧致时间区间与圆周上有界。允许此类的有限线性组合。则

$$
{f_g\over h},{f_g'\over h}=O(R^{1-\sqrt2})\longrightarrow0,
\qquad\mathcal A\longrightarrow0.
$$

圆周积分只保留 $j_h=-j_g$ 的配对；即便该配对不因角积分而消失，上述径向界也使外端积分为零。轴内边界的积分由 Cartesian 光滑性和可缩圆周消失。因此以径向截断极限定义的 bulk 辛配对满足

$$
\lim_{R_c\to\infty}\int_{\Sigma\cap\{R<R_c\}}
\omega(\delta\Phi,\mathcal L_\Xi\Phi)=0.
$$

同一表面界在任意紧致时间区间一致；由 $\omega=dk$ 对外端时间圆柱应用 Stokes 定理，可得该方向与上述伙伴之间的有限时间外端辛通量也趋零。此处证明的是相对于这个明确伙伴类、这个 bulk potential 的退化方向；未声称绝对可积性、全局时间一致界、所有扇区两两配对的有限性，或完整渐近相空间已经构成。

为了显示它与上一轮辅助二次型的区别，可将慢方向与其共轭 $j_h=-j_g$ 方向配对。置 $b=2+\sqrt2,y=1-bx$，得到

$$
\mathcal A={[-y^2+(2-m)y+2x-1]f_g^2\over mh},
$$

$$
\boxed{\mathcal A\sim-4(1+\sqrt2)e^{-(2\sqrt2-2)X}\longrightarrow0.}
$$

与此同时，上一轮 ordinary 辅助正二次型的截断值按 $e^{(4-2\sqrt2)X}$ 发散。两个结论相容：那个四分量辅助二次型没有定义此 exceptional 纯 Lie 扰动的物理正则能量。本轮也没有证明它属于 ordinary Friedrichs 域。

### 6.4 仍需保留的边界问题

第七轮大边界嵌入族的 $f_g=2+h$，并不满足上面的 $f_g/h\to0$，故不能由此命题商掉。Killing 矢量扇区的 $F=dH=0$、嵌入梯度的大边界对称轨道、慢方向的辛退化性是不同的问题。即便某个特定自配对为零，也不足以证明大边界方向对全部允许扰动都零荷。

下一步仍需指定所有扇区的外端展开、边界反项与势的选择、两两辛通量及其有限性，再确定哪些向量保持这个域并位于完整预辛核中。有限时间局部 Lie 等价也不证明生成元在整个全局 $dS_2$ 上有完备流。这里给出的五个局部不变量与表面公式为这些检查提供了可计算入口。

## 7. 代码、证书与复现

| 文件 | 内容 |
|---|---|
| `solver/axis_phase.py` | 五维受约束系统、局部不变量、混合约束和表面系数 |
| `validation/axis_phase_proof.py` | $\mathbb Q(\sqrt5)$ 精确递推、全阶尾界、有理连接行列式证书 |
| `validation/test_axis_phase.py` | 6 项测试，含原四维方程、独立旧六维 ODE、metric-jet Noether 检查 |
| `experiments/axis_phase.py` | 生成三个结果表 |
| `validation/audit_axis_phase.py` | 重算精确证书、检查向外舍入、独立 Lie 与 Noether 重建 |
| `results/axis_phase_certificate.csv` | 3 行，$N=48,64,80$ 的归一化行列式界、最大尾界、归纳余量 |
| `results/axis_phase_connection.csv` | 25 行，$N=64$ 的五列五分量连接区间及各列尾界 |
| `results/axis_phase_charge.csv` | 10 行，表面荷衰减和辅助 ordinary 密度增长的对照 |

连接表的 `column=0,1,2,3,4` 依次为轴 $e_\chi,e_\psi,e_V$、外端 BF 与去掉正因子的快支；`component=0,1,2,3,4` 依次为 $\chi,\psi,V,P,W$。精确证书表将有理端点向外舍入到十进制字符串，审计用 `Fraction` 重新读入；聊天或网页显示的浮点数不承担证明。`charge` 是指定配对的径向表面 Wronskian 系数，未另乘切片 Wronskian、$\cosh\tau$ 或角积分，不能标为总能量。

```bash
python -m validation.axis_phase_proof
python -m unittest validation.test_axis_phase -v
python -m experiments.axis_phase --output results
python -m validation.audit_axis_phase results
```

本轮共新增 38 条结果记录。静态核的关键结构缺口已闭合；完整相空间与大边界轨道分类仍按第 6.4 节保留，不能用此有限扇区定理替代完整稳定性结论。
