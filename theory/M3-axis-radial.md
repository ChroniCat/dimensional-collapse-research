# 原最小耦合场：全径向应力、局域有限部分及外端控制

本轮把 [第七轮](M3-axis-minimal.md) 的**原无质量最小耦合实标量**从轴心推进到全径向。背景仍为 $\ell=1$ 正则轴，仍选欧氏 Friedrichs 逆核，仍使用局域 zeta 的 $\mu L_{\rm ext}=1$ 处方，不增加有限 $R^2$ 或 Weyl 平方反项。第六轮共形场只作独立控制。

完成的是指定背景上的一圈测试场应力。辅助算子的完整模式和原度量的局域有限变换给出任意有限径向点的表达式；代码对 $0\le\rho\le3.1$ 提供数值求值，表格到 $r=.995$。外端另有解析热核极限。因此不能把“任意有限点的表达式”“有限网格的数值误差控制”“全域严格区间误差证书”混成一件事：最后一项本轮没有提供。原背景的绕圈源场及其与引力的反作用仍须联立处理。

在固定 $\mu=1$ 下，轴上静止能量密度为正，外端为负；它们之间出现数值可定位的零点。**轴心、全径向应力及同一释放轨迹的随体读数均有限**。能量符号依赖场、态、观察者及有限重整化约定，不能单独证明稳定性、可工程实现性或真正的维数改变。

## 1. 同一个非紧四维问题

仍取
$$
g=d\rho^2+\tanh^2\rho\,d\xi^2+\cosh^2\rho\,d\Omega_2^2,
\qquad P_g=-\Delta_g+\zeta R_g,
$$
$$
r=\tanh\rho,\quad h=1-r^2=\operatorname{sech}^2\rho,
\quad R_g=4h-6,\quad b=1-6\zeta.
$$
这里 $\zeta$ 是曲率耦合，$\xi$ 是 $2\pi$ 周期的圆周坐标。原场 $\zeta=0$；对照 $\zeta=1/6$。解析延拓后二球方向成为 de Sitter 二维因子，mixed 应力按 $(\tau,\phi,\rho,\xi)$ 排列为 $\operatorname{diag}(A,A,B,C)$，静止能量为 $-A$。

第七轮已经求得原四维算子的连续散射谱。这里**没有把下述离散数直接代入原四维热核**，也没有假设非紧空间的全局热迹或行列式有限。原场的大热时积分由谱隙 $1$ 控制；共形对照的阈值按前轮的局域 Mellin 拆分处理。

## 2. 精确 Green 核共轭与可解奇势

令 $\beta=\arcsin r$，则
$$
 g=h^{-1}\bar g,\qquad
 \bar g=d\Omega_2^2+d\beta^2+\sin^2\beta\cos^2\beta\,d\xi^2
       =S^2(1)\times S^2(1/2).
$$
原无穷远对应第二个球的南极。以 $\Omega=h^{-1/2}$ 定义
$$
 \boxed{\bar P=\Omega^3P_g\Omega^{-1}
 =-\bar\Delta+1+4\zeta+\frac{1-6\zeta}{h}.}
$$
因此
$$
 \boxed{G_g(X,X')=\sqrt{h(X)h(X')}\,G_{\bar P}(X,X').}
$$
这是 **Green 核恒等式**。$\bar P$ 在紧乘积上具有奇势；它的热核和谱并不等于原 $P_g$ 的热核和谱。局域有限部分的转换将在第 4 节明确完成。

令 $a=|j|$、$\nu=\sqrt{j^2+b}$。在两极选 Friedrichs 支，归一化横向模式是
$$
u_{nj}(\beta)=N_{nj}\,r^a h^{\nu/2}
P_n^{(a,\nu)}(1-2r^2),
$$
$$
N_{nj}^2=2(2n+a+\nu+1)
\frac{n!\,\Gamma(n+a+\nu+1)}
{\Gamma(n+a+1)\Gamma(n+\nu+1)},
\qquad\int_0^1 r\,u_{nj}^2dr=1.
$$
完整辅助本征值为
$$
 \boxed{E_{lnj}=l(l+1)+(1+|j|+\nu+2n)^2+4\zeta.}
$$
球谐简并度 $2l+1$，圆周 $j=0$ 的简并度为 1，$|j|>0$ 为 2。原场 $\zeta=0$ 得 $\nu=\sqrt{j^2+1}$；共形场 $\nu=|j|$，横向值成为 $4N(N+1)+5/3$，严格还原前轮乘积谱。

辅助南极的 $u\sim h^{\nu/2}$ 对应原场的 $\Phi=\sqrt h\,u\sim e^{-(1+\nu)\rho}$。另一个支被排除。共形 $j=0$ 的无对数支对应 $e^{-\rho}$，正好匹配第七轮阈值处方。这同时核对了态和外端条件，而不只是形式上的微分方程。

## 3. 局域减除不是拟合出来的反项

数值先计算辅助几何中五个量
$$
\bar F,\quad\partial_\rho\bar F,\quad\partial_\rho^2\bar F,
\quad\bar D_A,\quad\bar D_B,
$$
其中 $\bar D_B$ 使用 $\bar g$ 的单位径向 $\partial_\beta$。每个积分热核含 $e^{-\epsilon E}/E$。例如
$$
\bar I_F(\epsilon;\rho)=\frac1{8\pi^2}
\sum_{n,j\ge0,l\ge0}d_j(2l+1)u_{nj}^2
\frac{e^{-\epsilon E_{lnj}}}{E_{lnj}}.
$$
$\bar I_A$ 多一个 $l(l+1)/2$；$\bar I_B$ 把 $u^2$ 换为 $(\partial_\rho u)^2/h$。对角场的两个径向导数由归一化 Jacobi 递推直接求导，不以相邻径向样本相减。

记 $d=16\pi^2$、$Q=1+4\zeta+b/h$。辅助局域热系数为
$$
\bar a_1=\frac53-Q,\qquad
\bar a_2=\frac{71}{45}-\frac53Q+\frac12Q^2-\frac{2b}{3h^2},
$$
$$
\bar M_A=\frac Q6-\frac{13}{45},\quad
\bar M_B=\frac{2Q}3-\frac{58}{45}-\frac{b(6-4h)}{6h^2},
\quad\bar c_{2i}=\bar a_2/2+\bar M_i.
$$
因此从 $\bar I_F$ 中减去
$$
\frac{\epsilon^{-1}-\bar a_1(\log\epsilon+\gamma_E)}d,
$$
从 $\bar I_i$ 中减去
$$
\frac{(4\epsilon^2)^{-1}+\bar c_{1i}/\epsilon
-\bar c_{2i}(\log\epsilon+\gamma_E)}d,
\qquad
\bar c_{1A}=\bar a_1/2-1/6,\quad
\bar c_{1B}=\bar a_1/2-2/3.
$$
导数 $\bar F_\rho,\bar F_{\rho\rho}$ 的减除直接对 $\bar a_1$ 求导。Euler 常数项来自 $1/\Gamma(s)$，不能遗漏。

原几何的系数为
$$
a_1=b(-1+2h/3),\qquad
a_2=\frac12(1/6-\zeta)^2(4h-6)^2
+h^2\left(-\frac{31}{90}+\frac83\zeta\right).
$$
导数对数项 $c_{2i}=a_2/2+M_i$ 中的 $M_i=[\nabla_i\nabla_{i'}U_1]$ 必须由完整两点热核计算。沿用前轮已明确约定的公式：
$$
M_i=\frac{(\zeta-1/6)R\operatorname{Ric}_i}{6}
+\left(\frac1{30}-\frac\zeta6\right)R_{;ii}
-\frac{(\Delta\operatorname{Ric})_i}{60}
+\frac{\operatorname{Ric}_i^2}{45}
-\frac{R_{icde}R_i{}^{cde}}{90}
-\frac{R^{cd}R_{cid i}}{90}.
$$
下表给出所有原几何输入，列顺序为一个球向、径向、圆周向：

| 量 | $A$ | $B$ | $C$ |
|---|---:|---:|---:|
| $\operatorname{Ric}_i$ | $h-2$ | $2h-2$ | $0$ |
| $R_{;ii}$ | $-8(1-h)h$ | $16h-24h^2$ | $-8h^2$ |
| $(\Delta\operatorname{Ric})_i$ | $2h-6h^2$ | $-4h$ | $-4h^2$ |
| $R_{icde}R_i{}^{cde}$ | $4-8h+10h^2$ | $4+8h^2$ | $12h^2$ |
| $R^{cd}R_{cid i}$ | $4-7h+2h^2$ | $4-2h$ | $2h^2$ |

这些值由截面曲率 $(2h-1,-1,-h,-1,-h,2h)$ 独立收缩得到。标准热核约定见 [Vassilevich (2003)](https://arxiv.org/abs/hep-th/0306138)；两点首阶系数及 Van Vleck 因子的处理见 [Avramidi–Buckman (2014), A.49](https://arxiv.org/abs/1408.2265) 和前轮推导。

## 4. 原 zeta 有限部分的精确局域转换

只乘 $h$ 或 $h^2$ 会得到错误答案。辅助场和原场采用不同的局域奇异减除。

取 $\sigma$ 为测地距离平方的一半，选择到二阶所需的局域 parametrix
$$
H=\frac1{8\pi^2}\left\{\frac{U_0}{\sigma}
+\left(-\frac{U_1}{2}+\frac{U_2\sigma}{4}\right)
\left[\log\frac{\mu^2\sigma}{2}+2\gamma_E\right]\right\}.
$$
这是在此明确固定的辅助减除函数，不把其任意光滑补项当作可以忽略。由局域 Mellin 展开可得
$$
F_\zeta=[G-H],\qquad
D_{\zeta,ab}=[\nabla_a\nabla_{b'}(G-H)]-\frac{a_2}{32\pi^2}g_{ab}.
$$
第二式的有限项不可漏掉。例如平直空间常质量平方 $m^2$ 的同一约定给
$F=m^2(\log m^2-1)/(16\pi^2)$、
$D_i=m^4(3/2-\log m^2)/(64\pi^2)$，能直接检查常数和符号。一般 zeta 与修正点分裂的关系可参见 [Moretti (1999), Theorem 3.1](https://arxiv.org/abs/gr-qc/9809006)。这里使用的 $H$ 与其一种显示写法可差一个光滑 $\sigma$ 项，因此应连同上述 $D_\zeta$ 转换一起比较。

令 $\mathcal C=\sqrt{hh'}\,H_{\bar g}-H_g$，其重合值为
$$
\mathcal C_0(h)=\frac{(1+h)/6-a_1\log h/2}{8\pi^2}.
$$
对中心在 $\rho$ 的对称径向分裂 $(\rho-\delta/2,\rho+\delta/2)$，以及等 $\rho$ 的球向角分裂 $\delta$，分别记二次系数为 $\mathcal C_{B2}$、$\mathcal C_{A2}$。直接展开得到
$$
\mathcal C_{B2}=\frac1{8\pi^2}\left[
\frac{24h^2+8h-11}{360}
+\left(-\frac{a_1''}{16}+\frac{M_B}{4}+\frac{a_2}{8}\right)\log h
-\frac{a_1(1-2h)}{24}\right],
$$
$$
\mathcal C_{A2}=\frac1{8\pi^2}\left[
\frac{4h^2+3h-11}{360h}
+\frac{M_A/4+a_2/8}{h}\log h
-\frac{a_1(1-h)}{24h}\right].
$$
其中撇号表示 $\rho$ 导数。代码中的 `c2rad`、`c2A` 是这两个 $\mathcal C$ 系数；CSV 中 `heat_c2A` 才是热核导数的 $c_{2A}$，两者不是同一量。

### 4.1 几何上如何独立检查这两个系数

径向分裂的原测地距离为 $\delta$。两个球向 Jacobi 因子为 $\sinh\delta$；圆周因子为
$$
J_C=r_-r_+\delta+r_+-r_-.
$$
所以
$$
U_{0,g}=\frac\delta{\sinh\delta}\sqrt{\frac\delta{J_C}},
\qquad U_{0,\bar g}=\sqrt{\frac{2\Delta\beta}{\sin2\Delta\beta}}.
$$
球向分裂时
$$
s_g=2\operatorname{asinh}\frac{\sinh(\delta/2)}{\sqrt h},\qquad
U_{0,g}=\frac{s_g}{\sinh s_g}
\sqrt{\frac{\sinh\delta}{\sin\delta}}
\sqrt{\frac{s_g}{(1-h)s_g+h\sinh s_g}},
$$
而 $\bar s=\delta$、$U_{0,\bar g}=\sqrt{\delta/\sin\delta}$。独立测试直接计算这些测地线/Jacobi 表达式，再拟合其小分裂展开，核对两种分裂中的常数和二次项。它没有调用待检验的 $\mathcal C_{i2}$ 多项式。

### 4.2 可直接复现的原度量有限部分

令
$$
J=\frac{h^2\bar a_2-a_2}{32\pi^2}.
$$
则
$$
\begin{aligned}
F&=h\bar F+\mathcal C_0,\\
F'&=h\bar F'-2rh\bar F+\mathcal C_0',\\
F''&=h\bar F''-4rh\bar F'+(4h-6h^2)\bar F+\mathcal C_0'',\\
D_A&=h^2\bar D_A+J-2h\mathcal C_{A2},\\
D_B&=h^2\bar D_B-hr\bar F'+hr^2\bar F
+J+\mathcal C_0''/4-2\mathcal C_{B2}.
\end{aligned}
$$
取 $F_0=a_2/(16\pi^2)$，原谱场方程给出
$$
\Delta_gF=F''+(2r+h/r)F'
=2(2D_A+D_B+D_C)+2\zeta RF-2F_0,
$$
从而
$$
\boxed{D_C=\frac12\Delta_gF-\zeta RF+F_0-2D_A-D_B.}
$$
轴上取光滑极限 $\Delta_gF=2F''$。$D_C$ 由场方程构造，因此之后的迹关系只是代数一致性检查，**不能冒充独立守恒检验**。

## 5. 应力、尺度及独立守恒

令
$$
H_A=rF',\quad H_B=F'',\quad H_C=hF'/r.
$$
原度量中的三分量为
$$
\boxed{T_i=D_i+(\zeta-1/4)\Delta_gF-\zeta H_i
+\zeta\operatorname{Ric}_iF,\qquad (T_A,T_B,T_C)=(A,B,C).}
$$
最小场尤其为 $T_i=D_i-\Delta_gF/4$。一般迹关系是
$$
2A+B+C=(3\zeta-1/2)\Delta_gF+F_0.
$$
独立的协变守恒要求
$$
\boxed{\partial_\rho B+2r(B-A)+\frac h r(B-C)=0.}
$$
数值验证在不同径向点重新求应力，以五点差分求 $B'$，使用两种步长；没有用守恒方程反算 $B'$，也没有用它补出缺少的应力分量。共形控制还把三个方向分别对照前轮独立有效作用量/异常计算。

原最小场的守恒也可在解析层面闭合。对充分大 $\operatorname{Re}s$，定义原算子的局域谱量 $F_s$ 与 $D_{ab,s}$；此时谱隙控制 IR，局域高频幂控制 UV。利用原本征方程而非辅助本征值，得到
$$
\Delta F_s=2D^a{}_{a,s}+2\zeta RF_s-2F_{s-1},
$$
$$
\begin{aligned}
\nabla^aD_{ab,s}
&=\frac12\partial_bD^a{}_{a,s}
+\frac\zeta2R\partial_bF_s-\frac12\partial_bF_{s-1}\\
&=\frac14\partial_b\Delta F_s-\frac\zeta2F_s\partial_bR.
\end{aligned}
$$
代入上面的应力算子，再用
$\nabla^a\nabla_a\nabla_bF=\partial_b\Delta F+R_b{}^a\partial_aF$
和 $\nabla^aR_{ab}=\partial_bR/2$，各项严格抵消。局域亚纯延拓及取 $\mu^{2(s-1)}$ 有限部分保持此恒等式，因而指定原 zeta 应力严格协变守恒。五点差分所检验的是实现是否忠实实现这个解析结果；它本身不充当解析证明。此推理使用局域谱测度，不需要有限的全局迹。

改变尺度时
$$
F(\mu)=F(1)+\frac{2\log\mu}{16\pi^2}a_1,\qquad
D_i(\mu)=D_i(1)+\frac{2\log\mu}{16\pi^2}c_{2i}.
$$
对 $F$ 的导数同样变换后再代回应力。该变换在所有径向点保持守恒；代码也在 $\mu=.5,2$ 检查原场和共形场。

## 6. 非紧外端的解析控制

取 $\rho\to\infty$ 的 pointed 极限，局域几何趋于 $H^3(1)\times S^1(1)$，圆周长 $2\pi$。原场的局域极限热核为
$$
K_\infty(t)=\frac{e^{-t}}{(4\pi t)^2}
\sum_{n\in\mathbb Z}e^{-\pi^2n^2/t}.
$$
一般 $b>0$ 把 $e^{-t}$ 换成 $e^{-bt}$。Poisson 绕圈项可逐项积分。令 $z_n=2\pi n\sqrt b$，在 $\mu=1$ 有
$$
F_\infty=\frac b{16\pi^2}(\log b-1)
+\sum_{n\ge1}\frac{\sqrt b}{4\pi^3n}K_1(z_n),
$$
$$
\boxed{A_\infty=B_\infty=
\frac{b^2}{192\pi^2}(\log b+1/2)
+\sum_{n\ge1}\left[
\frac b{8\pi^4n^2}K_2(z_n)
+\frac{b^{3/2}}{12\pi^3n}K_1(z_n)\right],}
$$
$$
C_\infty=\frac{b^2}{64\pi^2}(3/2-\log b)
-3\left[A_\infty-\frac{b^2}{192\pi^2}(\log b+1/2)\right].
$$
尺度改变只需把这些 bulk 项中的 $\log b$ 换为 $\log(b/\mu^2)$。绕圈项无迹；总迹为 $b^2/(32\pi^2)$。在 $b=0$ 直接取解析极限：
$$
F_\infty=\frac1{48\pi^2},\quad
A_\infty=B_\infty=\frac1{1440\pi^2},\quad
C_\infty=-\frac1{480\pi^2},
$$
与前轮共形应力在 $h=0$ 的结果逐项相同。

对原场 $b=1$，12 项 Bessel 和已充分收敛，独立审计另以原 proper-time 积分检验它，未重复调用 Bessel 公式。一般非常接近 $b=0$ 的中间耦合需要增加绕圈项，不能照搬原场的 12 项误差结论。

### 6.1 为何局域极限足以控制外端

最小场谱隙为 1。固定正热时的对角热核及所需导数在此光滑、曲率及其导数有界且有统一局域正规坐标的几何上有统一界；半群性质和谱隙给大热时的统一指数控制。小热时减去上述局域系数后，余项在这些坐标中也有统一界。外移基点的局域度量光滑趋于 $H^3\times S^1$：固定热时先以统一 Gaussian 尾界控制远区，再在任意固定球中取局域热核极限，才能推出核的收敛，而不能只凭局域度量趋同直接断言非局域逆核也收敛。

因此先分开短热时和长热时，再作受控极限，可得到**重整化局域应力趋于以上外端值**，不需要全局热迹。结合有限 $\rho$ 的局域椭圆正则性和轴上正则条件，指定最小场的应力函数全径向有界。这里得到的是有限性和极限；不是全域最大值的区间证书，也不把外端极限误差当成某个有限半径的数值误差。共形场则已有独立闭式全径向控制。

## 7. 数值结果与同一观察者

恢复单位时，应力乘 $\hbar/L_{\rm ext}^4$，Wick square 乘 $\hbar/L_{\rm ext}^2$。以下为原最小场、$\mu=1$ 的代表值，数值只显示保守有效位数：

| 位置/观察者 | 能量密度 | 球向 mixed $A$ | 径向压力 | 圆周压力 |
|---|---:|---:|---:|---:|
| 静止轴心 $r=0$ | $+0.0020435319$ | $-0.0020435319$ | $+1.5503\times10^{-6}$ | $+1.5503\times10^{-6}$ |
| 静止释放点 $r=.9$ | $-0.0001044575$ | $+0.0001044575$ | $+0.0002392315$ | $+0.0019570664$ |
| 静止 $r=.995$ | $-0.0002577076$ | $+0.0002577076$ | $+0.0002686556$ | $+0.0023401382$ |
| 静止外端极限 | $-0.00026809145$ | $+0.00026809145$ | $+0.00026809145$ | $+0.00236201263$ |
| 从 $r_i=.9$ 释放、穿轴瞬间 | $+0.0107620400$ | $-0.0020435319$ | $+0.0087200585$ | $+1.5503\times10^{-6}$ |

共同零圆周动量落体满足 $\gamma^2=h/(1-r_i^2)$。其读数为
$$
\epsilon_{\rm fall}=-A+(\gamma^2-1)(B-A),\qquad
p_{\rm fall}=B+(\gamma^2-1)(B-A),
$$
$$
|q_{\rm fall}|=\sqrt{\gamma^2(\gamma^2-1)}\,|B-A|.
$$
同一条轨迹在释放点随体/静止读数相同，穿轴时则不同。不能把静止能量的零点直接解释成某个随体探测器的相同事件。

固定 $\mu=1$ 的静止能量零点数值为 $\rho\simeq1.19556683$、$r\simeq0.83229740$。三种 cutoff 给出的 $r$ 跨度为 $1.51\times10^{-8}$；这是数值配置变化，不是严格区间半径。有限反项或尺度改变会改变该零点，故它不能脱离本处方单独引用。

## 8. 误差证据、数据及复现

默认取辅助热 cutoff $\epsilon\in[.002h,.014h]$ 的 13 点，减去精确局域项后作四次多项式外推。随 $h$ 缩放窗口使外移点的奇势保持被分辨。使用归一化 Jacobi 递推而不是巨大 Gamma 因子与微小幂的直接乘积。

六种配置分别改变窗口下界 `.002/.0015/.003`、四/五次外推、谱尾指数 `48/64`，并在轴及 $\rho=.7$ 以直接角向谱和替换高特征值的球面热展开。$\rho=3$ 另取三种 cutoff 窗口。外端局域量可包含较大的辅助有限部分，因而 `fit_residual` 是**辅助外推的拟合残差**，不是原应力的误差条；应同时看 `delta_A/B/C` 和独立参考差。

独立测试覆盖：模式归一化及直接 ODE；从截面曲率收缩局域反项；精确测地线/Jacobi 有限差；球谐加速对直接求和；原连续谱轴心；共形三个全径向分量及尺度；独立五点径向守恒；外端 Bessel 和对 proper-time 积分。`audit(folder)` 还从保存的 cutoff 数据重新外推，独立重算每种守恒差分、Lorentz boost 和有限变换。

本次固定数据的实际误差证据为：

| 量 | 所有相应表行中的最大值 | 含义 |
|---|---:|---|
| 改变数值配置后的原应力分量差 | $1.8158\times10^{-10}$ | $\rho=3$ 最小场 $C$，较小 cutoff；是收敛证据 |
| 原轴/全径向共形独立参考差 | $1.7236\times10^{-10}$ | 独立问题或独立方法核对绝对有限项 |
| 两步长及尺度检查中的守恒残差 | $9.7185\times10^{-10}$ | 含五点截断和数值舍入；解析恒等式为零 |

上述最大值由审计返回和实际 CSV 重新计算；没有据此声称任意半径上的严格 $10^{-10}$ 误差界。7 个独立单元测试全部通过。

| 文件 | 行数 | 内容 |
|---|---:|---|
| `axis_radial_stress.csv` | 72 | 两个场各 36 个有限半径，$\mu=1$ |
| `axis_radial_fall.csv` | 122 | 两个场各 61 个共同落体时刻 |
| `axis_radial_coefficients.csv` | 10 | 两个场各 5 个径向点的局域反项和有限变换 |
| `axis_radial_convergence.csv` | 50 | cutoff、阶数、尾部和角向算法控制 |
| `axis_radial_cutoff.csv` | 130 | 原始积分量与已经减除的量，分开保存 |
| `axis_radial_comparison.csv` | 19 | 原轴连续谱、全径向共形及尺度控制 |
| `axis_radial_conservation.csv` | 18 | 独立径向五点导数与连接项 |
| `axis_radial_asymptotic.csv` | 24 | 外端解析值、尺度及绕圈项数控制 |
| `axis_radial_zero.csv` | 3 | 三种 cutoff 下的静止能量数值零点 |

总计 9 表 448 行。入口兼容联合轮次：

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.axis_radial --output results
OPENBLAS_NUM_THREADS=1 python -m unittest validation.test_axis_radial -v
python -m validation.audit_axis_radial --results results
```

实现位于 `solver/axis_radial.py`。全径向绝对数值、同轨迹随体读数和协变守恒现已能互相核验。尚未完成的下一问题是：把这些指定处方的一圈量与原经典源和引力共同放回半经典方程，检验允许的参数区间及背景是否仍是自洽解；测试场应力有限本身并不回答那个问题。
