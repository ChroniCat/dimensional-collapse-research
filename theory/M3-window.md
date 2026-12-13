# M3 · 有限角分辨率与紧致方向的真空压差

[第四轮](M3-wall.md)的小量只比较了两种选态，并把方位角完全平均。这一轮分别改变探测分辨率和空间拓扑。两次减法的物理含义不同。

| 比较量 | 保持不变 | 结果 |
|---|---|---|
| 欧氏态减出射基准的紧致梯度平方 | 同一空间、同一方位探测窗 | 初始切片上，有限窗宽时很小，趋于点探测时按对数发散 |
| 欧氏态在周期空间减去非紧覆盖上的应力各向异性 | 局部几何、标量作用量、边界支和局部减除项 | 有限且为负。在主算例 $r=0.05$，绝对值严格大于 $147000$，单位为外部 AdS 长度的负四次方 |

第二行取一个最小耦合、周期边界的自由实标量，$0\le m\le1$，$\hbar=c_{\rm light}=1$。这一项是紧致化引入的 Casimir 应力差。没有计算非紧覆盖本身的重整化应力，也没有将量子源代回 Einstein 方程。

## 1. 把方位平均改成可调探测窗

沿用[模归一化与几何记号](M3-wall.md)。令 $L=2\pi R_0$ 为紧致坐标 $\theta$ 的周期，实际周长为 $Lr$。主算例采用 [normal](M4-normal.md)，$R_0=1/8$。方位角 $\phi$ 的周期是 $2\pi$，$\ell$ 为方位模，$n=j/R_0$ 为紧致波数，$k>0$ 为径向连续谱参数。对场沿 $\phi$ 作圆上热核卷积，每个模乘 $e^{-\sigma^2\ell^2/2}$。$\sigma$ 为角宽，$\sigma\to\infty$ 退回第四轮的全角平均。

### 初始切片的精确等式

记 $a=|\ell|$，$\zeta=a/2+1/4+ik/2$。欧氏半球上的正则模正比于 Ferrers 函数 $\mathsf P_{-1/2+ik}^{-a}(\cos\vartheta)$，赤道处的正对数导数为 $P_a=2|\Gamma(\zeta+1/2)/\Gamma(\zeta)|^2$。另一支出射模采用

$$
 \sqrt{\cosh\tau}\,Y_{\rm out}(\tau)
 =\frac{\Gamma(1+ik)}{\sqrt{2k}}
 \mathsf P_{a-1/2}^{-ik}(\tanh\tau).
$$

用 [NIST DLMF 14.5.1 与 14.5.2](https://dlmf.nist.gov/14.5) 的零点值及导数，并用 Gamma 反射式化简。关键因子为 $|\sin(\pi(3/4-a/2+ik/2))|^2=\cosh(\pi k)/2$。得到

$$
 U_a:=|Y_E(0)|^2=\frac1{2P_a}=
 \frac14\left|\frac{\Gamma(\zeta)}{\Gamma(\zeta+1/2)}\right|^2,\qquad
 |Y_{\rm out}(0)|^2=\coth(\pi k)U_a .
$$

因此差的符号对所有整数方位模相同。令 $S_\sigma=U_0+2\sum_{a\ge1}e^{-\sigma^2a^2}U_a$。初始切片上欧氏态减出射基准的紧致方向梯度平方为

$$
 D_\sigma=-\frac1{8\pi^3R_0 b_t r_t^2}
 \sum_{j\ne0}n^2\int_0^\infty
 |\psi_{kn}(b_t)|^2\frac{2S_\sigma(k)}{e^{2\pi k}-1}\,dk .
$$

按相同模作差后再积分。$\sigma$ 只平滑方位角，并未使两个态各自的未减除点值有限。

### 点探测的极限

欧氏帽上的 Riccati 方程中，频率平方介于 $a^2$ 和 $a^2+k^2+1/4$ 之间，故 $a\le P_a\le\sqrt{a^2+k^2+1/4}$。$U_0<3$ 由第四轮出射解的 Volterra 界和 $\tanh(\pi k)\le\pi k$ 得出。对固定 $k$，有 $2U_a=1/a+O_k(a^{-3})$。截断到 $a=M$ 的余项在 $[0,E_1((\sigma M)^2)/2]$ 内，此处 $E_1(x)=\int_x^\infty e^{-t}dt/t$。从而

$$
 S_\sigma=\log(1/\sigma)+O_k(1),\qquad
 0<S_\sigma\le5+\log(1/\sigma)\quad(0<\sigma\le1).
$$

例如对 $1/a$ 的加权和，用首项和从 1 开始的积分夹逼即可。因 $2/(e^{2\pi k}-1)\le N_{\rm in}/2$，第四轮的全谱重叠量 $I_8<2\times10^{-201}$ 保证支配收敛。在 $r_t=0.05$ 的主算例上

$$
 \frac{-D_\sigma}{\log(1/\sigma)}\longrightarrow C>0,\qquad
 |D_\sigma|<4.1\times10^{-200}[5+\log(1/\sigma)] .
$$

$C$ 是上面 $-D_\sigma$ 积分中将 $S_\sigma$ 换成 1 的结果。充分小的正 $k$ 在禁阻段有非零衰减支，故 $C$ 严格为正。界只针对 $\tau=0$。系数非常小仍不能交换点极限与模求和。使用相同局域减除项时，两个局部 Hadamard 态的差应当光滑，这个出射基准不能据此当作局域应力的减除态。

[数值表](../results/window_smear.csv)中取 $k=1$ 时，角宽从 $1/16$ 减到 $1/1024$ 再到 $1/16384$，$S_\sigma$ 依次为 3.23614、7.38778、10.16036。扣除 $\log(1/\sigma)$ 后依次为 0.46355、0.45631、0.45630。这里验证的是角和，未直接浮点积分极小的 $C$。

## 2. 在相同局部几何上减去非紧覆盖的欧氏解

把 $\theta$ 解开成实轴，保持相同的径向函数、正则欧氏中心、AdS 端快支和局域减除处方。$\Delta$ 始终表示周期空间减去此覆盖。紧致方向在两者上都是空间方向。只将 de Sitter 切片作欧氏化，变为单位二球，计算赤道上的两个空间分量。

引入光学径距 $dy=ds/r^2$，$y=0$ 在中心，$\rho=b/r^2$，则

$$
 g_E=r^2(d\theta^2+h),\quad h=dy^2+\rho^2 d\Omega_2^2,\qquad
 r^3(-\Delta_{g_E}+m^2)r^{-1}=-\partial_\theta^2+H,
$$

$$
 H=-\Delta_h+(\Delta_h r)/r+m^2 r^2.
$$

这个共轭恒等式从最小耦合算子直接计算，保留了势项。原 Green 核两端各带 $1/r$。球谐阶记为 $l$。径向模 $R$ 变到平直测度的变量为 $(b/r)R$，对应

$$
 H_l=-\partial_y^2+\frac{l(l+1)}{\rho^2}+V_0,\qquad
 V_0=\frac{\partial_y^2(b/r)}{b/r}+m^2 r^2 .
$$

取正则中心及无外源的 Friedrichs 实现。每个有限反差模型 $H$ 有正下界。分子包含 $\int b^2|R_s|^2ds$ 及非负质量和角动量项，分母为 $\int b^2r^{-4}|R|^2ds$。由 $b'\ge b$，对 $\int (b^2)'|R|^2ds$ 分部积分并用 Cauchy 不等式得到 $\int b^2|R_s|^2ds\ge\int b^2|R|^2ds$，故 $H\ge r_c^4$，其中 $r_c=\min r>0$。

对频率 $\omega=\sqrt H$，实轴核是 $e^{-\omega|d|}/(2\omega)$，$d=\theta-\theta'$。在周期空间求所有平移像之和，减去零像，$|d|<L$ 时剩下

$$
 \Delta G_E=\frac1{r(p)r(p')}
 \left[\frac{\cosh(d\sqrt H)}{\sqrt H(e^{L\sqrt H}-1)}\right](p,p') .
$$

$p,p'$ 在光学三维空间。谱隙和高频指数衰减保证局部光滑，可先求差再微分。局域奇异部分及有限几何反项在同一局部几何下相消。此式直接定义相对量，不为覆盖空间单独指定真空应力的有限部分。关于将拓扑项从非紧结果分开的其他背景例子见 [Saharian 与 Mkhitaryan](https://arxiv.org/abs/0908.3291)。

取赤道的紧致与方位两个单位正交空间方向。最小耦合应力中与度量成比例的部分在两压之差内消去。记 $\mathcal P=\Delta(T_{\hat\theta\hat\theta}-T_{\hat\phi\hat\phi})$、$f(x)=x/(e^x-1)$，则

$$
 -\mathcal P=\frac1{Lr^4}\left\{
 [f(L\sqrt H)](p,p)+
 \left.\nabla_{\perp}\nabla_{\perp'}[H^{-1}f(L\sqrt H)](p,p')\right|_{p'=p}
 \right\}.
$$

$\nabla_\perp$ 为 $h$ 中的单位方位导数。第一项的符号来自 $\partial_\theta\partial_{\theta'}=-\partial_d^2$，第二项是谱分解下的梯度模方。两项均非负。平直无质量极限分别给出 $\pi^2/30$ 和 $\pi^2/90$ 乘以实际周长的负四次方。下节在弯曲背景上给出独立下界。

## 3. 壁内的有限周长下界

### 正热核表示

由 $\sinh$ 的无穷乘积

$$
 f(\sqrt z)=e^{-\sqrt z/2}\prod_{j\ge1}(1+z/(4\pi^2j^2))^{-1}
 =\int_0^\infty e^{-uz}d\mu(u).
$$

这里 $\mu$ 是概率测度。首因子对应密度 $e^{-1/(16u)}/(4\sqrt\pi\,u^{3/2})$，各个乘积因子对应均值 $1/(4\pi^2j^2)$ 的独立指数变量，均值之和有限。对 $x^2 f(x)$ 在正半轴积分得到

$$
 (4\pi)^{-3/2}\int u^{-3/2}d\mu(u)=\pi^2/30 .
$$

上节两项因此分别要对角热核 $K(T)$ 在 $T=L^2u$ 求平均，以及对角导数热核 $K_\perp(T)$ 从 $L^2u$ 到无穷积分后再平均。后者在球谐展开中逐项非负，可以截短积分求下界。

### 光学小区间

令 $q=\log b$，考虑 $|q-q_t|\le1/20$。沿用第四轮的 $b_t>0.32$、$0\le u_q<1/2$，这里 $u=\log r$。区间内 $b>0.3$、$r<0.052$、$\rho\ge e^{-1/20}\rho_t$、$\rho_t>128$。$F\le61$ 给出 $dy/dq=r^{-2}/\sqrt{F+b^{-2}}>40$，故包含以 $y_t$ 为中心的半宽 2 区间。

用 [M4 的剖面记号](M4-normal.md)，置 $Y=1-z^2$，$\nu=d\log f_{\rm geom}/d\log z$，$F=1+f_{\rm geom}$，$T_g=1+Y f_{\rm geom}$。对 $b/r$ 两次求导得

$$
 V_0=r^4\left[F-\nu Y f_{\rm geom}/2-cW'/2+
 c\sqrt{\nu f_{\rm geom}T_g}-c^2\nu Y f_{\rm geom}/4\right]+m^2r^2
 \le 2Fr^4+m^2r^2 .
$$

使用了外支 $W'\ge0$ 及 $\nu f_{\rm geom}\le F$。后一式同样适用于下节两组族，因 $f_{\rm geom}=(3/5)v^{-1/4}(1-v)^2$、$\nu=(1+7v)/2$，$(\nu-1)f_{\rm geom}\le2.1\sqrt v(1-v)^2<1$。故壁内该小区间 $V_0<0.004$。

### 局部热核与各向异性

将每个 $H_l$ 先限制在半宽 2 的区间，施加 Dirichlet 条件，再将其势提高到 $0.004+l(l+1)e^{1/10}/\rho_t^2$，两步均降低正热核。这由一维抛物型最大值原理得到。设 $\eta=T e^{1/10}/\rho_t^2$，$d_l=l(l+1)$。自由区间的中心热核由镜像交错级数下界为 $(4\pi T)^{-1/2}(1-2e^{-4/T})$。球谐加法定理使 $K$ 的权重为 $(2l+1)/(4\pi\rho_t^2)$，$K_\perp$ 再乘 $d_l/(2\rho_t^2)$。此处在径向核之后才做角向求导，未假定一般热核梯度随区域单调。

$$
 \sum_{l\ge0}(2l+1)e^{-\eta d_l}\ge
 \frac{1-\sqrt{\pi\eta}/2}{\eta},\qquad
 \sum_{l\ge0}(2l+1)d_l e^{-\eta d_l}\ge
 \frac{1-5\sqrt{\pi\eta}/4}{\eta^2}.
$$

在 $x\in[l,l+1]$ 上以 $2x\,dx$ 积分，利用 $x^2-x\le d_l\le x(x+1)$。第一式积分 $2xe^{-\eta x(x+1)}$。第二式的正项 $2x^3$ 乘 $e^{-\eta x^2}(1-\eta x)$，负项 $-2x^2$ 乘 $e^{-\eta x^2}$，即可得到上述界。

取 $T_*=3/4$，$\eta_*=T_* e^{1/10}/128^2$，$B=(1-2e^{-4/T_*})e^{-0.004T_*}$。对 $0<T\le T_*$，

$$
 K\ge\frac{B e^{-1/10}(1-\sqrt{\pi\eta_*}/2)}{(4\pi T)^{3/2}},
 \quad
 K_\perp\ge\frac{B e^{-1/5}(1-5\sqrt{\pi\eta_*}/4)}{2T(4\pi T)^{3/2}} .
$$

第一项只保留 $L^2u\le T_*$，第二项只从 $L^2u$ 积分到 $T_*$。用 $\int d\mu=1$ 扣除尾项，令 $M=\pi^2/30-(L^2/(4\pi T_*))^{3/2}$。前项对应的负矩截断下界为 $M$，后项由 $\int_{L^2u}^{T_*}T^{-5/2}dT$ 给出 $M/3$。具体地，两个界都可用 $(u^{-3/2}-(T_*/L^2)^{-3/2})_+\ge u^{-3/2}-(T_*/L^2)^{-3/2}$。

$$
 \boxed{-\mathcal P(Lr_t)^4\ge BM\left[
 e^{-1/10}(1-\sqrt{\pi\eta_*}/2)+
 \frac{e^{-1/5}}3(1-5\sqrt{\pi\eta_*}/4)\right]>0.35 .}
$$

末步对 $0<R_0\le1/8$ 使用 $B>0.987$、$M>0.311$ 和 $\sqrt{\pi\eta_*}<0.013$。[有理数检查](../validation/test_window.py)复核了保守常数。代入 $R_0=1/8$ 得 $-\mathcal P>147000$，直接计算上式未取整的下界约为 $151385$。该值是下界，并未将完整的压差近似为这个数。

## 4. 当核心圆半径趋零

核心是欧氏三维基底的光滑中心。取 $\tau=0$ 从外区靠近中心，方位方向可用局部直角坐标中任一横向单位方向定义。每个有限反差解的紧致圆都没有缩成轴。写 $D=1/r_c$、$F_c=F(0)$，这里以 $s$ 为自变量。

**命题。** 固定 $L>0$ 和 $0\le m\le1$。对 [半径反差族](M4-family.md) 的 $c=1/2$ 及[临界族](M4-critical.md) 的 $c=1/\sqrt2$，都有

$$
 \boxed{\liminf_{D\to\infty}(L/D)^4(-\mathcal P_{\rm core})\ \ge\ \pi^2/30 .}
$$

证明只保留第一项的球谐单极子。其余项非负，故该系数无需等于完整平直空间的 $2\pi^2/45$。

由 $0\le u_s=(c/2)\sqrt{\nu Y f_{\rm geom}}\le c\sqrt{F_c}$，任取固定 $A>0$，在 $0\le s\le A/D^2$ 有

$$
 r\le r_*:=D^{-1}\exp(cA\sqrt{F_c}/D^2),\qquad
 y(A/D^2)\ge A\exp(-2cA\sqrt{F_c}/D^2).
$$

若 $F_c=o(D^4)$，则对任意固定 $a<A$，光学半径 $a$ 的球最终包含在该区间内。$V_0$ 的上界 $2F_c r_*^4+r_*^2$ 趋于 0。这两族的 $x_e=(1+\delta^{-2})^{1/4}$、$F_c\sim(3/5)x_e$、$\log D=(c/\sqrt2)\log x_e+O(1)$，均满足此条件。

对单极子，在 $[0,a]$ 上用自由 Dirichlet 核乘以势上界的衰减因子。取 $y\to0$ 前除以 $4\pi\rho^2$，有 $\rho/y\to1$。由一维镜像展开，自由部分中心值为

$$
 (4\pi T)^{-3/2}\left[1+2\sum_{j\ge1}(1-2j^2x)e^{-j^2x}\right],
 \qquad x=a^2/T .
$$

先保持 $a,T$ 固定令 $D$ 变大，然后令 $a$ 增大。每个 $a$ 可另取更大的固定 $A$。对任意固定热时间得到 $\liminf K(T)\ge(4\pi T)^{-3/2}$。对正测度 $\mu$ 用 Fatou 引理，得到命题。此过程未将高频极限与几何极限未经论证地互换。

[有限参数表](../results/window_pressure.csv)取 $A=4,a=3,T_*=3/4$，在验证光学区间长度后，用 $x_*=a^2/T_*$ 把方括号向下估计为 $1-4x_*e^{-x_*}(1+e^{-x_*})/(1-e^{-x_*})^3$，这是用 $j^2\ge j$ 与几何级数所得。表中 $M$ 还乘上这一因子和 $\exp[-T_*(2F_c r_*^4+r_*^2)]$。表内核心的方位贡献下界写作零，表示已舍弃该非负项。

### 相对于经典几何的量级

在直线解中，经典的正交 Ricci 分量差为 $\mathcal R_{\rm cl}=2B(w)/r^2$。核心处

$$
 \mathcal R_{\rm cl,c}=D^{-2}
 [2F_c-3c\sqrt{\nu_c(F_c-1)}]\sim1.2 x_e/D^2.
$$

同一单位下，令 $g_N=G_N/L_{\rm AdS}^2$。则 $8\pi g_N|\mathcal P|/\mathcal R_{\rm cl}$ 衡量仅该拓扑差项在 Einstein 方程中的相对大小。主算例 $r_t=0.05$ 处 $\mathcal R_{\rm cl}\simeq0.17490$，此比值大于约 $2.11\times10^7 g_N$。固定正 $g_N$ 和外部周期时，核心处的比值至少按 $D^{6-\sqrt2/c}$ 的量级增长。对 $c=1/2$ 指数约为 3.172，对 $c=1/\sqrt2$ 指数为 4。后者即使经典核心曲率有界，拓扑差项也不能一致地当作小扰动。

| 参数 | $D$ | 经典核心 Ricci 差 | $-\mathcal P_{\rm core}$ 的浮点下界值 |
|---|---:|---:|---:|
| normal | 22.198 | 0.21757 | $1.988\times10^5$ |
| $c=1/2,\ x_e\simeq10^4$ | 29.020 | 14.154 | $5.706\times10^5$ |
| $c=1/\sqrt2,\ x_e\simeq10^4$ | 117.102 | 0.86676 | $1.542\times10^8$ |
| $c=1/\sqrt2,\ x_e\simeq10^8$ | 11747.235 | 0.86950 | $1.562\times10^{16}$ |

这里取 $R_0=1/8$。所有数值均为外部曲率单位，未指定现实长度。拓扑项的符号与经典分量差相反。**尚不能判断总应力的符号或反作用后的几何。** 非紧覆盖的重整化项、其他场、量子态及自洽几何调整都可能改变结果。该推导依赖自由周期标量和无固定点的圆作用。若某条圆轨道在[正则轴](M4-axis.md)真正收缩为一点，解开角坐标不再给出穿过轴的光滑覆盖，不能套用这里的发散结论。

## 5. 验证及复现

- [45 组赤道数据](../results/window_equator.csv)与[50 组探测窗](../results/window_smear.csv)使用 Gamma 函数及两阶递推。独立测试由未来端向后积分出射模、由欧氏极点积分 Riccati 方程。表中 tail 只计截断，不含浮点舍入。
- [18 组压差下界](../results/window_pressure.csv)含两个位置、三种外周期对照及两条参数族。通过原始光学径距差分检验 $V_0$，用平直像和独立检查符号与系数。连续界由上面的解析论证给出，表中的具体取值采用浮点积分。
- [求解器](../solver/window.py) · [独立单元测试](../validation/test_window.py) · [跨表审计](../validation/audit_window.py)

~~~bash
python -m experiments.window --output reproduced
python -m validation.audit_window reproduced
python -m unittest validation.test_window -v
~~~
