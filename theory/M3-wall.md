# M3 × M4 · 小圆区域能测到哪些量子模式？

**在两种厚壁背景上，所有紧致方向波数的径向谱底都相同，但它们在同一地点的权重相差极大。** 例如在新几何的圆半径比 $r=0.05$ 处，取零裸质量、径向谱参数 $k=1$，锥侧单位入射振幅。外半径为 $1/8$ 时，第一非零模的径向振幅平方约为 $10^{-821.46}$，零模约为 $10^{-1.32}$。这些数是归一化的驻波强度，不能解释成穿透概率或粒子产生数。

本节还给出一个与量子态有关的局域比较。在该半径面上，对场先沿方位圆平均，再比较欧氏态与出射基准的紧致方向梯度平方。外半径为 $1/8$ 时，两者的差在选定单位下严格小于 $4\times10^{-85}$，涵盖所有径向谱参数和非零紧致模。这个界依赖选态、平均方式和位置，未控制完整的重整化应力张量。

## 1. 外区几何与分离变量

采用[上轮厚壁](M4-thick.md)和[本轮有源背景](../solver/normal.py)，表中分别记为 thick 和 normal。三维爱因斯坦标架的渐近 AdS 长度取 1。用 $s$ 表示该标架的径向固有距离，$q=\log b$，$r=e^u$ 是紧致圆半径与外半径 $R_0$ 的比。取
$$
 ds_4^2=r^{-2}\left[ds^2+b^2(-d\tau^2+\cosh^2\tau\,d\phi^2)\right]+r^2 d\theta^2.
$$
$\phi$ 的周期为 $2\pi$，$\theta$ 的周期为 $2\pi R_0$。记 $h=1/R_0=1$ 或 8，紧致波数 $n=jh$，$j\in\mathbb Z$。所有表中的 n 都是波数。因此外半径为 $1/8$ 时，第一非零模要读 $n=8$。厚壁背景的参数为
$$
 G=(db/ds)^2=1+b^2F,\quad F=1+f,\quad
 z=(1+b^2)^{-1/2},\quad y=1-z^2,\quad T=1+yf,\quad
 \nu=z f_z/f,\qquad F_q=-\nu y f.
$$
旧背景 $f=100z(z/(z+10^{-4}))^7$、$c=1$，新背景 $f=60z^4/(z^2+10^{-8})^{7/4}$、$c=0.9$。两者 $u_q=(c y/2)\sqrt{\nu f/T}$，外边界 $u=0$。

取质量 $m\ge0$ 的自由、最小耦合实标量试验场。这里研究的是额外探针，未计入产生背景的物质场和引力扰动之间的混合。由 $\sqrt{-g_4}=r^{-2} b^2\cosh\tau$，将 $\Phi=R(s)Y(\tau)e^{i\ell\phi+in\theta}$ 代入 Klein–Gordon 方程，得
$$
 -\partial_s(b^2\partial_s R)+b^2(m^2/r^2+n^2/r^4)R=\lambda R,
 \qquad
 Y''+\tanh\tau\,Y'+(\lambda+\ell^2\operatorname{sech}^2\tau)Y=0 .
$$

径向内积的权重是 $ds$。取 $dx=ds/b=dq/\sqrt G$，在锥侧约定 $x-q\to0$。令 $\psi=\sqrt b\,R$，则 $|R|^2ds=|\psi|^2 dx$，方程为
$$
 -\psi_{xx}+(1/4+W)\psi=\lambda\psi,\qquad
 W=b^2\left[Q+\frac{m^2}{r^2}+\frac{n^2}{r^4}\right],\qquad
 Q=\frac{3F+F_q}{4}.
$$

## 2. 谱底、边界与通量

对两个背景都有 $(\nu-1)f<1$。旧解的左端至多 0.07。新解令 $w=10^{-8}/(z^2+10^{-8})$，左端不超过 $2.1(1-w)^2 w^{3/4}\le2.1(1-w)^2\sqrt{w}<1$。故
$$
 Q=\frac{3+(3-\nu y)f}{4}>\frac{2+2f}{4}>0.
$$
同样，$y^2\nu f\le yf+(\nu-1)_+ f < 1+yf$，从而 $2u_q<1$，$b/r^2$ 沿外向严格增加。

- **AdS 端。** 当 $b\to\infty$，$d=x_{\infty}-x\sim1/b$，$W\sim(3/4+m^2+n^2)/d^2$。选择无外加源的快衰减支 $\psi\propto d^{1/2+\sqrt{1+m^2+n^2}}$。慢支不在径向 $L^2$ 中，临界的 $m=n=0$ 情形也对数发散。这是反射边界。
- **光锥端。** $b\to0$ 时 $x\to-\infty$，$W=O(e^{2x})$。对 $k=\sqrt{\lambda-1/4}>0$，归一化为 $\psi\sim e^{ikx}+\mathcal R e^{-ikx}$。径向流 $\operatorname{Im}(\bar\psi\psi_x)=\operatorname{Im}(b^2\bar R\partial_s R)$ 守恒，AdS 端为零，故 $|\mathcal R|=1$。不能同时要求非零解在锥侧纯单向且在外侧快衰减。单色模的 $R$ 带 $b^{-1/2\pm ik}$，只在广义谱意义下使用，不能把单模当作跨锥光滑的经典场。

**每个 $n$ 的谱集均为 $[1/4,\infty)$，无径向束缚态。** 二次型排除 $\lambda<1/4$，底点等号要求 $\int(|\psi_x|^2+W|\psi|^2)dx=0$，故也无底点本征态。任取 $k\ge0$，用单位范数的光滑长窗截断 $e^{ikx}$，令窗宽趋于无穷，同时将窗整体移向锥侧，导数误差和 $W$ 一致趋零，给出近似本征序列。对 $k>0$，把 $(\psi,\psi_x/k)$ 转入自由振子旋转基底，剩余系数矩阵范数不超过 $W/k$，在锥端可积。基解矩阵趋于可逆常矩阵（行列式恒为 1），非零解有非零振荡尾，不能平方可积。

这里的 $\lambda$ 是切片分离常数。局域观察者仍会测到紧致动量 $|n|/r$。谱底统一来自光锥附近的红移，不能由此推断半径为 0.05 处的局域能隙消失。

## 3. 时间模式与选态

令 $v=\sqrt{\cosh\tau}\,Y$，则
$$
 v''+\left[k^2+(\ell^2-1/4)\operatorname{sech}^2\tau\right]v=0.
$$
每个切片时间模式取 $v\bar v'-\bar v v'=i$。对固定 $k>0$，in、out 两组分别在 $\tau\to-\infty,+\infty$ 与 $e^{-ik\tau}/\sqrt{2k}$ 一致。用 $t=(1+\tanh\tau)/2$，抽去 $[t/(1-t)]^{-ik/2}$ 后，超几何参数为 $1/2\pm\ell, 1-ik$。连接公式给出 $|\beta|^2=\cos^2(\pi\ell)/\sinh^2(\pi k)$。

另取下欧氏半球正则的解。欧氏极角 $\vartheta=\pi/2-i\tau$，$a=\log\tan(\vartheta/2)$。对欧氏角函数 $Y_E$ 的对数导数 $P=\partial_a\log Y_E$ 解
$$
 P'=\ell^2+(k^2+1/4)\operatorname{sech}^2 a-P^2,\qquad P(-\infty)=|\ell|.
$$
赤道处以 $v(0)=1/\sqrt{2P(0)}$、$v'(0)=-iP(0)v(0)$ 继续到洛伦兹区。两组相对 out 基准的系数为
$$
 N_{\rm in}=\frac{1}{\sinh^2(\pi k)},\qquad
 N_E=\frac1{e^{2\pi k}-1}.
$$
第二式来自欧氏模的负频、正频振幅比 $e^{-\pi k}$ 及 Wronskian 归一化。可核对 [Bousso、Maloney 和 Strominger §3，特别是式 3.36 之后的变换](https://arxiv.org/pdf/hep-th/0112218#page=19)及 [Jiang，式 24](https://arxiv.org/pdf/2004.06251#page=6)。这些切片公式是已知 de Sitter 模结果。

为什么欧氏正则性和锥侧平面波可以同时使用？在欧氏化的几何上，切片变为单位二球。若先按球谐阶 $L$ 展开欧氏 Green 函数，径向算子为上述径向算子加 $L(L+1)$。锥侧可积支为 $\psi\sim e^{(L+1/2)x}$，给出 $R\sim b^L$，即球心正则支。若先按径向谱展开，同一逆算子对每个 $k$ 给出二球上的 $(-\Delta_{S^2}+1/4+k^2)^{-1}$。这说明欧氏构造在谱叠加后的选支相容。本文只计算外区，不宣称已经在完整延拓上构造唯一的四维 Hadamard 态。

| $k$ | in 对 out | 欧氏对 out |
|---:|---:|---:|
| 0.25 | 1.325224 | 0.262434 |
| 1 | 0.007498 | 0.001871 |
| 2 | $1.395\times10^{-5}$ | $3.487\times10^{-6}$ |

对固定 $k$，系数与 $n,\ell$ 均无关。对全部 $\ell$ 直接求和没有有限结果。in/out 的模比较不构成唯一的粒子产生率，不能据此做引力反作用。特别是非欧氏 de Sitter 选态存在短距离问题，见 [Brunetti、Fredenhagen 和 Hollands](https://arxiv.org/abs/hep-th/0503022)。

## 4. 整个紧致模塔的解析控制

令 $b_t$ 是 $r_t=0.05$ 处的 $b$，本节取 $0\le m\le1$。估计均针对锥侧单位入射振幅。两套几何通用的粗界为
$$
 b_t>0.32,\qquad r\ge1/24,\qquad F\le101 .
$$
[有理区间检验](../solver/wall_modes.py)的 radius_bounds 对 $-u$ 的正积分核 $c\sqrt{\nu f/(1+yf)}/(2z)$ 逐区间夹逼。在 $[a,b]$ 上，下界取 $\nu(b), f(a), y(a)$ 与分母 $2b$，上界反取，因为 $f$ 增、$\nu,y$ 减。对 $[2^{-48},1]$ 每个二倍区间均分 128 段，四次根与平方根用整数向下和向上取整。在更小的 $z$，旧解用 $f\le100z,\nu\le8$ 将遗漏积分限在 $10^{-5}$ 以下，新解用 $f\le60\sqrt z,\nu\le4$ 限在 $31/4096$ 以下。两解在 $z=0.95$ 的下和均大于 3，$z=1$ 的上和均小于 3.17。用指数级数检验 $e^3>20$、$e^{3.17}<24$ 即得上述界。

### 锥侧归一化和穿越禁阻区

写 $N=|n|\ge1$，$a=\min(b_t,k/(400N))$。令 $P=|\psi_x|^2+k^2|\psi|^2$，则 $|P_x|\le WP/k$。锥侧 $P\to4k^2$，故
$$
 P(a)\le4k^2\exp\left(\frac{a^2}{2k}[3\times101/4+24^2+24^4N^2]\right)
 \le4k^2 e^{1.04k}.
$$
这里 $dx=db/(b\sqrt G)\le db/b$。若 $a<b_t$，从 $a$ 开始 $W\ge k^2$，因为 $b/r^2$ 递增且 $r(a)\le1/20$。取适当常相位后，快衰减支在这段为正且向外递减。由 $\psi_{xx}=(W-k^2)\psi$，从外端反向推进时，正值和负斜率保持。因此对全部 $k$ 有 $|\psi(b_t)|^2\le4 e^{1.04k}$。

当 $0<k\le12N$，还有 $a\le0.03$。依次取三段 $[d,2d]$，其中 $d=0.04,0.08,0.16$。每段
$$
 W-k^2\ge\lambda_d^2=N^2[(400d)^2-144],\qquad
 \Delta x_d\ge\frac{\log 2}{\sqrt{1+101(2d)^2}}.
$$
由 $\log2>0.69$，三个 $\lambda_d\Delta x_d$ 依次至少为 $(5.6,10.8,12.8)N$。从大 $b$ 反向推进，正解及其反向斜率至少按常系数 $\lambda_d^2$ 的双曲函数传播。这可由常系数方程加非负源的积分公式得到。外两段各为振幅贡献至少一个 $\cosh$ 因子，最内段对 $|\psi_x(a)|$ 贡献至少 $\lambda_{0.04}\sinh(\lambda_{0.04}\Delta x_{0.04})$。合并 $\cosh t\ge e^t/2$，$t\ge5.6$ 时 $\sinh t\ge e^t/3$，以及 $\lambda_{0.04}>10N$，得到
$$
 \boxed{|\psi(b_t)|^2\le \frac{6 k^2}{N^2}\exp(1.04k-58N),\qquad 0<k\le12N.}
$$
没有使用 WKB 近似。$k^2$ 因子控制了低 $k$ 的时间模增强。

### 从谱重叠到角平均场的有限差

一个便于复核的谱诊断是
$$
 I_h=\sum_{j\ne0} n^2\int_0^\infty |\psi_{kn}(b_t)|^2 N_{\rm in}(k)\,dk.
$$
在 $k\le12N$ 区间，$\int_0^\infty k^2 e^{1.04k}N_{\rm in}dk<0.4$，可在 1 处分段用 $N_{\rm in}\le1/(\pi k)^2$ 和 $N_{\rm in}\le5e^{-2\pi k}$。另一段用全 $k$ 界，合并正负波数得
$$
 I_h\le\sum_{j=1}^\infty [5e^{-58jh}+8(jh)^2 e^{-60jh}].
$$
$h=1$ 时 $I_h<5\times10^{-25}$，$h=8$ 时 $I_h<2\times10^{-201}$。它是谱重叠，未含时间波函数和相干项。

再令 $\bar\Phi=(2\pi)^{-1}\int d\phi\,\Phi$，只取 $\ell=0$。对 $D=\langle(\partial_{\hat\theta}\bar\Phi)^2\rangle_E-\langle(\partial_{\hat\theta}\bar\Phi)^2\rangle_{\rm out}$，按相同模分解先作差再积分。径向单位入射模除以 $\sqrt{2\pi}$ 得 $\delta(k-k')$ 归一化，两个圆再除以 $\sqrt{2\pi}\sqrt{2\pi R_0}$。角梯度乘 $in/r_t$。欧氏与 out 的转换包含干涉项，故
$$
 \big| |v_E|^2-|v_{\rm out}|^2\big|
 \le2\left(N_E+\sqrt{N_E(1+N_E)}\right)|v_{\rm out}|^2
 =\frac{2|v_{\rm out}|^2}{e^{\pi k}-1}.
$$
利用从未来端迭代的 Volterra 积分方程，把自由传播核 $|\sin k(t-\tau)|/k$ 以 $t-\tau$ 代替。各阶有序积由 $\int_\tau^\infty(t-\tau)\operatorname{sech}^2t\,dt=\log(1+e^{-2\tau})$ 的幂除以阶乘控制。故对 $\ell=0,\tau\ge0$，
$$
 |v_{\rm out}|^2\le \frac{(1+e^{-2\tau})^{1/2}}{2k},\qquad
 |D|\le\frac{\sqrt2}{8\pi^3R_0 b_t r_t^2\cosh\tau}
 \sum_{j\ne0} n^2\int_0^\infty \frac{|\psi_{kn}(b_t)|^2}{k(e^{\pi k}-1)}\,dk.
$$
对每个 $N$ 再以 $12N$ 分段。低段用 $\int_0^\infty k e^{1.04k}/(e^{\pi k}-1)\,dk<1.2$，在 1 处分割后两项至多为 $e^{1.04}/\pi$ 和 $1.05/4$。高段用 $1/k\le1/(12N)$、$\pi-1.04>2.1$。上式求和积分不超过
$$
 \sum_{j=1}^\infty\left[15e^{-58jh}+\tfrac12 jh e^{-25jh}\right].
$$
代回前因子可得
$$
 \boxed{ |D|<10^{-10}\quad (R_0=1),\qquad |D|<4\times10^{-85}\quad (R_0=1/8).}
$$

这是两种选态下同一角平均量的差，积分包括完整的紧致塔和全部 $k>0$。零紧致模的该梯度恰为零。未对全体方位模式求和，也没有把各个态的发散真空项单独赋值。不能由此断言完整量子应力小、没有 Casimir 能，或量子反作用足以忽略。

## 5. 数值表和独立核验

在 $r_t=0.05$ 处，$m=0,k=1$ 的 $\log_{10}|\psi|^2$ 如下。

| 几何 | $n=0$ | $n=1$ | $n=2$ | $n=8$ | $n=16$ |
|---|---:|---:|---:|---:|---:|
| thick | −1.39470 | −89.93087 | −179.29348 | 未算 | 未算 |
| normal | −1.31723 | −103.37522 | −206.12291 | −821.46198 | −1641.42184 |

[主程序](../solver/wall_modes.py)从 $q=17$ 处的 AdS 快支向内积分到 $q=-19$，相对容差 $2\times10^{-11}$。同步演化 $u$，每小段将 $\psi,\psi_q$ 按同一正数重标，累计对数。最终用 $|A|=\tfrac12\sqrt{\psi^2+G\psi_q^2/k^2}$ 归一化。相位按 $x-q\to0$ 约定。输出极小权重的对数，避免双精度下溢。收紧到 $q\in[-22,19]$、相对容差 $8\times10^{-13}$，表内选定组对数变化均小于 $8\times10^{-9}$。这只衡量数值收敛，未对各点作区间认证。

[独立检验](../validation/test_wall_modes.py)用 RK45 直接求 $R$ 与 $b^2\partial_sR$，绕开 Liouville 势与分段重标。在两种背景、$n=0,1$ 复核表中对数。时间模用 $[-20,20]$ 及欧氏半球的有限起点 $-20$，40 组样本的 Wronskian 最大漂移低于 $5.6\times10^{-12}$，占据与精确式最大差低于 $2\times10^{-12}$。时间模比较使用 $\tau$，不能直接代入[均匀永久收缩模型](M3.md)的 $r^{-3}$ 规律。

[114 条径向数据](../results/modes_radial.csv) · [16 组收敛](../results/modes_checks.csv) · [40 条时间模对照](../results/modes_time.csv)

~~~bash
python -m experiments.wall_modes --output results
python -m unittest validation.test_wall_modes -v
python -m validation.audit_modes
~~~
