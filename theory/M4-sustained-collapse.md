# M4 · 持续的圆周塌缩：成立的层次与不能跨越的结论

本节给出一个未来永久收缩的经典几何模型，以及可直接审计的观测阈值。它在每个有限时刻仍有三个局域空间方向，但固定物理分辨率的观测会在有限时间后一直趋近二维。空间切片在未来无穷时刻具有真正二维的度量空间极限。三项陈述不同，不能用其中一项替代另一项。

这是新引入的 Einstein 真空／自由标量路线，不是旧正则轴双标量作用量中的又一个解。其目的在于确立可证明的持续机制及边界，并为弦论中的世界面维数淬灭提供比较基准。下面的无限未来结论限于明确写出的经典理论；并未证明该收缩对普通物质和量子修正构成吸引子。

| 要求 | 本节结论 |
|---|---|
| 有限时刻，光滑空间的局域维数从 3 变成 2 | 未实现；在固定非退化光滑流形类别内不可能 |
| 空间切片在 $t\to\infty$ 的度量空间极限为二维 | 实现；固定物理尺度的 GH 误差不超过 $\pi b(t)/2$ |
| 给定分辨率，有限时间以后永久低于指定三维泄漏 | 实现；热半群范数有显式严格阈值 |
| 整个未来无曲率爆炸、无因果测地线终点 | 真空 Kasner 分支实现；过去端仍奇异 |
| 含任意物质、任意量子态的非线性稳定机制 | 未证明；已填充 KK 模和普通物质存在累积反作用 |

## 1. 理论、完整解及其未来

设 $\kappa=8\pi G$，无宇宙学常数，空间拓扑为 $\mathbb R^2\times S^1$。考虑
$$
 ds^2=-dt^2+a_0^2(t/t_0)^{4/3}(dx^2+dy^2)
       +b_0^2(t/t_0)^{-2/3}d\theta^2,
 \qquad \theta\sim\theta+2\pi,\quad t>0.
$$
这属于指数 $(2/3,2/3,-1/3)$ 的 Kasner 解。Kasner 原始构造见 [Kasner (1921), DOI 10.2307/2370192](https://www.jstor.org/stable/2370192)，亦可参阅[原文与编者导读重印](https://users.camk.edu.pl/akr/kasneredibiopap.grg.pdf)。圆周识别沿空间平移等距作用，因此不改变局域真空方程；它使负指数方向的物理收缩成为全局可观测量，避免将非紧方向的常数缩放误称作维数减少。

在正交标架中，直接由度量计算得
$$
 R_{\mu\nu}=0,\qquad
 R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma}=
 \frac{64}{27t^4}.
$$
因此未来的曲率减小。空间切片本身处处平坦，其圆周长度 $2\pi b(t)$ 与注入半径 $\pi b(t)$ 都趋于零。$t>0$ 时 $b(t)>0$，切片的局域拓扑和切空间维数始终为 3。

### 1.1 未来因果测地完备的证明

令 $s$ 为类时测地线的固有时或零测地线的仿射参数。平移 Killing 常数为
$$
 P_x=a^2\frac{dx}{ds},\quad P_y=a^2\frac{dy}{ds},\quad
 J=b^2\frac{d\theta}{ds}.
$$
归一化条件给出
$$
 \frac{dt}{ds}=\sqrt{\epsilon+\frac{P_\perp^2}{a^2}+
                               \frac{J^2}{b^2}},
 \quad P_\perp^2=P_x^2+P_y^2,\quad
 \epsilon=1\ \text{或}\ 0.
$$
对 $t\ge t_0$，右侧不大于某个依赖该测地线的 $C(1+t^{1/3})$，所以
$$
 s(\infty)-s(t_0)\ge\int_{t_0}^{\infty}
                      \frac{dt}{C(1+t^{1/3})}=\infty.
$$
在有界正时间区间内，$a,b$ 与其倒数有界，因果曲线的空间坐标速度也有界，故不会在有限 $t$ 无端逃离度量定义域。于是所有未来因果测地线均完备。更具体地，$J\ne0$ 时 $s\sim C_1t^{2/3}$；$J=0$ 的类时线有 $s\sim t$；$J=0$ 的非平凡零测地线有 $s\sim C_2t^{5/3}$。

该结论不是过去完备性。$t\downarrow0$ 时曲率发散。对一般 $a\propto t^p,b\propto t^{-q}$、$p\ge0$，纯圆周方向的零测地线满足 $ds\propto b\,dt$，未来仿射长度有限当且仅当 $q>1$。即使多项式曲率在 $t\to\infty$ 趋零，仍可能存在未来不完备；曲率标量不是完备性的替代判据。

## 2. 一般幂律的 NEC 完整分类

现在固定同一几何形式，但取
$$
 a=a_0(t/t_0)^p,\qquad b=b_0(t/t_0)^{-q},\qquad p,q>0.
$$
正交标架的 Ricci 分量为
$$
 t^2 R_{00}=-2p(p-1)-q(q+1),\quad
 t^2 R_{aa}=p(2p-q-1),\quad
 t^2 R_{\theta\theta}=-q(2p-q-1).
$$
Einstein 方程要求的源为
$$
 \kappa t^2\rho=p(p-2q),\quad
 \kappa t^2 P_a=p-q-p^2-q^2+pq,\quad
 \kappa t^2 P_\theta=2p-3p^2.
$$
对角源的 NEC 等价于两组主方向不等式：
$$
 \kappa t^2(\rho+P_a)=p(1-q)-q(1+q)\ge0,
 \qquad
 \kappa t^2(\rho+P_\theta)=2p(1-p-q)\ge0.
$$
第二式给 $p\le1-q$，故 $q<1$；第一式给 $p\ge q(1+q)/(1-q)$。两边相容恰好要求 $3q\le1$。因此
$$
 \boxed{0<q\le\frac13,\qquad
 \frac{q(1+q)}{1-q}\le p\le1-q.}
$$
WEC 再加 $\rho\ge0$，在这一范围内等价于
$$
 2q\le p\le1-q.
$$
所以在**这组各向同性平面、精确幂律、满足 NEC 的 ansatz** 中，圆周收缩最快的指数是 $q=1/3$，此时 $p=2/3$ 唯一，并且源恰好为零。这不是一般时空中的普适速度上限。

### 2.1 一个有明确健康物质作用量的相邻分支

取
$$
 S=\int\sqrt{-g}\,d^4x\left[\frac{R}{2\kappa}
                   -\frac12(\partial\phi)^2\right],
 \qquad
 p=\frac{1+q}{2},\quad
 \phi=A\log(t/t_0),\quad
 \kappa A^2=\frac{(1+q)(1-3q)}2,
$$
其中 $0\le q\le1/3$。这时 $2p-q=1$，标量方程
$\ddot\phi+(2H_a+H_b)\dot\phi=0$ 与所有 Einstein 方程同时成立，且
$\rho=P_i=A^2/(2t^2)$。$q=1/3$ 是真空端点；$q=0$ 圆周不缩，不属于持续降维实例。数据用 $q=1/3,1/5,1/10$ 三个分支。

### 2.2 为什么不直接使用恒定指数膨胀／收缩

若改取 $a=e^{Ht},b=e^{-ht}$，$H,h>0$，则
$$
 R_{00}+R_{\theta\theta}=-2H(H+h)<0.
$$
所以恒定正平面膨胀率与恒定圆周收缩率的组合违反 NEC，并且纯圆周零测地线具有有限未来仿射长度 $\int e^{-ht}dt$。这说明幂律解避免了两个具体障碍；没有证明它是唯一可能的持续收缩形式。

## 3. 固定物理尺度的几何塌缩

在每张固定 $t$ 的切片上作 $X=a(t)x,Y=a(t)y$，得到与
$\mathbb R^2\times S^1_{b(t)}$ 的等距同构。此变换只用于切片几何，不能当作消去四维动力学的坐标变换。

投影 $\pi_t:(X,Y,\theta)\mapsto(X,Y)$ 的距离差满足
$$
 0\le d_{M_t}(u,v)-|\pi_tu-\pi_tv|\le\pi b(t).
$$
以相同基点为心的闭球 $\overline B_{M_t}(o,L)$ 投影到整个闭圆盘
$\overline B_{\mathbb R^2}(0,L)$：圆盘内任一点取与基点相同的圆周角即可。该对应的 distortion 不大于 $\pi b$，故
$$
 \boxed{d_{GH}\big(\overline B_{M_t}(o,L),
                  \overline B_{\mathbb R^2}(0,L)\big)
        \le\frac{\pi b(t)}2\longrightarrow0.}
$$
这里 $L$ 是固定**物理**长度。若固定的是共动 $x,y$ 区间，平面区域本身会膨胀，不能直接套用此结论。我们证明的是 pointed 空间 GH 塌缩，不是四维 Lorentz 流形在有限时刻变成三维时空。

以圆上最短弧长 $z\in[-\pi b,\pi b]$ 积分，半径 $L$ 的内蕴球体积为
$$
 V_b(L)=\int_{-\min(L,\pi b)}^{\min(L,\pi b)}\pi(L^2-z^2)dz
 =\begin{cases}
 4\pi L^3/3,&L\le\pi b,\\
 2\pi^2bL^2-\frac23\pi^4b^3,&L\ge\pi b.
 \end{cases}
$$
体积增长维数 $d_V=\partial_{\log L}\log V_b$ 因而为
$$
 d_V=\begin{cases}3,&L\le\pi b,\\
 \displaystyle\frac2{1-\pi^2b^2/(3L^2)},&L\ge\pi b.
 \end{cases}
$$
原始三维体积趋零；若使用归一化测度 $d\mathrm{vol}/(2\pi b)$，球的测度才趋于平面圆盘面积 $\pi L^2$。必须说明测度归一化，不能把零体积极限写成普通面积不变。

给定 $0<\delta<1$，条件 $d_V\le2+\delta$ 等价于
$$
 b\le\frac L\pi\sqrt{\frac{3\delta}{2+\delta}}.
$$
取幂律收缩即可得到有限的永久阈值
$$
 t_V=t_0\max\left\{1,
 \left[\frac{\pi b_0}{L}\sqrt{\frac{2+\delta}{3\delta}}\right]^{1/q}
 \right\}.
$$

## 4. 热核、KK 能隙与可审计的永久阈值

以下只对某张空间切片冻结度量，令扩散时间 $\sigma>0$。它不是 Lorentz 时空传播子的定义。取空间 Laplace 算子非正，则对角热核为
$$
 K_b(\sigma)=\frac1{4\pi\sigma}\frac1{2\pi b}\Theta(u),
 \quad u=\frac\sigma{b^2},\quad
 \Theta(u)=1+2\sum_{n\ge1}e^{-un^2}.
$$
于是
$$
 d_s=-2\partial_{\log\sigma}\log K_b
 =2+\frac{4u\sum_{n\ge1}n^2e^{-un^2}}
             {1+2\sum_{n\ge1}e^{-un^2}}.
$$
Poisson 变换 $\Theta(u)=\sqrt{\pi/u}\Theta(\pi^2/u)$ 同时给出小 $u$ 的稳定数值表示。任意有限 $b>0$ 都有
$$
 \lim_{\sigma\downarrow0}d_s=3,\qquad
 \lim_{t\to\infty}d_s(t,\sigma)=2\quad(\sigma>0\text{ 固定}).
$$
两种极限顺序不同。计算表显示的精确整数 2 或 3 可能来自浮点舍入；有限 $u>0$ 的解析维数并未突然变成二维。

令 $P_0$ 为圆周零模投影。平面 Fourier 变换与圆周谱直接给出**精确算子范数**
$$
 \boxed{\left\|e^{\sigma\Delta}(I-P_0)\right\|_{L^2\to L^2}
        =e^{-\sigma/b^2}.}
$$
这比一条热核曲线更明确：它控制所有非零圆周模在该扩散分辨率下的最大传播权重。给定 $0<\varepsilon<1$，
$$
 t_\varepsilon=t_0\max\left\{1,
 \left[\frac{b_0^2\log(1/\varepsilon)}\sigma\right]^{1/(2q)}\right\}
$$
保证**所有** $t\ge t_\varepsilon$ 都有非零模范数不大于 $\varepsilon$。这是公式的单调性证明，不是从有限时长模拟外推。

### 4.1 谱维数 $2.01$ 的有理数证书

对 $u\ge1$，用 $n^2\ge n$ 有
$$
 0<d_s-2\le B(u):=
 \frac{4ue^{-u}(1+e^{-u})}{(1-e^{-u})^3}.
$$
写 $z=e^{-u}$，则
$\partial_u\log B=1/u-1-z/(1+z)-3z/(1-z)<0$，因此 $B$ 在此区间递减。
完全有理数的有限 Taylor 下界给
$$
 e^9>\sum_{k=0}^{32}\frac{9^k}{k!}>8000.
$$
所以对所有 $u\ge9$，
$$
 d_s-2<B(9)
 <36\frac{(1/8000)(1+1/8000)}{(1-1/8000)^3}
 =\frac{2304288000}{511808023999}<\frac1{100}.
$$
从而 $b\le\sqrt\sigma/3$ 是永久 $d_s<2.01$ 的严格充分条件。
例如 $t_0=b_0=1,\sigma=10^{-2}$ 的真空分支，在 $t\ge27000$ 已满足该谱维数证书；并非要求等到 $t=\infty$ 才出现任何有效二维行为。

### 4.2 截断误差和 KK 解释

求和代码对大 $u$ 直接求 Fourier 级数，小 $u$ 使用 Poisson 级数。设剩余级数从 $k=N+1$ 起，$z=e^{-v(2k+1)}$、$A=e^{-vk^2}$，由
$(k+j)^2\ge k^2+(2k+1)j$ 得
$$
 \sum_{n=k}^{\infty}e^{-vn^2}\le\frac A{1-z},
$$
$$
 \sum_{n=k}^{\infty}n^2e^{-vn^2}\le
 A\left[\frac{k^2}{1-z}+\frac{2kz}{(1-z)^2}
              +\frac{z(1+z)}{(1-z)^3}\right].
$$
输出的 tail 字段控制级数截断，未包含浮点舍入误差；有理数证书才是不依赖机器精度的永久阈值证明。

对无质量点粒子型场，冻结切片的 KK 质量为 $m_n=|n|/b$。给定实验能量 $E$，当 $Eb\ll1$ 时非零 KK 模不能被低能实验新激发。尺度变化的绝热量
$$
 \frac{|\dot m_1|}{m_1^2}=q\frac bt,
 \qquad \max(|H_a|,|H_b|)/m_1=\max(p,q)\frac bt
$$
趋零。固定探针长度 $\sqrt\sigma$ 相对膨胀时间 $t$ 的比值也趋零，因此晚期的冻结切片诊断有明确的绝热区间。能隙增大不意味着已存在的 KK 粒子消失；下一节说明这一区别为何重要。

## 5. 持续精确解与物理稳健性必须分开

真空 Kasner 是完整经典解，永久收缩已由解析式实现。但向其中加入有限密度的物质并继续沿同一几何无限外推通常不自洽。以下仅作稀薄、无碰撞测试组分估计，尚未重解含这些组分的 Einstein 演化。

真空体积因子 $a^2b\propto t$，守恒粒子数密度 $n\propto t^{-1}$。比较物质曲率源 $\kappa\rho$ 与背景曲率尺度 $t^{-2}$：

| 组分 | 单粒子晚期能量 | 测试能量密度 | 相对反作用 $\kappa\rho t^2$ |
|---|---|---|---|
| 非零圆周动量的辐射 | $1/b\propto t^{1/3}$ | $t^{-2/3}$ | $t^{4/3}$ |
| 仅有平面动量的辐射 | $1/a\propto t^{-2/3}$ | $t^{-5/3}$ | $t^{1/3}$ |
| 冷无压物质 | 常数 | $t^{-1}$ | $t$ |

若初始相对载荷为 $r_0\ll1$、表中指数为 $s$，测试近似约在 $t/t_0\sim r_0^{-1/s}$ 失效。表中的时间是反作用估计，不是塌缩终止时间，也不证明一定反弹。对自由标量分支仍有体积 $\propto t$，已填充圆周动量的相对载荷增长为 $t^{1+q}$。

量子场的真空应力、粒子产生、弦绕数或其它紫外自由度也不包含在经典解中。不能只凭曲率趋零便断言任意微观理论在 $b\to0$ 都受控；小圆周本身会改变该理论的轻态谱。因而本节给出的是严格的经典持续几何机制与有效维数阈值，还不是一个已验证的普适宇宙终态。

## 6. 有限时刻真正失去局域维数的条件性障碍

取一个固定光滑四维 Lorentz 流形，度量光滑且非退化，并使用规则的类空 Cauchy 切片。每张切片的诱导度量是正定三维双线性型。在任意紧坐标邻域与紧时间区间上，其最小特征值有正下界；局域切空间不会从三维变为二维。全局双曲时空的光滑 Cauchy 分解严格结果见 [Bernal–Sánchez (2003)](https://arxiv.org/abs/gr-qc/0306108) 与[光滑时间函数和度量分解 (2005)](https://arxiv.org/abs/gr-qc/0401112)。

因此，一个在开区域内自由作用的空间圆周若在有限时间整体变成零长，必有某项假设失效：度量退化、流形／拓扑描述改变、规则 Cauchy 演化终止，或需要新的自由度。该结论不能禁止不在这些假设内的量子引力或弦世界面转变。普通轴上旋转轨道消失也不是反例：笛卡尔坐标中的完整空间仍为原维数，轴附近的小球仍具有三维体积增长。

### 6.1 Compact Milne：曲率有界不等于平滑降维

考虑
$$
 ds^2=-du^2+dx^2+dy^2+c^2u^2d\theta^2,
 \quad u>0,\quad\theta\sim\theta+2\pi,\quad c>0.
$$
取 $u=t_*-t$，这是有限未来时间内收缩为零的圆周。所有曲率张量在 $u>0$ 为零；共动类时线在有限固有时到达 $u=0$。所以“有限时间缩圆必定曲率发散”是错误论据。

覆盖空间坐标
$$
 T=u\cosh(c\theta),\qquad Z=u\sinh(c\theta)
$$
把二维因子化为 Minkowski 度量，而周期识别成为 rapidity 为 $2\pi c$ 的离散 Lorentz boost。$T=Z=0$ 是该作用的固定平面，识别群在此不能产生一个规则 Lorentz 流形端帽。相关 compactified Milne 模型与奇异连接问题可参见 [Tolley–Turok–Steinhardt, hep-th/0306109](https://arxiv.org/abs/hep-th/0306109)。

还可直接计算绕圆一周的正交标架平行移动：
$$
 H=\begin{pmatrix}
 \cosh(2\pi c)&-\sinh(2\pi c)\\
 -\sinh(2\pi c)&\cosh(2\pi c)
 \end{pmatrix}.
$$
其值独立于 $u$，始终不等于单位阵。若这些收缩圆周能在光滑 Lorentz 邻域内塌成规则点，圈应变成该邻域内的微小可缩闭路，光滑联络的 holonomy 应趋于单位阵；这里不成立。把它延展到含 Misner 型因果结构的其它区域也不能证明出现了一个规则二维空间的持续时间段。本节的单元测试从坐标联络直接积分平行移动，独立验证此非平凡 holonomy。

### 6.2 Bubble of nothing 不是留下二维空间

Witten 的 [Kaluza–Klein 真空不稳定性 (1982)](https://doi.org/10.1016/0550-3213(82)90007-4) 描述圆周在泡壁上封口、泡壁向外扩张的通道；泡内部缺失的是时空本身，不是一块继续存在的低维物质空间。现代一手研究也明确把这种衰变解释为时空的消失，见 [Draper–Garcia Garcia–Lillard (2021)](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.104.L121701)。泡壁的维数不能代替存活时空体积的维数。

另一个值得追踪的类别是世界面维数淬灭。它通过使嵌入场及其伙伴变重、调整 dilaton 补偿中心荷，而不要求在固定光滑 Lorentz 流形内将度量秩削减。它因此不受上述有限维光滑类别论证直接排除。其适用时间极限、稳定终态与强耦合区域必须在独立构造中验证，不能由本节经典定理代替。

## 7. 文件、数据与验证范围

本路线文件：`solver/compact_kasner.py`、`experiments/compact_kasner.py`、`validation/test_compact_kasner.py` 与 `validation/audit_compact_kasner.py`。生成数据为 4 表共 234 行：

| 文件 | 行数 | 内容 |
|---|---:|---|
| `compact_kasner_history.csv` | 183 | 三个经典分支，各 61 个时刻；几何、源、热核与体积维数 |
| `compact_kasner_thresholds.csv` | 18 | 不同扩散长度、泄漏容许量的永久阈值 |
| `compact_kasner_nec.csv` | 24 | NEC/WEC 的幂律指数区域，包含可行边界外控制 |
| `compact_kasner_probe.csv` | 9 | 三类测试物质的反作用失效估计，明确标注固定背景 |

7 项单元测试分别从原始坐标度量的 Christoffel／Riemann 张量、原始八维测地线方程、独立 Fourier 和数值对数导数、球体积积分、精确有理数证书及联络平行移动验证关键结论。保存表审计不调用生成器；曲率从原始度量重算，热核由直接 Fourier 级数重算，所有阈值独立重建。

```bash
OPENBLAS_NUM_THREADS=1 python -m unittest validation.test_compact_kasner -v
OPENBLAS_NUM_THREADS=1 python -m experiments.compact_kasner
OPENBLAS_NUM_THREADS=1 python -m validation.audit_compact_kasner
```

数据记录的是有限样本。永久性来自第 1–4 节的解析估计，稳定性限制来自第 5 节；代码不能把这两种证据等级交换。
