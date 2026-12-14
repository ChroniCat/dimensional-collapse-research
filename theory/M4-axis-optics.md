# M4 × 可视化：有限云的同时形状与迟滞光像

此前页面绘制中心落体者的 Fermi 同时面。本轮加入一个具体相机，沿原四维度量的零测地线计算它在同一接收事件看到的发光节点。几何、有限冷初态和自由世界线都沿用第七轮；相机模型另行明确，未把同时面上的投影直接叫作照片。

**解析结果：** 对本研究的 55 点 FCC 云，中心穿轴事件的直接光像，其两个角均方根尺度分别为 $O(a)$ 与 $O(a^2)$，短轴／长轴之比为

$$
\frac{\sigma_{\rm minor}}{\sigma_{\rm major}}
=\frac1{r_i}\sqrt{\frac{35}{48}}\,a+O(a^3)
=0.9487917376\,a+O(a^3),\qquad r_i=0.9.
$$

这与同一个有限云在 Fermi 同时面上的三个空间主尺度不是同一观测量。相机图像本来就在二维屏幕上；图像薄或近似成线，不能据此判定物体或空间的精确维数。

## 1. 相机与发光节点

固定 $\ell=1$ 的背景：

$$
ds^2=\frac{dp^2+dq^2}{1+p^2+q^2}
 +(1+p^2+q^2)(-d\tau^2+\cosh^2\tau\,d\phi^2).
$$

相机位于 $p=q=0,\phi=\alpha$，主算例 $\alpha=0.05$ 弧度。它的世界线是测地线，固有时间就是 $\tau_o$。其正交空间标架为

$$
e_p=\partial_p,\quad e_q=\partial_q,\quad
e_\phi=\operatorname{sech}\tau_o\,\partial_\phi .
$$

各节点按初始中心的空间指数映射建立，初速度取 $\tau=0$ 切片未来单位法向。对起点 $(p_0,q_0,\phi_0)$，记 $R_0^2=p_0^2+q_0^2$，精确冷世界线为

$$
(p,q)=\frac{\cos\tau}{\sqrt{1+R_0^2\sin^2\tau}}(p_0,q_0),
\quad \phi=\phi_0,
\quad U^\tau=\frac{1+R_0^2\sin^2\tau}{\sqrt{1+R_0^2}}.
$$

必要时对初始与末端附近作光滑世界线延拓，从而不人为截断光锥上的节点。节点被视为不反作用于背景的持续发光测试标记；这里仅计算方向与频率转移，不加入亮度、遮挡、曝光、散射、材料内力或辐射反作用。

相机像使用同一接收时间而非同一发光时间。这个区别在相对论成像中已有标准讨论，例如 [Terrell (1959)](https://doi.org/10.1103/PhysRev.116.1041)。同时性和零测地线端点的几何构造可参见 [Poisson、Pound 与 Vega](https://arxiv.org/abs/1102.0529)。下文的零锥方程和有限云系数是针对当前背景的直接推导。

## 2. 共形乘积给出精确零锥方程

复用已验证的共形分解，令 $R=\sqrt{p^2+q^2}=\sinh\rho$、$\beta=\arctan R$，则

$$
g=\sec^2\beta\left[
g_{\mathrm{dS}_2}+d\beta^2+\tfrac14\sin^2(2\beta)d\xi^2
\right].
$$

括号内是 $\mathrm{dS}_2(1)\times S^2(1/2)$ 的乘积，球面南极对应原几何的外端，不属于内域。零测地线的无参数轨迹在共形变换下不变。相机位于球面北极，直接球面弧长等于发光点的 $|\beta|$。

两端的 de Sitter 嵌入内积为

$$
Z=-\sinh\tau_o\sinh\tau_e
 +\cosh\tau_o\cosh\tau_e\cos(\phi_e-\alpha).
$$

在选定的直接支上，de Sitter 的类时长度为 $\operatorname{arccosh}Z$，恰好与球面弧长抵消。因此精确零锥条件为

$$
\boxed{N:=Z-\cosh\beta_e=0,\qquad \tau_e<\tau_o.}
$$

不纳入经过外边界再返回的光路。主算例中的球面短弧位于内域，坐标间隔也处在所用直接分支内。数值对每条类时世界线求这个方程，并检查过去指向、唯一的附近根和单位天空方向；独立 Hamilton 零测地线积分复核端点。

对于中心固有时间 $\lambda$ 对应的发光事件，

$$
p_c=\frac{r_i}{\sqrt{1-r_i^2}}\cos\lambda,\qquad
\tau_c=\operatorname{atan2}\!\left(\sin\lambda,
\frac{\cos\lambda}{\sqrt{1-r_i^2}}\right).
$$

记 $A=\cosh\tau_c\cos\alpha$、$B=\sinh\tau_c$，在 $A>|B|$ 的分支上，中心光的接收时间可显式写为

$$
\tau_o=\operatorname{atanh}(B/A)
 +\operatorname{arccosh}\frac{\cosh\beta_c}{\sqrt{A^2-B^2}}.
$$

主相机 $\alpha=0.05$ 可以接收本研究整个 $\lambda\in[0,\pi]$ 的中心事件。换成 $\alpha=0.1$，末端事件已在其未来视界以外；程序对此报错，不给一个虚构的接收图像。这是所选观察者的因果限制。

## 3. 天空方向和频率

为光滑处理穿轴，沿每条节点世界线使用有符号纬度

$$
\beta_e=\arcsin\left(\frac{R_0}{\sqrt{1+R_0^2}}\cos\tau_e\right),
\qquad \widehat u_0=(p_0,q_0)/R_0.
$$

令

$$
P=\partial_{\tau_o}Z
=-\cosh\tau_o\sinh\tau_e
 +\sinh\tau_o\cosh\tau_e\cos(\phi_e-\alpha)>0.
$$

相机朝向光源的单位天空向量，按 $(p,q,\phi)$ 正交分量排列，为

$$
\boxed{
\boldsymbol n=\frac1P\left(
\sinh\beta_e\,\widehat u_0,
\cosh\tau_e\sin(\phi_e-\alpha)
\right).
}
$$

由零锥条件可直接验证 $|\boldsymbol n|^2=1$。相机光轴取中心光线 $\boldsymbol n_c$；屏幕第二轴为 $e_q$，第一轴在 $p,\phi$ 平面内与光轴正交。输出针孔坐标

$$
(u,v)=\frac{(\boldsymbol n\cdot e_1,\boldsymbol n\cdot e_q)}
{\boldsymbol n\cdot\boldsymbol n_c}.
$$

这些是角正切，无量纲；小视场下与弧度相近。不会将它们与 Fermi 空间长度混用，也不会把透视缩放直接计为物体厚度变化。

令 $Q=\partial_{\tau_e}Z$，沿节点世界线的频率比为

$$
\boxed{
g_\nu:=\frac{\nu_o}{\nu_e}
=\frac{P}{-U^\tau[Q-\sinh\beta_e(d\beta_e/d\tau_e)]}.
}
$$

它也等于相邻波峰的发射固有时间间隔与接收固有时间间隔之比。该表达由端点光相位梯度得到，已另用原度量 Hamilton 光线末端动量与发光者四速度的收缩检查。页面的节点颜色仅跟踪原始层，不用来表示这一频移。

## 4. 穿轴光像的解析尺度

记 $T=\pi/2$、$c_i=(1-r_i^2)^{-1/2}$，标签为 $(x,y,z)$。初始空间指数映射给

$$
\phi_0=\frac{a}{c_i}y+O(a^2),\qquad
q_0=c_i a z+O(a^2).
$$

相机接收中心穿轴的光时，令各节点的发光时刻为 $T+\delta\tau_e$。对零锥条件线性展开，

$$
\delta\tau_e=\cosh T\,\phi_0+O(a^2)
=\frac{\cosh T}{c_i}a y+O(a^2).
$$

节点所发的光来自一个 $O(a)$ 宽的时间带。这比第七轮近焦点同时形状的 $O(a^2)$ 时间修正更大，不能将所有节点固定在中心穿轴那一刻。

代回精确世界线与天空映射，在中心穿轴对应的屏幕上，

$$
u=-\frac{r_i}{c_i\sin\alpha}a y+O(a^2),\qquad
v=-\frac1{c_i\sin\alpha}a^2yz+O(a^3).
$$

FCC 的精确矩为 $S=\langle y^2\rangle=48/55$、$T_2=\langle y^2z^2\rangle=7/11$。$z$ 反射使屏幕协方差对角；整体标签反号使协方差是 $a$ 的偶函数。因此对正且足够小的 $a$，

$$
\sigma_u=\frac{r_i\sqrt S}{c_i\sin\alpha}a+O(a^3),\qquad
\sigma_v=\frac{\sqrt{T_2}}{c_i\sin\alpha}a^2+O(a^4).
$$

两者之比的主阶与相机角距 $\alpha$ 无关：

$$
\boxed{\frac{\sigma_v}{\sigma_u}
=\frac{\sqrt{35/48}}{r_i}a+O(a^3).}
$$

主相机 $\alpha=.05,r_i=.9$ 的系数为

$$
\sigma_u/a\to7.33279511595,\quad
\sigma_v/a^2\to6.95729541945,\quad
(\sigma_v/\sigma_u)/a\to0.948791737589.
$$

中心光的接收时间为 $\tau_o=1.70414049163$，其频率比为

$$
g_{\nu,c}=\frac{\cosh(\pi/2)}{c_i\cosh\tau_o}
=0.385210394294.
$$

直接数值例如：

| 格距 $a$ | $\sigma_u/a$ | $\sigma_v/a^2$ | 光像短轴／长轴之比除以 $a$ |
|---:|---:|---:|---:|
| 0.01 | 7.387782 | 7.013847 | 0.949385 |
| 0.001 | 7.333336 | 6.957852 | 0.948798 |
| 0.0001 | 7.332801 | 6.957301 | 0.948792 |
| 0.00001 | 7.332795 | 6.957295 | 0.948792 |

这是透明自由发光标记的直接光像。实际不透明材料还需要与材料轨迹、表面法向、遮挡和辐射输运联立，不能直接拿此表代替材料照片。

## 5. 数据与独立验证

主实验 $a=.001,\alpha=.05$，34 个中心事件覆盖 $[0,\pi]$，每帧保留全部 55 点的发光事件、天空方向、针孔坐标、频率比，以及对应中心时刻的 Fermi 同时坐标。另用三个相机角距、六个尺寸检查焦点展开。

| 表 | 内容 | 行数 |
|---|---|---:|
| `axis_optics_history.csv` | 34 个图像的角尺度、发射时间带与同时空间尺度 | 34 |
| `axis_optics_points.csv` | 全部发光事件、光线方向与 Fermi 位置 | 1870 |
| `axis_optics_focus.csv` | 三个角距、六个尺寸的焦点渐近控制 | 18 |

合计 1922 行。数据审计从独立初始空间 Hamilton 积分重建节点世界线，核对全部零锥与屏幕投影，从原四维逆度量独立反向积分 68 条零测地线并检查频率比，还以空间 Hamilton 连接线核对每一帧的 Fermi 坐标。四项单测另外覆盖视界拒绝、接收时序、独立整数矩、纯轴光线和发射时钟导数。

保存的 CSV 使用有限位数；重读时的零锥残差受时间字段舍入限制，不能与求根内部未舍入残差直接比较。以上是数值控制和解析渐近，不是所有光线误差的区间证书。

~~~bash
python -m experiments.axis_optics --output reproduced
python -m validation.audit_axis_optics reproduced
python -m unittest validation.test_axis_optics -v
~~~
