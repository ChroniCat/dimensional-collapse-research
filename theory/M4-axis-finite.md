# M4 × M2 · 有限粒子云在谁的同一时刻聚焦？

第五轮的[正则轴实验](M4-axis.md)把无穷小自由粒子球的位置映射在轴心算成秩 1。现在把同样的 55 个初始节点放在**有限大小的测地球**中，按四维精确测地线追踪，并在中心落体观察者的 Fermi 同时面上测量位置。

结果仍与无穷小计算一致地趋向一条线，但每个足够小且非零的格距都给出满秩的二阶矩。两个残留方向的尺度分别是格距的二次和三次量级。以初始主尺度归一化后，对本轮 $r_i=0.9,\ell=1$ 的 FCC 点集，

$$
 s_X=0.9823846256\,a+O(a^2),\qquad
 s_Y=1.093725542+O(a),\qquad
 s_Z=3.048111580\,a^2+O(a^3).
$$

这里的 $a$ 是初始最近邻格距，以外部曲率长度为单位。材料组取 $a=10^{-5}$，因此自由对照在中心穿轴瞬间有

$$
 (s_X,s_Y,s_Z)\simeq
 (9.8238462\times10^{-6},\,1.0937255416,\,3.0481116\times10^{-10}).
$$

这项计算只涉及无相互作用粒子，并未建立有限尺寸固体的完全相对论模拟。

## 1. 初始数据和同时性

固定[同一个正则轴](M4-axis.md)，采用全局正则坐标 $p+iq=\sinh\rho\,e^{i\xi}$，记 $D=1+p^2+q^2$，

$$
 ds^2=\frac{dp^2+dq^2}{D}
       +\ell^2D(-d\tau^2+\cosh^2\tau\,d\phi^2).
$$

中心初始位于 $(\tau,p,q,\phi)=(0,u_i,0,0)$，$c_i=(1-r_i^2)^{-1/2},\,u_i=r_ic_i$。初始切片 $\tau=0$ 为时间反射的不动面，外曲率为零。取 FCC 标签 $(x,y,z)$，在中心的空间正交标架上用切向量 $a(x,y,z)$ 作指数映射。各节点的四维初速度取这张切片的未来单位法向。此法向沿初始切片平行，与主材料计算的冷初态在一阶上一致。

初始空间测地线的坐标速度为

$$
 (p',q',\phi')=(ac_i x,\,ac_i z,\,ay/(\ell c_i)).
$$

[程序](../solver/axis_finite.py)只在这一步积分空间测地线。以后用世界线解析式和一个标量求根定位同时事件。Fermi 同时性采用从观察者事件发出的正交类空测地线，标准定义可参阅 [Poisson、Pound 与 Vega 的综述，第 9 节](https://arxiv.org/abs/1102.0529)。

## 2. 精确自由轨迹

设指数映射后某节点的初始坐标为 $(p_0,q_0,\phi_0)$，$u_0^2=p_0^2+q_0^2$。由第五轮解析轨迹消去该节点的固有时间，得

$$
 (p,q)=\frac{\cos(\ell\tau)}{\sqrt{1+u_0^2\sin^2(\ell\tau)}}(p_0,q_0),
 \qquad \phi=\phi_0.
$$

在公共切片 $\tau=T=\pi/(2\ell)$ 上，全体节点严格 $p=q=0$。但中心观察者此时仍以局域速度 $r_i$ 穿轴，其四速度为

$$
 U=c_i e_0-u_i e_p,\qquad e_0=\ell^{-1}\partial_\tau .
$$

所以固定 $\tau$ 切片并非该观察者的 Fermi 同时面。即使换到在轴上静止的观察者，他的 Fermi 面也满足 $\tanh\tau=\tanh T\cos\phi$，不能把静止轴观察者的面用在落体中心上。

中心的平行空间标架在穿轴事件为

$$
 e_X=-u_i e_0+c_i e_p,\qquad e_Y=(\ell\cosh T)^{-1}\partial_\phi,\qquad e_Z=e_q .
$$

径向标架在这个事件的表达还可由归一化、正交性和沿二维径向面平行运输核对。

## 3. 正交空间测地线的解析对数

用三维 Minkowski 嵌入表示单位 de Sitter 切片，

$$
 n=(\sinh\tau,\cosh\tau\cos\phi,\cosh\tau\sin\phi).
$$

对轴上中心事件作切片 Lorentz 变换，把其时间移到零。令 $\delta=T-\tau$，则切向分量为

$$
 n_0=-\sinh\delta+\sinh T\cosh(T-\delta)(1-\cos\phi_0),\qquad
 n_Y=\cosh(T-\delta)\sin\phi_0,\qquad w=n_Y^2-n_0^2.
$$

以下公式用于穿轴附近的正常邻域。记

$$
 G(w)=
 \begin{cases}
 \sinh(\ell\arcsin\sqrt w)/\sqrt w,& w>0,\\
 \ell,&w=0,\\
 \sin(\ell\operatorname{arsinh}\sqrt{-w})/\sqrt{-w},&w<0.
 \end{cases}
$$

类空连接测地线从轴发出，圆周角动量为零，故横向方向固定。与切片测地线组成的二维子面具有度量 $d\rho^2\pm\cosh^2\rho\,ds^2$。其指数映射可直接积分，得到初始切向量与终点的关系。将长度因子约去之后，与中心 $U$ 正交恰好要求

$$
 \boxed{\sqrt{1+p^2+q^2}\,G(w)n_0+r_i p=0.}
$$

将第 2 节世界线代入，这成为 $\delta$ 的单变量方程。邻域内存在唯一小根，因为其在 $\delta=\phi_0=0$ 的导数为 $-\ell(1-r_i p_0/\sqrt{1+u_0^2})<0$。程序对 $\delta$ 求根，避免直接相减两个很接近的切片时间。

为了恢复空间 Fermi 坐标，令 $D_f=1+p^2+q^2$，以及

$$
 J(w)=
 \begin{cases}
 \sinh^2(\ell\arcsin\sqrt w),&w\ge0,\\
 -\sin^2(\ell\operatorname{arsinh}\sqrt{-w}),&w<0,
 \end{cases}
 \quad b^2=p^2+q^2+D_fJ(w),\quad f=\operatorname{arsinh}(b)/b .
$$

在 $b=0$ 取 $f=1$。解出同时点后，

$$
 (X_F,Y_F,Z_F)=f\left(p/c_i,\sqrt{D_f}\,G(w)n_Y,q\right).
$$

这些是真实空间测地线长度的分量，没有按不同方向人为缩放。内部计算为防止消去误差，使用 $1-\cos\phi=2\sin^2(\phi/2)$。

## 4. 残留厚度的来源与系数

初始指数映射满足

$$
 p_0=u_i+ac_ix+O(a^2),\qquad q_0=ac_iz+O(a^2),\qquad
 \phi_0=ay/(\ell c_i)+O(a^2).
$$

第 3 节的正交方程给出

$$
 \delta=\frac{\sinh T\cosh T}{2(1-r_ip_0/\sqrt{1+u_0^2})}\phi_0^2+O(a^3).
$$

逐次代入即可得到

$$
 X_F=\frac{r_i\sinh T\cosh T}{2\ell c_i}a^2y^2+O(a^3),\qquad
 Y_F=\frac{\cosh T}{c_i}ay+O(a^2),\qquad
 Z_F=\frac{\sinh T\cosh T}{2\ell}a^3y^2z+O(a^4).
$$

位置先扣除质心，再以初始每轴均方根 $a\sqrt S$ 归一化。55 点 FCC 标签的精确矩为

$$
 S=\langle x^2\rangle=48/55,\qquad
 \operatorname{Var}(y^2)=1986/3025,\qquad
 \langle y^4z^2\rangle=107/110 .
$$

这给出开头的三个系数。对这个对齐点集，关于 $y,z$ 的反射对称在精确演化和同时面上都保留，故二阶矩没有交叉项。$y=0$ 的节点在中心穿轴事件相遇，$y\ne0$ 的节点有非零 $X_F$，使径向方差严格正。另有 $y,z$ 均非零的节点对，保证另外两个方差也正。因此对所有足够小的非零 $a$，此有限云的二阶矩满秩。该结论依赖所给初始数据与同步规定，没有改变第五轮无穷小位置映射的秩。

| 格距 $a$ | 径向尺度 $s_X$ | 方位尺度 $s_Y$ | 紧致向尺度 $s_Z$ |
|---:|---:|---:|---:|
| $10^{-2}$ | 0.00981214 | 1.09330258 | 0.000304421 |
| $10^{-3}$ | 0.000982373 | 1.09372131 | $3.04807\times10^{-6}$ |
| $10^{-4}$ | $9.82385\times10^{-5}$ | 1.09372550 | $3.04811\times10^{-8}$ |
| $10^{-5}$ | $9.82385\times10^{-6}$ | 1.09372554 | $3.04811\times10^{-10}$ |

[完整扫描](../results/axis_finite.csv) · [两个尺寸的逐节点坐标](../results/axis_finite_nodes.csv)

## 5. 验证与边界

[独立验证](../validation/test_axis_finite.py)从空间逆度量写 Hamilton 方程重新积分初始指数映射，又在原四维度量中重新积分每条正交类空连接线。后者独立核对同时性方程的符号、中心的径向 Lorentz 变换和终点位置。另对不同格距验证二次、三次残量及精确反射对称。

在材料组采用的 $a=10^{-5}$ 下，纯几何有限尺寸修正远小于本轮几百分点的材料厚度。这只提供自由对照在中心穿轴时的误差检验。强相互作用阶段、整段时间以及其他取向的有限尺寸修正仍需另算。当前材料组依然采用局域潮汐与非相对论内力。

~~~bash
python -m experiments.axis_finite --output reproduced
python -m unittest validation.test_axis_finite -v
~~~
