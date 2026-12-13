# M4 · 真空里能否形成一个持续向外扩张的紧致区？

这里选择有轴的极化 Einstein–Rosen 圆柱波。它允许一个预先存在的圆周在真空中随时间缩小。我们先求出一族脉冲的收缩强度和持续时间，再说明为何更换同类有限能量波形也无法在按时间成比例扩大的环带上维持固定反差。

## 1. 几何与选取的整体拓扑

取真空、零宇宙学常数，令 $\phi$ 是通常的方位角，给轴向坐标 $z$ 额外施加周期 $2\pi$。波宽和空间远处的 $z$ 圆半径均取 1。

$$
 ds^2=e^{2(\gamma-\psi)}(-dt^2+d\rho^2)
       +\rho^2e^{-2\psi}d\phi^2+e^{2\psi}dz^2,\qquad R_z=e^\psi.
$$

$z$ 平移是无固定点的空间等距变换。按周期取商保留局部真空方程。这是我们对原解的整体拓扑选择，不能推出无界直线会自己卷成圆。对光滑正则轴有 $\gamma(t,0)=0$ 和 $\psi_\rho(t,0)=0$。两条对称方向的截面积因子是 $\rho$。到轴时消失的是方位角轨道，$z$ 圆仍存在。通过轴线的径向光束会聚，因此不满足 [M4A](M4.md) 所要求的全程正则横截面。

局域方程化为

$$
 \psi_{tt}=\psi_{\rho\rho}+\rho^{-1}\psi_\rho,\qquad
 \gamma_\rho=\rho(\psi_\rho^2+\psi_t^2),\qquad
 \gamma_t=2\rho\psi_t\psi_\rho .
$$

前式是平面上的径向波动方程，两个约束给出剩余几何。下文用的 $\Gamma=\gamma(t,\infty)$ 是这个线性波动方程的能量积分，**不把它等同于物理总能量或某个局域引力能密度**。有限能量光滑全空间解的此积分守恒。

## 2. 一族可精确计算的脉冲

选取 Weber–Wheeler–Bonnor 脉冲的负极性。$A\ge0$ 是无量纲振幅，$Z=(1+it)^2+\rho^2$，取主支。记 $J_0$ 为零阶贝塞尔函数。

$$
 \psi=-A\,\mathrm{Re}(Z^{-1/2})
 =-A\int_0^\infty e^{-k}J_0(k\rho)\cos(kt)\,dk,
$$

$$
 \gamma=\frac{A^2}{8}\left[1+\frac{\rho^2-1-t^2}{|Z|}
                 -2\rho^2\mathrm{Re}(Z^{-2})\right].
$$

微分即得上节两条约束。$\Gamma=A^2/4$。固定 $t$、$\rho\to\infty$ 时 $R_z\to1$，横向几何一般带圆锥角亏。固定 $\rho$、$|t|\to\infty$ 时 $\psi,\gamma\to0$。两种极限要分开。

**收缩极值。** 只写 $t\ge0$，负时间取时间反演。由 $\psi_\rho=A\rho\,\mathrm{Re}(Z^{-3/2})$ 可知除轴外的极值要求 $\arg Z=\pi/3$。比较轴、临界点和无穷远可得

$$
 \rho_*(t)=
 \begin{cases}
 0 & t\le1/\sqrt3,\\
 \sqrt{t^2-1+2t/\sqrt3}&t>1/\sqrt3,
 \end{cases}
 \qquad
 -\log R_{\min}(t)=A
 \begin{cases}
 (1+t^2)^{-1}&t\le1/\sqrt3,\\
 \sqrt{3\sqrt3/(16t)}&t>1/\sqrt3.
 \end{cases}
$$

因此对任一有限 $A$，整个时空都有 $R_z\ge e^{-A}>0$。后半段极值位置的坐标速度大于 1。它追踪的是各时刻取极小值的不同地点，不能当作信号、物质或界面的传播速度。径向零射线仍有 $d\rho/dt=\pm1$。

给定 $0<r<1$ 和 $h=-\log r$，若 $h>A$ 则从未达到目标。否则某处仍有 $R_z\le r$ 的最后坐标时刻为

$$
 t_{\rm last}=
 \begin{cases}
 \sqrt{A/h-1}&3A/4\le h\le A,\\
 (3\sqrt3/16)(A/h)^2&0<h<3A/4.
 \end{cases}
$$

[时长表](../results/pulse_duration.csv) 中 $A=4$ 时 $R_{\min}(0)=0.0183156$，目标 0.05 在 $t>0.57899643$ 后全空间不再达到。轴上首先恢复到 0.05 的正时刻为 $t_a=\sqrt{4/\log20-1}$。固定在轴上、$z$ 不变的观察者测得 $R_z\le0.05$ 的完整固有时长为 $2\int_0^{t_a}e^{4/(1+t^2)}dt\approx45.52$。这些都是选定尺度下的时间，不能直接标成秒。

[场方程残差](../results/pulse_field.csv) 采用四阶中心差分、径向求积，并在轴上使用正则极限。[最小值表](../results/pulse_min.csv) 将上式与有界一维最小化对照。另外用贝塞尔积分检查脉冲表达式。

## 3. 不依赖特定脉冲形状的限制

**命题。** 在第 1 节的极化真空柱对称系统中，设 $\psi$ 是光滑、轴正则、定义在整个径向平面上的有限能量波，取固定 $0<a<b<\infty$。则

$$
 \lim_{t\to\infty}
 \sup_{at\le\rho_1,\rho_2\le bt}
 \left|\log\frac{R_z(t,\rho_1)}{R_z(t,\rho_2)}\right|=0.
$$

换言之，如果想让内外两个按正速度向外移动的半径处持续保持不同的圆周尺度，这一类波做不到。命题针对坐标 $\rho$ 与 $t$ 同阶的环带，不涵盖固定原点、外部持续驱动或有物质源的时空，也不保证所有有限能量数据的绝对半径都趋于 1。

**第一步，任意时刻的限制。** 对 $0<\rho_1<\rho_2$，Cauchy–Schwarz 给出

$$
 |\psi(t,\rho_2)-\psi(t,\rho_1)|^2
 \le\left(\int_{\rho_1}^{\rho_2}s\psi_s^2\,ds\right)
       \log(\rho_2/\rho_1)\le\Gamma\log(\rho_2/\rho_1).
$$

例如 $\Gamma=4$，要维持 20 倍圆周反差，外内径比至少为 $\exp[(\log20)^2/4]\approx9.43$。这里的半径是面积坐标 $\rho$，非径向固有距离。此不等式本身已经排除向外推进、固定反差且相对厚度趋零的过渡层。

**第二步，紧支集光滑初值。** 令初值 $f,h$ 的支集位于半径 $M$ 内，固定 $0<\delta<1/2$。在 $\rho>(1+\delta)t$ 处，由有限传播性，充分大时间后解为零。在 $\rho\le(1-\delta)t$，当 $t>2M/\delta$ 时，二维波方程的 Poisson 积分核在整个初值支集内为 $O_\delta(t^{-1})$，其时间偏导为 $O_\delta(t^{-2})$。具体地，速度数据的核为 $[2\pi\sqrt{t^2-|x-y|^2}]^{-1}$，位移数据使用该核在固定 $x$ 下的时间偏导。因此内区解一致趋零。

在剩下的 $[(1-\delta)t,(1+\delta)t]$ 上，由第一步，全段振幅差至多为 $\sqrt{\Gamma\log[(1+\delta)/(1-\delta)]}$。先固定 $\delta$ 令 $t\to\infty$，再令 $\delta\downarrow0$，得到结论。该论证并未忽略光锥附近的波峰。

**第三步，有限能量。** 在初始时刻取光滑截断 $\chi_N$，半径 $N$ 内为 1，$2N$ 外为 0，取值介于 0 与 1。用

$$
 f_N(\rho)=-\int_\rho^\infty \chi_N(s) f'(s)\,ds,
 \qquad h_N=\chi_N h
$$

构造紧支集光滑径向初值。初始能量差范数的平方 $\Gamma_{\rm err}$ 趋于零，因为只剩能量可积的尾部。位移的常数差不影响振幅差。由波方程线性及能量守恒，误差解在 $[at,bt]$ 上的振幅差对所有 $t>0$ 均至多为 $\sqrt{\Gamma_{\rm err}\log(b/a)}$。对每个固定 $N$ 使用第二步，再令 $N\to\infty$ 即得证。这里逼近的是 $\psi$，没有对非线性的四维度量做叠加。


**加强一，任意移动速度。** 第二步对紧支集给出的是全半轴一致衰减，第三步的误差控制只涉及半径比。因此任意固定 $B>1$ 都满足

$$
 \lim_{t\to\infty}\sup_{s>0}\ \sup_{s\le\rho_1,\rho_2\le Bs}
 |\psi(t,\rho_1)-\psi(t,\rho_2)|=0.
$$

事实上，对误差解在每个 $[s,Bs]$ 应用第一步，所得上界 $\sqrt{\Gamma_{\rm err}\log B}$ 与 $s$ 无关。先对 $s$ 取上确界，随后令时间和截断半径依次趋于无穷即可。这还排除了非匀速、两边半径比有界、长期保持固定反差的过渡层。没有覆盖直接跨到轴上的比较。

**加强二，远场为常数时的恢复。** 对原来 $[at,bt]$ 的环带有更明确的结论

$$
 \sup_{a\le q\le b}|\psi(t,qt)-f(t)|\to0,\qquad f(t)=\psi(0,\rho=t).
$$

这里 $f(t)$ 是初始时刻在半径 $t$ 处的值。对第三步的误差解 $w$，固定 $t>0$，取平均 $M(s)=t^{-1}\int_t^{2t}w(s,r)dr$。第一步分别控制 $|w(t,qt)-M(t)|$ 和 $|M(0)-w(0,t)|$，二者各至多为 $\sqrt{\Gamma_{\rm err}\log(\max(b,2)/\min(a,1))}$。再用 Cauchy–Schwarz 得 $|M'(s)|\le t^{-1}\sqrt{\Gamma_{\rm err}\log2}$。积分后可见误差对整个差值的贡献为 $O_{a,b}(\sqrt{\Gamma_{\rm err}})$，与 $t$ 无关。对紧支集部分，用第二步和 $f_N(t)=0$（充分大时间）即证。因此若初始 $R_z$ 在远处趋于 1，任何上述线性尺度环带都一致恢复到 1。仅有有限能量不能保证初值趋于常数。

## 4. 粒子如何响应

取 $p_\phi=0$，用有符号的直径坐标 $x$，$\rho=|x|$。越轴后对应的方位角增加 $\pi$。令 $b=\gamma-\psi$，$J=p_z$ 守恒。对于单位静质量粒子，

$$
 H=\sqrt{p_x^2+e^{2b}(1+J^2 e^{-2\psi})},\quad
 \dot x=p_x/H,\quad \dot z=e^{2b-2\psi}J/H.
$$

对 $q^2=J^2 e^{-2\psi}$，有 $\dot p_x=-e^{2b}[(1+q^2)b_x-q^2\psi_x]/H$。将方括号中的空间偏导换为时间偏导，前置负号去掉，即得 $dH/dt$。静止局域观察者测量 $E_{\rm loc}=H e^{-b}$，不能把 $H$ 的变化直接当作物理能量提取。

[12 组试验粒子](../results/pulse_probes.csv) 取 $t=-5$ 时 $p_x=0$。例如 $A=4,J=0.1$ 的轴上粒子，局域能量从约 1.0068 升到 5.5506，再于 $t=5$ 回到约 1.0068。$J=0$ 的轴上粒子局域能量始终为 1，偏轴的粒子则会发生径向运动。

## 依据

- [Bini、Geralico 与 Plastino，§7.3，式 7.21–7.23](https://arxiv.org/pdf/1812.07938#page=17) 给出 Weber–Wheeler–Bonnor 脉冲。本文取谱权重 $2C=-A$、波宽 1，并额外指定 $z$ 的周期。
- [二维波动方程的 Poisson 公式](https://www.math.toronto.edu/courses/apm346h1/20181/PDE-textbook/Chapter9/S9.1.html) 用于第 3 节的紧支集估计。环带上的限制由上面的能量估计和逼近推出，未主张首创。
- [代码](../experiments/pulse.py) · [独立核验](../validation/test_pulse.py) · [粒子云联合实验](../research-log/M2-M4.md)
