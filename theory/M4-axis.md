# M4 × M3 · 一个圆周精确归零的光滑解

**一个预先存在的紧致圆能否在有限固有时间内缩成一点，同时让自由落体者看到的曲率有界？** 在下述可解模型中可以。它的零半径集合是一条空间轴，轴上的局域空间仍然是三维的。无圆周动量的粒子穿轴而过，有圆周动量的粒子提前折返。这个例子没有生成一个二维空间区域。

[离线轨迹](../results/axis.html) · [计算程序](../solver/axis.py) · [独立验证](../validation/test_axis.py)

## 1. 从物质场的极点绕开正下界

采用[第四轮作用量](M4-normal.md)，将 $a$ 作为周期 $2\pi$ 的场空间极角，取一次缠绕 $a=\xi$。令 $\ell>1/\sqrt2,\ \alpha=1/(2\ell^2),\ \kappa=\sqrt{1-\alpha}$，使用外部 AdS 半径单位。取

$$
 \begin{aligned}
 ds_4^2 &=d\rho^2+L^2(-d\tau^2+\cosh^2\tau\,d\phi^2)+r^2d\xi^2,\quad
 L=\ell\cosh\rho,\quad r=\tanh\rho,\\
 w&=\kappa\arcsin r,\qquad
 A(w)=-2+2\alpha\cos^2(w/\kappa),\\
 B(w)&=\sin^2(w/\kappa)\left[1-\alpha\cos^2(w/\kappa)\right].
 \end{aligned}
$$

这里 $\rho\ge0$，两个角的周期均为 $2\pi$。与[临界族](M4-critical.md)的主要区别在于允许缠绕圆在物质场空间收拢，$B=w^2+O(w^4)$，$dw^2+B\,da^2$ 在 $(w\cos a,w\sin a)$ 中光滑正定。$B$ 在极点取零来自极坐标退化，不能把 $a$ 当作独立的笛卡尔场继续穿过极点。

记 $h=\operatorname{sech}^2\rho$。直接计算切片、径向与紧致向的 Ricci 本征值分别为 $-2+2\alpha h,-2+2h,0$，恰为 $A,A+2w_\rho^2,A+2B/r^2$。$2\Box w=2\kappa\sqrt h/r=A_w+B_w/r^2$，缠绕方程由对称性满足。各含 $1/r$ 的极坐标方程只在 $\rho>0$ 使用，场与几何在正则坐标中延续。物质动能正定，满足零能量条件。取 $0\le w\le\pi\kappa$、两端各收为一点，可将场空间光滑闭合。

设 $p+iq=\sinh\rho\,e^{i\xi}$。则

$$
 d\rho^2+r^2d\xi^2=\frac{dp^2+dq^2}{1+p^2+q^2},\qquad
 L^2=\ell^2(1+p^2+q^2).
$$

在原点 $(p,q,\phi)$ 是三个独立的空间坐标，度量非退化。沿半径的极角在穿轴后跳变 $\pi$，正则坐标连续。曲率平方为

$$
 R_{abcd}R^{abcd}=4\{2+[(1+2\alpha)h-1]^2+6h^2\}.
$$

在 $\ell=1$ 时轴上为 36。固定的有限能量径向观察者有有限的局部 Lorentz 因子。轴的世界面为二维 de Sitter，固定时间其空间部分只有一维。周长为 $2\pi\ell\cosh\tau$ 的这个圈在初始切片已经存在。

关于额外圆在缠绕场缺陷上封口的物理背景可参阅 [Blanco-Pillado 与 Shlaer，Bubbles of Nothing in Flux Compactifications](https://arxiv.org/abs/1002.4408)。这里直接在四维反求场空间度量与势，未计算隧穿作用量、成核率、源的完整扰动谱或量子自洽性，也未主张该构造首创。

## 2. 穿轴和折返的精确分界

初始 $\tau=0$，固定 $\phi$，起点 $\xi=0$，径向速度为零，局部圆周速度为 $v$（光速取 1）。记 $u=\sinh\rho,\ c_i=\cosh\rho_i,\ u_i=r_i c_i$，上下文中 $u$ 不代表对数半径。取 $|v|<\min(1,u_i)$ 以保证从外转折点释放。点为固有时间 $\lambda$ 导数。方程给出守恒量

$$
 E=L^2\dot\tau=\ell c_i/\sqrt{1-v^2},\qquad
 J=r^2\dot\xi=r_i v/\sqrt{1-v^2}.
$$

$\dot u^2=E^2/\ell^2-1-2J^2-(1+J^2)u^2-J^2/u^2$。令 $\Omega=\sqrt{1+J^2}$，$d=J/(\Omega u_i)$，则到第一次返回原半径为止

$$
 p+iq=e^{iJ\lambda}\big[u_i\cos(\Omega\lambda)+i d\sin(\Omega\lambda)\big],\qquad
 \ell\tau=\operatorname{atan2}(\sqrt{1+d^2}\sin(\Omega\lambda),c_i\cos(\Omega\lambda)).
$$

代入即满足上述能量方程和 $\dot\xi=J+J/u^2$。最近点位于 $\lambda_*=\pi/(2\Omega)$，恰有

$$
 \boxed{r_{\min}=|v|\sqrt{1-r_i^2}.}
$$

$r_i=0.9$ 时，局部圆周速度为光速的 1% 就只到达 $r\simeq0.004359$。任意非零 $J$ 都过不了轴。$v=0$ 的整族从静止出发，在同一 $\lambda=\pi/2$、$\tau=\pi/(2\ell)$ 到达原点，随后从相反一侧离开。任意固定 $\phi$ 上不同的初始半径和初始极角都如此。这里允许轨迹互相穿越，不能代替碰撞、排斥和断裂。

## 3. 自由粒子球在瞬间降至一条线

沿 $v=0$ 轨迹使用平行移动标架。令 $C^2=1+u_i^2\cos^2\lambda$。径向、方位向、紧致向的潮汐加速度本征值分别为

$$
 K_X=-1,\quad K_Y=-1+(1+\ell^{-2})c_i^2/C^4,\quad
 K_Z=2/C^2-3c_i^2/C^4 .
$$

直接代入 $\ddot F_i=K_i F_i$，初始单位间距、零相对速度的三个有向解为

$$
 X=\cos\lambda,\qquad Y=C\cosh\tau/c_i,\qquad Z=c_i\cos\lambda/C .
$$

初始零间距、单位相对速度的解为

$$
 V_X=\sin\lambda,\quad V_Y=\ell C\sinh\tau,\quad
 V_Z=\frac{\sin\lambda+\lambda u_i^2\cos\lambda}{c_i C}.
$$

每一对解的 Wronskian 为 1。穿轴一刻 $X=Z=0$，$Y=\cosh(\pi/(2\ell))/c_i$。例如 $\ell=1,r_i=0.9$ 时 $Y=1.093726$。三维位置映射此时只有一维，速度中仍保留原来的区别。任一轴上若初始位置和速度不相关，且两者均有正方差，此轴方差 $\sigma_x^2 X^2+\sigma_v^2 V_X^2$（其他轴同理）始终为正。对初始相空间协方差正定的云，辛演化的可逆性也直接保证位置协方差正定。上述云团结论限于无穷小测地偏离。

[逐帧偏离场](../results/axis_beam.csv) · [有初始圆周速度的有限轨迹](../results/axis_orbit.csv)

## 4. 同一几何的自由量子探针

取最小耦合标量，质量 $m\ge0$，圆周谐波 $j\in\mathbb Z$，切片分离常数 $\Lambda$。径向满足

$$
 -(L^2 r R')'+L^2r(m^2+j^2/r^2)R=\Lambda r R ,
$$

撇号指 $\rho$。换元 $\beta=\arcsin r$，$\psi=\sqrt{\tan\beta}\,R$，$a=|j|,\ \nu=\sqrt{1+m^2+j^2}$，得到

$$
 -\psi_{\beta\beta}+\left[\frac{a^2-1/4}{\sin^2\beta}+
 \frac{\nu^2-1/4}{\cos^2\beta}\right]\psi=\frac{\Lambda}{\ell^2}\psi .
$$

轴侧用正则支，$j=0$ 排除对数支，外端取快衰减。代入 Jacobi 多项式微分方程得到

$$
 R_{nj}=r^a(1-r^2)^{(1+\nu)/2}P_n^{(a,\nu)}(1-2r^2),\qquad
 \Lambda_{nj}=\ell^2(1+a+\nu+2n)^2,\quad n=0,1,\dots .
$$

径向内积为 $r\,d\rho$，提取共同因子后正好化成 Jacobi 权，因而这些离散模完备。非零谐波的场值在轴上消失，但 $|j|=1$ 的物理角梯度幅度 $|jR|/r$ 可有非零极限，不能从场值读出全部方向信息都消失了。此处的圆可收缩，不能直接移用[自由圆商的真空应力差](M3-window.md)。

[谱表](../results/axis_modes.csv) · [生成命令](../experiments/axis.py)

~~~bash
python -m experiments.axis --output reproduced
python -m unittest validation.test_axis validation.test_critical -v
~~~

[聚焦的持续时间与初始切片的限制](M4-persistence.md)进一步讨论这一解未能回答的两个问题。给定有限测量精度时，界面上会有两段只分辨出两个方向的时间。改变精度只改变读数，轨迹和精确秩都保持不变。
