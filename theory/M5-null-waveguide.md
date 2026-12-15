# M5 的一个可完整控制的目标场桥梁：全部未来的二维传播界

## 结论与适用范围

本节从一个 **3+1 维目标时空中的局域场方程** 出发，保留不断变窄的横向基态，并把其他横向瞬时质量平方推向无穷。对正光前动量的固定有限带，可以严格比较真实演化算符与一个 2+1 维自由演化算符；误差从有限起始时刻起，在全部未来一致受控。继续推导还得到：所需的零点能抵消项，可由真实四维 Dirac 方程的自旋–质量梯度项自然产生，无需为该费米通道手工添加标量反项。

这是把上轮“振子渐近”接到“目标时空演化”的一个完成例子。它**不是 UHE10 的 BRST 物理态方程**，没有改变背景度规的秩。质量剖面有一个平直时空经典 Yukawa 源实现，但该源的应力不断增长；第 6.1 节说明为什么这仍未成为含引力的自主持续机制。其价值是把实际目标场方程、轻基态保护、态投影和源反作用分别核验，不能用它替换尚未完成的弦论推导。

核心结果是：若 \(\Omega(u)=\Omega_0e^{\beta u}\)，且

\[
\epsilon_0=\frac{\beta p_{\max}}{\Omega(u_0)}\le\frac1{10},
\]

则对于所有 \(u\ge u'\ge u_0\)，

\[
\boxed{\left\|W_0(u)^*U(u,u')W_0(u')-U_{2+1}(u,u')\right\|
\le\frac35\left(\frac{\beta p_{\max}}{\Omega(u)}
+\frac{\beta p_{\max}}{\Omega(u')}\right)
\le\frac65\epsilon_0.}
\tag{1}
\]

这是算子范数界，包含相位误差；不是只比较概率或宽度，也不是对有限采样时刻作外推。

## 1. 先给出实际目标时空方程

在平坦四维度规

\[
ds^2=-2du\,dv+dx^2+dY^2
\]

上规定实标量场满足

\[
\left(-2\partial_u\partial_v+\partial_x^2+\partial_Y^2
-\Omega(u)^2Y^2+\Omega(u)\right)\Phi=0,
\qquad \Omega(u)=\Omega_0e^{\beta u},\quad\beta>0.
\tag{2}
\]

此处 \(\Omega\) 的量纲是长度的负二次方，\(p\) 与 \(\beta\) 的量纲是长度的负一次方。它与弦世界面质量 \(M\) 不是同一个物理量。

对 \(e^{-ipv+ikx}\)、\(p>0\) Fourier 扇区，方程 (2) **直接**化为目标场的光前 Schrödinger 方程

\[
i\partial_u\psi=
\frac{k^2-\partial_Y^2+\Omega^2Y^2-\Omega}{2p}\psi.
\tag{3}
\]

横向算符可分解为

\[
A_Y=(-\partial_Y+\Omega Y)(\partial_Y+\Omega Y)
=-\partial_Y^2+\Omega^2Y^2-\Omega\ge0.
\]

因此其瞬时谱、归一化基态分别为

\[
\operatorname{spec}A_Y=\{2n\Omega:n=0,1,\ldots\},\qquad
g_0(u,Y)=\left(\frac{\Omega}{\pi}\right)^{1/4}e^{-\Omega Y^2/2}.
\tag{4}
\]

在每个有限 \(u\)，全部横向激发仍在完整 Hilbert 空间中。式 (4) 给的是瞬时横向质量平方；完整演化有基态与激发态之间的混合，不能由瞬时谱直接断言式 (1)。

取任意固定 \(0<p_{\min}<p_{\max}<\infty\)，在

\[
\mathcal H_{\rm base}=L^2([p_{\min},p_{\max}]\times\mathbb R_x,2p\,dp\,dx),
\quad
\mathcal H=\mathcal H_{\rm base}\otimes L^2(\mathbb R_Y)
\]

中定义演化。常数测度因子可以重新归一化，不影响范数界。光前动量守恒；没有施加 \(k\) 截断，式 (1) 对所有 \(k\) 一致。

**该动量带投影在 \(v\) 方向非局域。** 所以 (1) 不能称为完整局域目标时空 retarded 核的误差；另一个文件 [M5-local-observables.md](M5-local-observables.md) 使用紧支撑脉冲研究真正局域的端点信号，两项结论的投影和适用范围不同。

### 1.1 从四维 Dirac 约束自然得到同一方程

费米子在变号质量剖面上出现低维零模是已有机制，例如
[Jackiw–Rebbi (1976)](https://doi.org/10.1103/PhysRevD.13.3398) 与
[Callan–Harvey (1985)](https://doi.org/10.1016/0550-3213(85)90489-4)。
以下为本节所选 null 指数剖面的直接推导和定量传播界，不声称发现原始零模机制。

取 \(u=(t-z)/\sqrt2,v=(t+z)/\sqrt2\)，并从标准 Hermitian Dirac Hamiltonian 开始：

\[
i\partial_t\Psi=(-i\alpha_z\partial_z-i\alpha_x\partial_x
-i\alpha_Y\partial_Y+\beta_D m)\Psi,
\qquad m(u,Y)=\Omega(u)Y.
\tag{D1}
\]

用两套 Pauli 矩阵 \(\tau_i,\sigma_i\)，可取

\[
\alpha_z=\tau_3\otimes I,\quad
\alpha_x=\tau_1\otimes\sigma_1,\quad
\alpha_Y=\tau_1\otimes\sigma_2,\quad
\beta_D=\tau_1\otimes\sigma_3.
\]

将四分量拆成 \(\Psi=(\psi_{\rm bad},\psi_{\rm good})^T\)。在同一
\(e^{-ipv+ikx}\) 模式上，一阶方程精确成为

\[
\sqrt2 p\,\psi_{\rm bad}=D\psi_{\rm good},\qquad
\sqrt2 i\partial_u\psi_{\rm good}=D\psi_{\rm bad},
\quad D=k\sigma_1-i\sigma_2\partial_Y+\sigma_3m.
\tag{D2}
\]

第一式是约束，消去它得到

\[
i\partial_u\psi_{\rm good}=\frac{D^2}{2p}\psi_{\rm good},\qquad
D^2=(k^2-\partial_Y^2+m^2)I+\sigma_1\partial_Ym.
\tag{D3}
\]

**没有遗漏 \(\partial_um\) 项。** (D2) 的消元没有对约束求 \(u\) 导数；
直接平方四维 Dirac 算符产生的混合项，不能另行加到这个已消元的演化方程。

\(\sigma_1\) 与 (D3) 对易，\(\xi_-=(1,-1)^T/\sqrt2\) 分支满足

\[
\psi_{\rm good}=\xi_-\psi,\qquad
i\partial_u\psi=\frac{k^2-\partial_Y^2+\Omega^2Y^2-\Omega}{2p}\psi.
\]

这正是式 (3)。这里的 \(-\Omega\) 是自旋与质量梯度的必然项。另一自旋分支是
\(-\partial_Y^2+\Omega^2Y^2+\Omega\)，没有轻零模。

完整 Dirac 场必须用 (D2) 重建，**不能把四分量都投到同一 \(\sigma_1=-1\) 分支**。
精确非静态高斯的 bad 分量通常含另一个自旋分量，这是约束重建而非 good 通道泄漏。

该场的守恒光前内积来自 \(j^u=\sqrt2\,\psi_{\rm good}^\dagger\psi_{\rm good}\)。
吸收常数并作与 \(u\) 无关的 \(\psi_{\rm good}=\sqrt{2p}\,h\) 重标定，可使用
前述 \(2p\,dp\) 测度。式 (1) 因而同样控制 Dirac 场的 **good 分量光前范数**。
它不是未经约束处理的四分量等时 \(L^2\) 算子范数；后者还涉及含无界 \(k\) 的
bad 重建，不能借用同一个常数。

## 2. 精确未来高斯解，并固定其物理相位

记

\[
\omega(u)=\frac{\Omega(u)}p,\qquad
z=\frac{\omega}{\beta},\qquad\epsilon=z^{-1}.
\]

二阶振子方程 \(\ddot f+\omega^2 f=0\) 的未来正频解为

\[
f(u)=\frac{\sqrt\pi}{2\sqrt\beta}e^{-i\pi/4}H_0^{(2)}(z),
\qquad f\dot f^*-\dot f f^*=i.
\tag{5}
\]

引入已去除大相位的量

\[
r_0(z)=\sqrt{\frac{\pi z}{2}}e^{-i\pi/4}H_0^{(2)}(z)e^{iz},
\qquad \zeta=r_0^*,\qquad
C=i\left(\frac{H_1^{(2)}(z)}{H_0^{(2)}(z)}\right)^*.
\tag{6}
\]

则式 (3) 的纯横向精确解为

\[
\chi_p(u,Y)=\left(\frac{\Omega}{\pi}\right)^{1/4}
\zeta^{-1/2}\exp\left(-\frac{\Omega C Y^2}{2}\right).
\tag{7}
\]

平方根分支由未来 \(\zeta\to1\) 连续固定。在下文 \(\epsilon\le1/10\) 区域，\(\zeta\) 位于不含零的右半平面圆盘，可直接使用主分支。

由 Wronskian 可得

\[
\operatorname{Re}C=|\zeta|^{-2}>0,\qquad \|\chi_p\|=1.
\tag{8}
\]

相位不能随意略去。通常振子基态的快速相位为 \(e^{-iz/2}\)，方程 (3) 中明确存在的 \(-\Omega/(2p)\) 项正好提供 \(e^{iz/2}\)。式 (7) 因而确实趋向实的瞬时基态 \(g_0\)，而非通过事后人为重新定义演化才得到这个极限。

该精确解的瞬时横向能量仍略大于零：

\[
\langle\chi_p,H_Y\chi_p\rangle
=\frac{\Omega}{4p}\frac{|C-1|^2}{\operatorname{Re}C}
\sim\frac{\beta^2p}{16\Omega}\longrightarrow0.
\tag{9}
\]

它与瞬时基态不是完全同一态，但残余能量会衰减。

## 3. 从振子误差到归一化量子态误差

[上轮 Volterra 推导](M5-target-space-probe.md)的数学部分可用于这里的二阶振子方程。物理解释仍由 (2)–(3) 单独给出。

令 \(s=\int\omega du=z\)、\(Z=\sqrt{2\omega}f\)。WKB 余项满足

\[
\int_u^\infty\frac{|Q|}{\omega}du'=\frac{\epsilon}{4},\qquad
|Z-e^{-is}|,\ |Z_s+ie^{-is}|\le\delta,
\quad\delta=e^{\epsilon/4}-1.
\]

所以

\[
|\zeta-1|\le\delta,\qquad
|C-1|\le\eta:=\frac{2\delta}{1-\delta}+\frac\epsilon2.
\tag{10}
\]

两归一化高斯的精确重叠为

\[
a_p=\langle g_0,\chi_p\rangle
=\left[\frac{\zeta(1+C)}2\right]^{-1/2}.
\tag{11}
\]

写 \(r=1/\operatorname{Re}C=|\zeta|^2\)、\(c=-\operatorname{Im}C\)，则

\[
F=|a_p|^2=\left[1+\frac{(r-1)^2+c^2r^2}{4r}\right]^{-1/2}.
\tag{12}
\]

令

\[
A_*={ (1-\delta)+(1-\delta)^{-1}\over2},\quad
B_*={\eta(1+\delta)\over2},\quad
\kappa=\delta+{(1+\delta)\eta\over2}.
\]

只要 \(\delta,\kappa<1\)，有

\[
F\ge(A_*^2+B_*^2)^{-1/2},\qquad
|\arg a_p|\le\tfrac12\arcsin\kappa.
\]

因此

\[
\|\chi_p-g_0\|^2\le
2\left[1-(A_*^2+B_*^2)^{-1/4}\right]
+\tfrac14(\arcsin\kappa)^2=:b(\epsilon)^2.
\tag{13}
\]

### 一个不用拟合常数的简洁界

当 \(0<\epsilon\le1/10\)，用 \(e^x-1\le x/(1-x)\) 得

\[
\delta\le\frac{10}{39}\epsilon\le\frac1{39},\quad
\eta\le\frac{39}{38}\epsilon,\quad
A_*\le1+\frac{25}{741}\epsilon^2,\quad
B_*\le\frac{10}{19}\epsilon,\quad
\kappa\le\frac{580}{741}\epsilon<\frac2{25}.
\]

以下全部是精确有理数比较：

\[
2\frac{25}{741}+\frac1{100}\left(\frac{25}{741}\right)^2
+\frac{100}{361}<\frac7{20},
\]

\[
\frac7{40}+\frac{(580/741)^2}{4[1-(2/25)^2]}<\frac9{25}.
\]

结合 \(1-(1+x)^{-1/4}\le x/4\) 与
\(\arcsin x\le x/\sqrt{1-x^2}\)，式 (13) 给出

\[
\boxed{\|\chi_p(u)-g_0(u)\|\le\frac35\frac{\beta p}{\Omega(u)}.}
\tag{14}
\]

精确 Hankel 数值的领先系数是 \(3/16\)，小于证明采用的 \(3/5\)。这里使用较粗但有解析保证的后者。

## 4. 由精确解构造演化算符界

定义两个等距嵌入

\[
(W_0(u)h)(p,x,Y)=g_0(u,Y)h(p,x),\qquad
(W_{\rm out}(u)h)(p,x,Y)=\chi_p(u,Y)h(p,x).
\]

令 \(U_{2+1}\) 是去掉 \(Y\) 的方程
\((-2\partial_u\partial_v+\partial_x^2)\varphi=0\)
在同一正 \(p\) 带上的演化。在 \((p,k)\) 表示中，

\[
U_{2+1}(u,u')=\exp[-ik^2(u-u')/(2p)].
\]

由于 (7) 是真正的解，而 \(x\) Hamiltonian 与横向 Hamiltonian 对易，

\[
U(u,u')W_{\rm out}(u')=W_{\rm out}(u)U_{2+1}(u,u')
\tag{15}
\]

严格成立。另一方面，(14) 对 \(p\) 一致给出

\[
\|W_0(u)-W_{\rm out}(u)\|\le\frac{3\beta p_{\max}}{5\Omega(u)}.
\]

在压缩演化的初、末端分别加减 \(W_{\rm out}\)，利用酉算符范数为 1，即得式 (1)。同样，离开末端瞬时轻通道的幅度满足

\[
\|(I-W_0(u)W_0(u)^*)U(u,u')W_0(u')\|
\le\frac35\left(\frac{\beta p_{\max}}{\Omega(u)}
+\frac{\beta p_{\max}}{\Omega(u')}\right).
\tag{16}
\]

故任意归一化初态的泄漏概率有该幅度界的平方作为上界。无需选一个具体横向波包来定义算子范数结论。

给定允许误差 \(\varepsilon_{\rm obs}>0\)，充分条件为

\[
\boxed{\Omega(u_0)\ge\beta p_{\max}
\max\left(10,\frac{6}{5\varepsilon_{\rm obs}}\right).}
\tag{17}
\]

例如以相容单位取 \(\beta=1,p_{\max}=2\)：\(\Omega(u_0)\ge240\) 保证全部未来的压缩传播误差不超过 1%；取 \(\Omega=1000\) 时该界为 0.24%。这些是本模型的无量纲范数误差，不是 HE9 实验的现成误差预算。

## 5. 为什么零点能抵消不能省略

把式 (2) 中 \(+\Omega\) 改为 \(+c\Omega\)，则

\[
\operatorname{spec}A_{Y,c}=\{(2n+1-c)\Omega:n\ge0\}.
\]

对没有反项的 \(c=0\)，最低质量平方也趋于无穷，没有留下一条有限能量的自由基态分支。虽然横向波包仍会变窄，其演化多出相位

\[
U_c(u,u')=\exp\left[-\frac{i(1-c)}{2p}
\int_{u'}^u\Omega(s)ds\right]U_1(u,u').
\tag{18}
\]

这个相位依赖 \(p\)，不能作为所有目标场模式的共同常数丢弃。特别地，固定带内某个
\(p_*\)，取 \(\epsilon'=\beta p_*/\Omega(u')\) 和
\(\Omega(u)/\Omega(u')=1+2\pi\epsilon'\)，则该纤维上 \(c=0\) 的额外相位是 \(-1\)。
借助对 \(p\) 的连续性，其邻域也有接近 2 的误差，从而得到带上 essential-sup
算子范数的下界。即使 \(u'\) 任意晚、\(\epsilon'\) 任意小，未抵消模型与自由低维传播子的差仍接近 2。

这给出一个明确反例：**横向宽度趋零、激发间隔变大，并不充分保证存在低能二维传播。**
必须说明轻基态为什么不跟着一起变重。第 1.1 节的目标 Dirac 场给出一种自然来源，
但并未证明它就是 UHE10 的物理弦算符。后者仍需要自己的约束及量子推导。

## 6. 一类有误差预算的扰动

若在同一 Hilbert 空间加入有界自伴扰动 \(V(u)\)，满足

\[
\int_{u_0}^{\infty}\|V(s)\|ds\le\rho,
\]

则 Duhamel 公式给出
\(\|U_V(u,u')-U(u,u')\|\le\rho\)
对所有 \(u\ge u'\ge u_0\) 成立。因此 (1) 的永久误差上界变为

\[
\frac65\epsilon_0+\rho.
\]

这是条件稳健性定理。尚未从一个自主源理论证明其反作用满足这个条件；一般不衰减势、非局域自能或增长的量子应力不能自动纳入 \(\rho\)。

### 6.1 质量源可以写出，但固定引力耦合下不能永久忽略它

在固定 Minkowski 时空的无势标量–Yukawa 理论中，令

\[
\mathcal L=-\tfrac12(\partial\varphi)^2
+\overline\Psi(i\!\not\!\partial-g\varphi)\Psi,
\qquad \varphi(u,Y)=\frac{\Omega(u)Y}{g},\qquad\Psi=0.
\tag{D4}
\]

无 \(v\) 依赖且对 \(Y\) 线性意味着 \(\Box\varphi=0\)，故任意光滑 \(\Omega(u)\)
都给出一个**平直、经典、无费米反作用背景解**。线性化费米子就满足 (D1)。
这个源实现并不依靠在外部写入任意非解的势。

但该背景不是有限总能量的局域初态。其应力为

\[
(\partial\varphi)^2=\frac{\Omega^2}{g^2},\qquad
T_{00}=\frac{\Omega^2+\Omega'^2Y^2}{2g^2},\qquad
T_{00}|_{Y=0}=\frac{\Omega^2}{2g^2}.
\tag{D5}
\]

在指数剖面中它随 \(u\) 增长。若恢复固定非零 Newton 常数 \(G\)，该平直剖面的
应力要求领先 Ricci 标量尺度

\[
R_{\rm req}=8\pi G\frac{\Omega^2}{g^2},\qquad
\frac{R_{\rm req}}{\Omega}=8\pi G\frac{\Omega}{g^2}\longrightarrow\infty.
\tag{D6}
\]

这里第二式把曲率与横向宽度 \(\Omega^{-1/2}\) 比较；它说明小 \(G\) 只能推迟
该平坦探针近似的失效，不能证明全部未来的引力自洽性。式 (D6) 是对给定背景的
反作用诊断，不是对任意改造后的几何都固定同一个 \(\varphi\) 范数。

最简单的 Brinkmann pp-wave 修正也不能解决：
\(ds^2=-2du\,dv+dx^2+dY^2+Hdu^2\) 的 Ricci 仅可能有 \(R_{uu}\)，
而同一标量剖面的 Einstein 方程要求
\(R_{YY}=8\pi G\Omega^2/g^2>0\)。这直接矛盾。
更一般的非 pp-wave 几何未被排除，需要重新求解。

## 7. 独立验证和可恢复缺口

代码 [solver/null_waveguide.py](../solver/null_waveguide.py) 用缩放 Hankel 函数计算精确未来高斯，避免大相位导致的精度损失；另解独立的 Riccati 初值问题

\[
\frac{db}{dw}=-b-iz_i e^w(b^2-1),\qquad
\frac{d\ell}{dw}=-\frac14-\frac i2z_i e^w(b-1),
\quad b(0)=1,\ \ell(0)=0,
\]

其中 \(w=\beta(u-u_i)\)，末端压缩幅度为
\(e^\ell\sqrt{2/(1+b)}\)。

独立审计使用普通 Bessel \(J_0,Y_0\) 的经典基本矩阵及连续 metaplectic 相位，核验该 Cauchy 演化；还直接积分高斯态差的平方、检查解析有理常数、检验省略反项的相位反例。Dirac 检查重建 bad 分量，并用独立五点导数代入原一阶方程，不只是重复平方后的式 (3)。浮点一致性不代替以上解析证明。

```bash
python -m unittest validation.test_null_waveguide -q
python -m experiments.null_waveguide --output results
python -m validation.audit_null_waveguide results
```

本模型已经完成：有限起始时刻、由目标 Dirac 方程自然诱导的轻态分支、明确的光前范数、包括相位的全部未来算子误差。平直标量源也已写出，并发现其引力反作用会增长。剩余的物理缺口是：从原弦理论推导对应的物理目标演化；证明所需初态能进入该轻通道；求解有受控几何与量子反作用的源，而不是将平坦近似无限外推。
