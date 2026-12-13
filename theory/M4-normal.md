# M4 · 有四维物质源的第二个厚壁解

本节更换了厚壁的径向剖面。目标是保留 20 倍以上反差，同时通过上一方案失败的法向扰动检验。这里的“法向”指两个标量组成的场空间里垂直于背景轨道的方向，与实际空间中的径向不同。

**结论的层级。** 下面的同一组四维方程有显式参数解。两种物质场的局部动能为正。外区的两个圆周零模标量通道在所列条件下具有严格谱下界。额外检查四维渐近真空时，半径为 1 的模型有一组失稳模式。把外部圆半径取为 AdS 曲率半径的 1/8，并相应选定缠绕场归一化，这组模式消失。尚未证明整个过渡区的非零圆周模式稳定。

## 1. 四维出发点

令 $\xi$ 的周期为 $2\pi R_0$，缠绕场 $a$ 也以此为周期。采用 $(-+++)$，把正的总归一化常数略去。

$$
 S_4=\frac12\int\sqrt{-g_4}\left[\mathcal R_4-2(\nabla w)^2
       -2B(w)(\nabla a)^2-2A(w)\right]d^4x.
$$

取 $a=\xi$ 的一次缠绕、$w=w(s)$，选择

$$
 ds_4^2=e^{-2u}ds_3^2+e^{2u}d\xi^2,\qquad
 ds_3^2=ds^2+b(s)^2(-d\tau^2+\cosh^2\tau\,d\phi^2).
$$

紧致圆物理半径为 $R_0 e^u$。下文和表中 $r=e^u$ 是与外部的比值。$R_0$ 是可选的全局周期参数，改动它时也改变了标量的周期。若用周期固定为 $2\pi$ 的角场表示，则需要将其动能系数乘以 $R_0^2$。这是比较不同模型，并未演化周期参数。

约化后 $u,w$ 有相同的正号动能，$V=A e^{-2u}+B e^{-4u}$。$a$ 的守恒流方程由缠绕和对称性自动满足。令 $c=9/10,d=\sqrt{1-c^2}$，沿直线 $(u,w)=(c\chi,d\chi)$。该构造允许 $w$ 有径向梯度，因而基底方向的零能量条件不再处处饱和，避开了[上一轮的限制](M4-bubble.md)。

## 2. 从径向剖面决定作用量

沿用[上一轮](M4-thick.md)的 $q=\log b,z=(1+b^2)^{-1/2}, y=1-z^2$。本轮第二个例子取

$$
 f=60\frac{z^4}{(z^2+\delta^2)^{7/4}},\qquad
 \delta=10^{-4},\qquad F=1+f,\qquad G=b'^2=1+b^2F.
$$

本节撇号在几何量中表示对 $s$ 的导数，在 $W$ 中表示对 $\chi$ 的导数。令 $n=d\log f/d\log z=1/2+7\delta^2/[2(z^2+\delta^2)]$，与圆周谐波无关，$T=1+yf$。由三维 Einstein 方程 $F_q=-4\chi'^2$，

$$
 \chi_z=-\frac1{2z}\sqrt{nf/T},\quad \chi(0)=0,\qquad
 W=\chi'^2-F=-1-f(1-ny/4).
$$

要求 $V=W$ 且场空间梯度 $(V_u,V_w)=(c,d)W'$。由于 $w$ 单调，以下参数式为单值函数

$$
 A(w)=e^{2u}(2W+cW'/2),\qquad
 B(w)=e^{4u}(-W-cW'/2).
$$

前两式给出 $V,V_u$，沿轨道求导再给出 $V_w$。这些关系同时满足两个标量方程与引力约束。$z=0$ 附近 $\chi$ 首项正比于 $-z^2$，$W=-1+O(z^6)$，故势在该端以 $\chi$ 为变量局部解析，$W'(0)=W''(0)=0$。可在用到的场值区间外平滑延伸，本文不讨论另一个势区的演化。

在四维直接可核对

$$
 R_{\mu\nu}=2w_\mu w_\nu+2B a_\mu a_\nu+A g_{\mu\nu},\qquad
 2\Box w=A_w+B_w(\nabla a)^2.
$$

[独立差分](../results/normal_checks.csv)在 11 个位置、四档步长对四维固有径距的度量因子、场与作用量函数求导，检验三个 Ricci 分量和 $w$ 方程。步长 $\Delta\log b=0.001$ 时最大残差低于 $7\times10^{-10}$。$B>0$ 保证物质主部双曲且对任意零向量 $K$ 满足 $R_{KK}=2(Kw)^2+2B(Ka)^2\ge0$。并未要求势能非负。

[外区表](../results/normal_wall.csv)给出光锥顶点 $r=0.04504855$，外部与之相差约 22.20 倍。$r=0.05$ 面在 $z=0.910395$，初始已有小半径区。固定 $b$ 的方位周长为 $2\pi b e^{-u}\cosh\tau$，沿面固有时间为 $b e^{-u}\tau$，故可以持续扩张。光锥附近按 $b^2$ 解析延拓，$T=0$ 处按 [M4 厚壁第 4 节](M4-thick.md)对 $W(\chi)$ 作偶反射，令 $\chi$ 连续穿过转折值。$A,B$ 仍用上式，$W'$ 反号。没有对整个延拓空间声明完备性或稳定性。

## 3. 圆周不变的两种标量扰动

先固定无 KK 矢量、纯缠绕背景的标量子系统。只考虑外区与对称圆无关的模，记二维 de Sitter 单位度量为 $\gamma$，$\Box_\gamma Y=\lambda Y$。本节谱界按紧支光滑径向函数的二次型闭包给出，不包括改变 AdS 边界源的模式。

### 3.1 场空间法向

场空间方向 $N=(-d,c)$ 上 $V_N=V_{N\chi}=0$，背景法向速度为零。因此法向扰动线性解耦，$V_{uu}=-6V_u-8V$ 给出

$$
 m_N^2=V_{NN}/2=\frac{-8W-6cW'-c^2W''}{2(1-c^2)}.
$$

利用 $dx=ds/b$ 和 $\Psi=\sqrt b\,\delta N$，径向方程写为

$$
 -\Psi_{xx}+\left[\tfrac14+b^2\left(m_N^2+\tfrac{3F-nyf}{4}\right)\right]\Psi=\lambda\Psi.
$$

下面的有理数检验证明 $m_N^2>0,3F-nyf>0$，故 $\lambda\ge1/4$。这排除了[原剖面弯曲轨道](M4-source.md)上找到的那种负方向。

### 3.2 切向及度量耦合

对 $Y$ 的梯度与无迹 Hessian 均非恒零的普通标量谐波，取纵向规范 $h_{ss}=2\alpha Y,h_{sa}=0,h_{ab}=2b^2\psi Y\gamma_{ab}$。在切片维数恰为 2 时，其固有 Ricci 张量在共形扰动下没有无迹部分，$ab$ 无迹方程给出 $\alpha=0$。$sa$ 约束为 $-\psi'=2\chi'\delta\chi$。切片迹方程为

$$
 -\psi''-4\frac{b'}b\psi'-\frac{\lambda+2}{b^2}\psi=2W'\delta\chi.
$$

代入 $W'=2\chi''+4b'\chi'/b$，得到

$$
 -(\psi'/\chi'^2)'=(\lambda+2)\psi/(b^2\chi'^2).
$$

因此以 $P=\sqrt G/(b\chi'^2)$ 为权，$\lambda+2$ 对应 $\int P\psi_q^2dq/\int(P/G)\psi^2dq$。直接检查等价 Schrödinger 势是否处处为正会失败。改用平方配方。定义

$$
 w_0=\frac{\delta^2}{z^2+\delta^2},\quad h=\frac32 z^2-yw_0,\quad
 D_h=G[-h_q-h^2-h(\log P)_q]-\frac94.
$$

分部积分给出

$$
 \int P\psi_q^2dq-\frac94\int\frac P G\psi^2dq
 =\int P(\psi_q-h\psi)^2dq+\int\frac P G D_h\psi^2dq.
$$

下节证明 $D_h\ge0$，故这一耦合通道同样满足 $\lambda\ge1/4$。此结论不覆盖具有退化无迹 Hessian 的特殊谐波、整个矢量扇区或非零圆周动量的壁内混合扰动。

## 4. 连续区间证书

[验证脚本](../validation/normal_proof.py)只用精确有理数作区间运算。置 $x=(1+z^2/\delta^2)^{1/4}$，则 $z^2=10^{-8}(x^4-1)$，$f=3(x^4-1)^2/(5x^7)$，$w_0=x^{-4}$。整个外区和锥内转折均在 $1\le x\le101$ 上，$T(101)<0$，只用到 $T\ge0$ 的分支。下标 1 表示 $d/d\log z$。

$$
 g=1-ny/4-n_1y/(4n)+z^2/2,\quad
 W'=\pm 2g\sqrt{nfT},\qquad
 W''=-4Tg_1-2g[(n+n_1/n)T+f(ny-2z^2)] .
$$

令 $U=-W,S=c^2 g^2 nfT,H=8U-c^2W''$。脚本在 337 个自适应子区间上验证 $U,U^2-S,H,H^2-144S,3F-nyf$ 全部为正。前四项同时保证两个符号的 $B$ 和 $m_N^2$ 为正。

为消除光锥处的相消，令 $d_0=3/2+w_0,e_0=1+(n+n_1/n)/2$。检验的第六项为

$$
 \frac{z^2D_h}{y} =
 T[3z^2+2w_0(1-yw_0)-3e_0+y d_0(2e_0-d_0)]
 +\tfrac94 F-h(F-nyf/2).
$$

当 $y>1/4$ 时程序亦用此式乘 $y$ 后的等价展开。只在外区 $0<z<1$ 用此证推断谱界。半径反差另由 $|d\chi/dx|=\sqrt{3n/(5xT)}$ 在 $[1,100]$ 的 1000 段有理下和得到，$-c\chi(1)>3.03163>3$，此处 $\chi(1)$ 指 $z=1$。这已严格保证超过 20 倍。

## 5. 远处真空的非零圆周模式

局部动能为正不能排除负质量平方。以外区三维 AdS 半径为 1，标量的 Breitenlohner–Freedman 界为 $m^2\ge-1$。这里分析的是渐近真空的常系数问题，仅作必要检验。

$B(0)=1,A(0)=-2$，$\beta=B_w(0)=-A_w(0)=4c/d$，$M=(A_{ww}+B_{ww})/2=4c^2/d^2$。对波数 $k=\ell/R_0\ne0$ 取轴规范 $h_{\xi\xi}=h_{\xi a}=0$，以 $h$ 表示三维度量扰动的迹。记 $v=\delta w, U_a=ik\delta a$，这里 $U_a$ 为标量。线性化的 $\xi\xi$ Einstein 方程及两标量方程给出

$$
 \tfrac12 k^2h=\beta v+4U_a,\quad
 \Box_3 v=(k^2+M)v+\beta U_a,\quad
 \Box_3 U_a=(k^2+4)U_a+(k^2+1)\beta v.
$$

对相应的特征函数，可取 $h_{ij}=g_{ij}D+\nabla_i\nabla_j D/k^2$，其中 $D=2U_a/(k^2+1)$。代入 $\xi i$ 和 $ij$ 方程，分别还原动量约束和 $(k^2+4-\Box_3)D=-2\beta v$。令 $s=k^2$，在 $(v,U_a/\sqrt{s+1})$ 基底上质量矩阵对称。其两本征值为

$$
 m_\pm^2=s+\tfrac12(M+4)\pm\sqrt{(M+4)^2/4+4Ms}.
$$

$k=0$ 应直接从约化势求质量，结果为 $0,4/d^2$。对非零 $k$，检查 $m_-^2\ge-1$ 等价于

$$
 s^2+(6-3M)s+M+5\ge0.
$$

- $R_0=1$ 时，$1\le|\ell|\le6$ 全部违反 BF 界。$|\ell|=4$ 给出 $m_-^2\simeq-8.146$。
- $R_0=1/8$ 时，所有非零模式均有 $s\ge64$，上式为正且递增，第一非零模 $m_-^2\simeq7.621$。$R_0=1/7$ 也通过。选择 1/8 留出余量，没有把它当作唯一的允许值。

[质量谱数据](../results/normal_vacuum.csv)列出五种外部周期的前 11 个谐波。对调短周期的模型，[量子探针](M3-wall.md)需用表中波数 8、16 等，[晶格](M2-falling-material.md)沿相同局域潮汐演化，检查尺寸时需将物理半径缩小八倍。

## 6. 下一项检验

另见[任意圆周波数的矢量型谱界](M4-vector.md)。最关键的未知量是切片标量型扰动在过渡层内、$k\ne0$ 时 $h_{\mu\nu},\delta w,\delta a$ 的耦合谱。真空质量矩阵只适用于渐近端。本文尚未证明整个解线性稳定、非线性稳定或量子自洽。更没有证明存在从均匀初态产生泡的动力学途径。

~~~bash
python -m validation.normal_proof
python -m unittest validation.test_normal
python -m experiments.normal --output results
~~~

AdS 标量界可参见 [Correa、Martínez 与 Troncoso 对 BF 界的讨论](https://arxiv.org/pdf/1010.1259#page=2)。关于引力扰动与泡壁涨落须共同处理的问题，可参见 [Garriga 等，Spectrum of Cosmological Perturbations in the One-Bubble Open Universe](https://arxiv.org/abs/astro-ph/9811257)。本例的具体剖面、区间证书和扰动方程按本文约定推导，无首创性主张。
