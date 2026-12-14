# M4 · 正则轴解的普通引力扰动

本轮固定[正则轴](M4-axis.md)的 $\ell=1$ 和同一组物质函数。用 $\Box_\gamma Y=\lambda Y$ 定义二维 de Sitter 切片的分离常数。在下文的轴正则性与外端边界条件下，得到两个结论。

| 通道 | 本轮结果 |
|---|---|
| 普通矢量型，全部整数圆周波数 | 精确离散谱，最低允许值为 $4\sqrt2$ |
| 普通标量型，全部整数圆周波数 | 包含四分量扩充问题的严格下界 $\lambda\ge1$，物理约束子空间继承此界 |

这里的“普通”指切片梯度及其无迹 Hessian 均不退化，矢量型还要求其对称导数不恒为零。本节没有分类常数谐波、嵌入坐标谐波及 Killing 模。没有证明任意初值、所有边界条件下的完整线性稳定性或非线性稳定性。表中的下界控制指定分离问题，不是材料刚度或自由粒子频率。

## 1. 固定理论及两端条件

令
$$
 r=\tanh\rho,\quad L=\cosh\rho,\quad
 w=\frac1{\sqrt2}\arcsin r,\quad a=\xi,\quad
 A=-2+\cos^2(\sqrt2w),\quad
 B=\sin^2(\sqrt2w)\big[1-\tfrac12\cos^2(\sqrt2w)\big].
$$
圆角 $\xi$ 周期为 $2\pi$。它由无锥缺陷的轴正则性固定，本节不再独立调节外部周期。空间源是[双标量 Einstein 作用量](M4-normal.md)，没有改变物质作用量来寻找扰动。

令
$$
 X=\log\sinh\rho,\quad \beta=\arcsin r=\arctan e^X,\quad
 x=\sin^2\beta,\quad h=1-x,\quad
 dX=\frac{d\rho}{r}=\frac{d\beta}{\sqrt{xh}} .
$$
轴为 $\beta=0$，外端为 $\beta=\pi/2$。在轴侧要求四维度量及场空间的笛卡尔分量光滑。由于 $dw^2+B\,da^2$ 在 $w=0$ 使用极坐标，$\delta a$ 本身可表现出坐标奇异。应检查 $\delta w$ 与 $\sqrt B\,\delta a$ 的旋转组合。

径向主算子先在内部光滑紧支函数上定义，再取 Friedrichs 二次型闭包。外端选择耦合正则奇点系统的快分支，临界重根取无对数支，允许这些主分支所强制的次领级伴随项。标量型结论限定于第 4 节纵向规范中的这一闭包域。矢量型还要重建四维度量，并另行检查轴光滑性与外端混合度量无新增源。两个条件不自动等价，第 3 节的常数主函数属于径向 Friedrichs 域，却被度量重建的两端条件排除。

这些边界条件属于研究假设，本节不声称与所有可能的“无源”处方等价。AdS 质量接近 BF 界时可以有不同自伴延拓，不能由本节推断其余边界条件也稳定，相关理论见 [Ishibashi 与 Wald (2004)](https://arxiv.org/abs/hep-th/0402184)。

## 2. 渐近必要检查

在外端 $u=\log r=0,\ w=w_\infty=\pi/(2\sqrt2)$。三维约化势为
$$
 V(u,w)=A(w)e^{-2u}+B(w)e^{-4u}.
$$
背景处 $A=-2,B=1,A_w=B_w=0$，并且
$$
 \frac12
 \begin{pmatrix}V_{uu}&V_{uw}\\V_{uw}&V_{ww}\end{pmatrix}
 =
 \begin{pmatrix}4&0\\0&-1\end{pmatrix}.
$$
因此圆不变的两个物理标量质量平方为 $4,-1$。后者恰好达到单位 AdS$_3$ 的 BF 界。对圆周波数 $j\ne0$，线性化约束消元后的质量平方为 $j^2+4,j^2-1$。该模型没有第五轮 normal 真空中的径向物质与缠绕标量混合项。此检查只涉及远处真空，下面再控制整个径向区间。

## 3. 矢量型谱可以完整求解

复用[矢量扰动的局部方程](M4-vector.md)。它们由混合 Einstein 方程、切片剪切和物质方程推出，适用于本节的双标量源。记 $\mu=\lambda+2$，$\mathcal F=dH$，在 $\rho,\xi$ 基底取
$$
 P=\frac{L^4}{r}\mathcal F_{\rho\xi}.
$$
对 $e^{ij\xi}$ 和 $\mu\ne0$，
$$
 H_\rho=\frac{ijP}{\mu rL^2},\qquad
 H_\xi=-\frac{rP_\rho}{\mu L^2},\qquad
 -\left(\frac r{L^2}P_\rho\right)_\rho
 +\frac{j^2}{rL^2}P=\frac{\mu r}{L^4}P .
$$
实际度量分量为 $\delta g_{Ai}=L^2H_A V_i$。内积权为 $rL^{-4}d\rho$。令
$$
 \Psi=\sqrt{\sin\beta\cos^3\beta}\,P,\quad
 q=|j|,\quad \nu=\sqrt{1+j^2}.
$$
径向算子化为
$$
 -\Psi_{\beta\beta}+
 \left[\frac{j^2-1/4}{\sin^2\beta}
       +\frac{j^2+3/4}{\cos^2\beta}-4\right]\Psi
 =\mu\Psi .
$$
因此在正则轴和外端快支条件下，
$$
 P_{nj}=r^q(1-r^2)^{(\nu-1)/2}
 P_n^{(q,\nu)}(1-2r^2),\qquad
 \lambda_{nj}=(1+q+\nu+2n)^2-6 .
$$
Jacobi 内积为 $x^q(1-x)^\nu dx$，给出完备离散基。轴侧的两个基底一形式分量中，表观 $\rho^{q-1}$ 项的旋转组合具有正确的 $j\pm1$ 角权，重建度量光滑。

### 一个必须删去的重建例外

$j=n=0$ 在主函数方程中给出 $P=1,\mu=0,\lambda=-2$。此时前面的除以 $\mu$ 不允许，必须返回原方程。由原 Maxwell 型混合方程得 $P$ 常数，剪切约束及轴正则性给出 $H_\rho=0$，另有
$$
 H_\xi=C+\frac P4(1-\operatorname{sech}^4\rho).
$$
轴正则性要求 $C=0$。外端无新增混合度量源要求 $C+P/4=0$。两者使 $P=0$。若 $j\ne0$ 且 $\mu=0$，先有 $P=0,H=dQ$，再由正的径向积分排除满足两端条件的非零 $Q$。所以 $\mu=0$ 不产生本域中的物理模。

剩下的最小值发生在 $|j|=1,n=0$，恰为
$$
 \boxed{\lambda_{\rm vector,min}=4\sqrt2 .}
$$
$j=0$ 的第一个允许值是 $n=1$ 的 $\lambda=10$。只检查主函数可积性会错误保留上面的 $\lambda=-2$。此处额外检查了度量重建。

矢量张量分解的背景参见 [Ishibashi 与 Kodama 第 5 节](https://arxiv.org/abs/1103.6148)。本节切片号差为洛伦兹，不使用紧致球面谐波的特征值范围。

## 4. 普通标量型四分量方程

沿用[第五轮的约束推导](M4-polar.md)的局部公式，重新代入本背景。取纵向规范。其轴光滑性可以在正则基底坐标 $(p,q)$ 中直接检查。将原切片无迹剪切写为 $2L^2E(D_iD_jY-\lambda\gamma_{ij}Y/2)$，混合项写为 $K_A D_iY$。采用 $\delta g\mapsto\delta g-\mathcal L_\zeta g$，取协变规范分量
$$
 \zeta_i=L^2E D_iY,\qquad
 \zeta_A=(K_A-L^2\partial_AE)Y .
$$
它们同时消去剪切与混合项。对普通切片谐波，$E$ 为光滑基底标量、$K_A$ 为光滑基底一形式，$L^2=1+p^2+q^2$ 光滑且处处非零，故该规范变换光滑，也不涉及除以圆周波数。外端仍按第 1 节选定的纵向规范二次型域处理，不额外推断任意边界处方都可保持。

切片无迹方程使剩下的二维基底扰动无迹。略去公共 $Ye^{ij\xi}$，
$$
 \delta g_{AB}=2r^2
 \begin{pmatrix}\alpha&iJ\\iJ&-\alpha\end{pmatrix},
 \quad \delta g_{ij}=2\psi g_{ij},\quad
 \delta w=v,\quad\delta a=iD,\qquad Z=(\alpha,J,v,D)^T .
$$
这里 $J$ 是扰动振幅，与粒子圆周动量无关。记撇号为 $d/dX$。混合约束为
$$
 \psi'=\alpha'+2u'\alpha-jJ-2w'v,\qquad
 j\psi=J'+2u'J-j\alpha-2BD .
$$
对 $j=0$，保留第二式作为约束，不能除以 $j$。例如取 $\alpha=v=\psi=0$ 的另一极化，$J,D$ 可以同时非零，其混合约束及相容条件为
$$
 J'=-2u'J+2BD,\qquad
 D'=\left(2-\frac{\lambda m}{2B}\right)J .
$$
这组配置也包含在第 7 节的直接 Ricci 检查中，不能为方便而将 $j=0$ 的两个振幅都设零。原方程的每个普通解都满足必要的四分量方程
$$
 -(L^2G)^{-1}(L^2G Z')'+\mathcal V Z
 =\lambda m Z,\quad
 G=\operatorname{diag}(1,1,1,B),\quad m=xh .
$$
其中
$$
 B=\frac{x(1+x)}2,\quad
 \mathcal V=j^2I+
 \begin{pmatrix}
 U&4j(2x-1)&R&0\\
 4j(2x-1)&U&0&4x^2\\
 R&0&W&-jB_w\\
 0&4x^2/B&-jB_w/B&4B
 \end{pmatrix},
$$
$$
 U=4-6xh,\quad W=1+4x-6x^2,\quad
 R=4\sqrt2\,x\sqrt{xh},\quad
 B_w=\sqrt2(1+2x)\sqrt{xh}.
$$
$G\mathcal V$ 对称。对完整原方程解，只使用“物理解蕴含四分量方程”这一方向。下面在更大的试函数空间证明正性，无须宣布四分量的全部解都是物理模。$Z=0$ 时，若 $j\ne0$ 约束直接给出 $\psi=0$。$j=0$ 的剩余常径向 $\psi$ 在切片迹式中只可能对应 $\lambda=-2$，并改变外端切片度量源，本域排除它。

## 5. 一次配方覆盖全部整数圆周波数

令
$$
 \boldsymbol\Psi=\sqrt{\tan\beta}\,
 \operatorname{diag}(1,1,1,\sqrt B)\,Z .
$$
范数成为 $\int|\boldsymbol\Psi|^2d\beta$。先对 $\boldsymbol\Psi\in C_c^\infty((0,\pi/2),\mathbb C^4)$ 定义原二次型
$$
 Q=\int \left(|\boldsymbol\Psi_\beta|^2+
 \boldsymbol\Psi^\dagger\mathsf N_j\boldsymbol\Psi\right)d\beta .
$$
取 $\eta=\sqrt{\sin\beta\cos\beta}$。直接求导得
$\eta_{\beta\beta}/\eta=-1/(4x)-1/(4h)-1$。分部积分后
$$
 Q-\|\boldsymbol\Psi\|^2=
 \int\left|\boldsymbol\Psi_\beta-\frac{\eta_\beta}{\eta}\boldsymbol\Psi\right|^2d\beta+
 \int\frac{\boldsymbol\Psi^\dagger M_j\boldsymbol\Psi}{xh}\,d\beta .
$$
余矩阵的非零元素为
$$
 \begin{aligned}
 (M_j)_{11}=(M_j)_{22}&=j^2+6x^2-5x+4,\\
 (M_j)_{33}&=j^2+1+5x-6x^2,\\
 (M_j)_{44}&=j^2+2x(1+x)+x+
    \frac{h^2(4x^2+6x+1)}{(1+x)^2},\\
 (M_j)_{12}&=4j(2x-1),\\
 (M_j)_{13}&=4\sqrt2\,x\sqrt{xh},\\
 (M_j)_{24}&=4\sqrt2\,x\sqrt{x/(1+x)},\\
 (M_j)_{34}&=-2j(2x+1)\sqrt{h/(1+x)} .
 \end{aligned}
$$

### 5.1 三个波数的有理数证明

用正对角矩阵
$$
 D_*=\operatorname{diag}\left(1,1,\sqrt{2x/h},\sqrt{2x(1+x)}\right),\quad
 K_j=\operatorname{diag}(1,1,h,1+x)D_* M_jD_* .
$$
$K_j$ 为多项式矩阵。它的每个前导主子式和 $M_j$ 对应主子式有相同的符号。写
$$
 d=j^2+6x^2-5x+4,\quad c=4j(2x-1),\quad e=-4jx(2x+1).
$$
则
$$
 K_j=\begin{pmatrix}
 d&c&8x^2&0\\
 c&d&0&8x^2\\
 8x^2h&0&2x(j^2+1+5x-6x^2)&eh\\
 0&8x^2(1+x)&e(1+x)&
 2x[j^2(1+x)^2+6x^4+5x^3+x^2+7x+1]
 \end{pmatrix}.
$$
对 $j=0,1,2$ 的各四个前导主子式，程序以有理数精确展开行列式，再把多项式转换为 $[0,1]$ 上的 Bernstein 基。全部系数非负且至少一个严格正。因此在 $0<x<1$ 所有主子式严格正，Sylvester 判据给出 $M_j>0$。这不依赖采样网格和浮点容差。

[证书程序](../validation/axis_stability_proof.py)只有多项式加乘、排列展开行列式和精确分数。四项行列式的次数依次为 $2,4,7,12$。高阶项在轴或外端可以为零，不影响开区间严格正性。

### 5.2 覆盖剩余整数

在固定 $x$ 下，$\partial_jM_j$ 的对角均为 $2j$，非对角仅剩 $(1,2)$ 和 $(3,4)$ 两对。它们的绝对值都不大于 4。第一对显然，第二对可平方后用
$$
 (2x+1)^2(1-x)\le4(1+x)
$$
核对。因此 $j\ge2$ 时 $\partial_jM_j\ge0$，已证的 $M_2>0$ 覆盖全部 $j\ge2$。负 $j$ 由翻转第 2、4 分量得到相同谱。连同单独检查的 $0,1$，所有整数均覆盖。

由紧支函数上的恒等式取闭包，得到
$$
 \boxed{Q\ge\|\boldsymbol\Psi\|^2,\qquad \lambda_{\rm polar}\ge1.}
$$
下界未宣称尖锐。数值离散的最小值不能替代这条连续证明。

## 6. 为什么轴上的坐标奇异不会使谱证明失效

轴侧对两对分量作常正交变换，Schrödinger 势的 $1/\beta^2$ 系数为
$$
 (j-2)^2-\tfrac14,\ (j+2)^2-\tfrac14,\
 (j-1)^2-\tfrac14,\ (j+1)^2-\tfrac14 .
$$
前两项是基底无迹度量的两个旋转分量，后两项是场空间切向的两个分量。光滑性给出 $\boldsymbol\Psi$ 的正指标支 $\beta^{1/2+|j\pm2|}$ 和 $\beta^{1/2+|j\pm1|}$。指标为零时使用 $\sqrt\beta$，排除 $\sqrt\beta\log\beta$。

临界支不需要在端点强制比光滑性更快地归零。这里 $Q$ 的取值定义为内部紧支截止序列的二次型闭包极限，不能任意替换成各项端点反常积分或丢弃有限边界项。取在对数坐标中缓慢变化的截止函数 $\chi_\epsilon$。对于临界主支 $\boldsymbol\Psi\sim\sqrt\beta\,v$，新增的平方配方能量为 $\int\beta|\chi_\epsilon'|^2d\beta$，可随对数过渡区增宽而趋于零。余矩阵在零指标通道的首项为零，且光滑组合的其余项具有正幂，故剩余积分可控。于是临界主支能够保留在 Friedrichs 域中。

外端 BF 无对数支采用同样的截止极限。这里的端点幂律指耦合 Frobenius 系统的主分支，允许其诱发的次领级项。这解释了本节的光滑模式与所选二次型域的联系。

渐近端未归一化的扩充系统常矩阵有四个质量值
$$
 j^2-1,\quad j^2+4,\quad
 (\sqrt{1+j^2}-2)^2-1,\quad
 (\sqrt{1+j^2}+2)^2-1 .
$$
后两项涉及扩充约束与引力分量，不能都算作独立物理标量。第一项在 $j=0$ 时临界，所以外端边界选择特别重要。

## 7. 检查及下一缺口

[求解器](../solver/axis_stability.py)包含原坐标四分量方程、Liouville 变换、余矩阵和精确矢量模。[测试](../validation/test_axis_stability.py)从四维度量的一二阶坐标导数独立重算 Ricci 张量，覆盖 $j=0,1,3$，检查约束相容的局部扰动。另以 Jacobi 微分方程及积分内积核对矢量谱，以紧支试函数独立比较原二次型和变换后的二次型。连续正性来自第 5 节的有理证书。

对 $\tau$ 方向作切片方位傅里叶展开，分离振幅满足
$Y''+\tanh\tau\,Y'+[\lambda+\ell_\phi^2\operatorname{sech}^2\tau]Y=0$。
上述普通通道的 $\lambda>1/4$ 排除了这个分离方程晚时的指数增长支。并未建立对任意完整初值的能量估计，也未处理所有退化谐波。

下一项几何工作应直接处理常数 $Y$ 与无迹 Hessian 恒零的切片模，并保留轴处笛卡尔光滑性。不能因普通通道有谱隙，就把缺失的对称变化宣布为规范或稳定。

~~~bash
python -m validation.axis_stability_proof
python -m unittest validation.test_axis_stability -v
python -m experiments.axis_stability --output results
~~~
