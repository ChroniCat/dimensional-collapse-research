# M4：正则轴的例外谐波与边界域障碍（第七轮）

## 1. 本轮结论与适用范围

本轮仍使用第六轮的 **同一作用量、同一 $\ell=1$ 正则轴解**。没有改变势函数，也没有以改变 $\ell$ 作为零模。普通谐波的正谱结论不自动覆盖例外谐波。

本轮实质完成三件事：

1. Killing 矢量型的剩余曲率由一个常数控制；轴光滑与外端无新增混合度量源共同令该常数为零。
2. 给出三个嵌入标量谐波的精确 Lie 族。它们保持领先源，却移动边界点，不能直接按“小规范”删除。
3. 构造一个 **生成矢量趋零、领先源不变、原线性场方程成立，但辅助普通标量型 Friedrichs 域不被保持** 的闭式反例。由此确定上一轮不能直接跨越的边界步骤。

第三项不是不稳定模：它是纯 Lie 扰动。它否定的是“规范矢量在外端趋零，因此自动保持完整的 Friedrichs 边界域”这一推断。本轮没有证明全部例外扇区稳定，也没有证明出现物理不稳定。

## 2. 固定背景与例外谐波

取

$$
 ds^2=d\rho^2+L^2\gamma_{ij}dy^idy^j+r^2d\xi^2,
 \qquad L=\cosh\rho,\quad r=\tanh\rho,
 \qquad \gamma=-d\tau^2+\cosh^2\tau\,d\phi^2,
$$

$$
 w={1\over\sqrt2}\arcsin r,\qquad a=\xi,
 \qquad A=-1-\sin^2(\sqrt2w),\quad
 B={1\over2}\sin^2(\sqrt2w)[1+\sin^2(\sqrt2w)].
$$

作用量为 $\frac12\int\sqrt{-g}\,[R-2(\nabla w)^2-2B(\nabla a)^2-2A]$。原方程使用

$$
 R_{\mu\nu}=2\partial_\mu w\partial_\nu w+
 2B\partial_\mu a\partial_\nu a+A g_{\mu\nu},\qquad
 2\Box w-A_w-B_w(\nabla a)^2=0,\quad
 B\Box a+B_w\nabla w\cdot\nabla a=0.
$$

记 $X=\log\sinh\rho$、$R=e^X$、$x=r^2$、$h=1-x$、$m=xh$，因而 $d\rho=r\,dX$，$L^2=1/h$。下文撇号表示 $d/dX$。

对 $\Box_\gamma Y=\lambda Y$，普通分解在 $D_iY=0$ 或 $(D_iD_j-\frac12\gamma_{ij}\Box_\gamma)Y=0$ 时失去独立方程。具体例外是常数 $Y$，以及

$$
Y_0=\sinh\tau,\quad Y_1=\cosh\tau\cos\phi,\quad
Y_2=\cosh\tau\sin\phi,\qquad
D_iD_jY=-\gamma_{ij}Y,\quad\lambda=-2.
$$

这些函数是全局 $dS_2$ 嵌入坐标；其幅度可随 $|\tau|$ 指数增长。不能用普通谐波 $\lambda\ge1$ 的结论代替它们自身的规范与边界分析。一般谐波分解的背景可参照 [Ishibashi–Kodama 的综述](https://arxiv.org/abs/1103.6148)；这里的系数与判断由上述固定模型独立计算。

## 3. Killing 矢量型：电荷常数被两端边界排除

设 $V_i$ 是 $dS_2$ Killing 场，扰动 $\delta g_{Ai}=L^2H_A V_i$。$D_{(i}V_{j)}=0$ 使通常的剪切方程消失，不能再引用普通矢量型的散度约束。保留原混合 Einstein 方程后，令 $F=dH$，得到

$$
 dP=0,\qquad P={L^4\over r}F_{\rho\xi}.
$$

非零 $P$ 只能属于圆周波数 $j=0$。积分并要求轴的 Cartesian 分量光滑，得到

$$
 H_\xi(\rho)={P\over4}(1-\operatorname{sech}^4\rho).
$$

轴端 $H_\xi=O(\rho^2)$，允许；外端 $H_\xi\to P/4$，是新增的领先混合度量源。因此固定此源给出 $P=0$。此时 $H$ 是基底圆盘上的光滑闭一形式，故 $H=dQ$；圆周在轴处可缩，没有另一个环绕 holonomy。外端取零的 $Q$ 可由小规范去除；$j=0$ 的边界常数只生成背景本身的全局 Killing 对称，可先减掉而不改变扰动。

因此，在轴光滑、无新增混合源的这一扇区，**没有剩余非零 $F$**。这一步没有借用普通矢量型谱来覆盖例外情形。

## 4. 嵌入谐波：一个保持源但移动边界点的精确族

对任意上述嵌入谐波，定义

$$
 \Xi^\rho=2CrY,\qquad \Xi^i=C(2+h)D^iY,\qquad\Xi^\xi=0.
$$

直接 Lie 微分给出

$$
 \delta g_{\rho\rho}=4ChY,\quad
 \delta g_{\xi\xi}=4Cr^2hY,\quad
 \delta g_{ij}=-6Ch\,g_{ij}Y,\quad\delta g_{Ai}=0,
$$

$$
 \delta w=\sqrt2Cr\sqrt h\,Y,\qquad\delta a=0.
$$

由于背景满足同一组原方程，微分同胚协变性精确保证其线性残差为零。另以坐标度量的二阶 jet 重建四维 Ricci 张量，检查全部 Einstein 分量和两个标量方程，结果与此恒等式一致。其曲率标量变化为 $\delta\mathcal R=-16Cr^2hY=\Xi^\rho\partial_\rho\mathcal R$，其中背景 $\mathcal R=-6+4h$。

轴侧 $\Xi^\rho=O(\rho)$，场与度量的 Cartesian 组合光滑。外端归一化度量变化为 $O(R^{-2})$，物质场取 BF 无对数快支；领先源未变。不过

$$
 \Xi^\rho\longrightarrow 2CY,\qquad
 \Xi^i\longrightarrow 2CD^iY.
$$

因此必须区分两种物理定义：

| 边界约定 | 对此三维 Lie 族的处理 |
|---|---|
| 小规范固定边界点 | 此生成元不在小规范群内；不能直接删除 |
| 允许保持源的边界对称 | 可视为边界对称轨道或集体坐标候选；是否再商掉由相空间与荷定义决定 |

本轮不把它叫作传播不稳定，也不声称已证明其全局无害。有限时间片上的局部 Lie 等价是精确的；嵌入谐波的梯度场在完整全局 $dS_2$ 上未必生成完备流。例如 $Y_0$ 在全局共形时间中对应平移，可移动共形时间端点。决定其是否有非零渐近荷、以及是否应被视为轴位置或边界参考系的集体自由度，仍需明确渐近辛结构。

## 5. 去迹规范的 Green 尾与一个精确反例

### 5.1 消除混合分量后的剩余规范

取嵌入谐波的生成元

$$
 \Xi_A=-L^2\partial_A f\,Y,\qquad \Xi^i=fD^iY.
$$

这里 $f=f(\rho)e^{ij\xi}$，$A$ 表示基底坐标。这两个部分的混合 Lie 项精确抵消。定义基底迹振幅

$$
 S={1\over2}g^{AB}\delta g_{AB}/Y .
$$

其规范变化为 $S=-\mathscr D f$，其中

$$
 \mathscr D f=\operatorname{div}_{g_{\rm base}}(L^2\nabla f)
 ={1\over r}\partial_\rho(rL^2\partial_\rho f)
 -{j^2L^2\over r^2}f
 ={f''+2xf'-j^2f\over m}.
$$

设 $q=|j|$、$\nu=\sqrt{1+j^2}$。轴正则的齐次解为

$$
 u_j=R^q{}_2F_1\!\left({q+1+\nu\over2},{q+1-\nu\over2};q+1;-R^2\right),
 \quad u_j\sim A_jR^{\nu-1},\quad
 A_j={\Gamma(q+1)\Gamma(\nu)\over\Gamma((q+1+\nu)/2)^2}.
$$

外端衰减齐次解以 $R^{-1-\nu}$ 归一化，带权 Wronskian 为 $-2\nu A_j$。故在积分收敛的衰减类中，满足轴光滑且 $f\to0$ 的解 $\mathscr D f=-S$ 有尾

$$
 f\sim {I_j\over2\nu A_j}R^{-1-\nu},\qquad
 I_j=\int_0^\infty u_j S r\,d\rho .
$$

相应生成元及无迹辅助幅度可含 $R^{1-\nu}$。$|j|\ge2$ 时此尾不产生下面的普通型 Friedrichs 障碍；$j=0$ 时径向生成元可趋于非零常数，关联上一节的边界轨道。**$|j|=1$ 是不能跳过的情形**：虽趋零，却落在辅助重力慢支。要求去迹步骤保持该普通型域，需要审计 $I_1=0$ 这一兼容条件或给出等价的规范不变边界定义。

### 5.2 原约束不会自动令 $I_1=0$

令 $\nu=\sqrt2$、$b=2+\sqrt2$，取

$$
 \boxed{f=R(1+R^2)^{-b/2}e^{i\xi}.}
$$

$f'=(1-bx)f$，$b^2=4b-2$，直接代入得到

$$
 \boxed{\mathscr D f=-b^2f,\qquad S=b^2f.}
$$

将它放入上述生成元即得到一个精确纯 Lie 解。以基底 Cartesian 坐标 $p=R\cos\xi$、$q=R\sin\xi$ 表示，

$$
 f=(p+iq)(1+p^2+q^2)^{-b/2},\qquad
 \Xi^a=-(1+R^2)^2\delta^{ab}\partial_b f\,Y .
$$

它们在轴光滑；$\Xi^\xi$ 的极坐标表达出现 $1/\rho$ 不构成轴奇点。取实部或虚部均得实扰动。外端 $\Xi^\rho,\Xi^\xi=O(R^{1-\sqrt2})\to0$，$\Xi^i=O(R^{-1-\sqrt2})$；正交标架分量也趋零。在紧化坐标 $z=1/R$ 中矢量的边界值为零，但存在分数幂，不能据此宣称满足任意更强的边界可微性或相空间要求。

其兼容矩严格为正：

$$
 \boxed{ I_1=b^2\int_0^\infty u_1 f r\,d\rho
 =2\sqrt2 A_1\simeq 3.028143309955>0. }
$$

等式直接来自 $[rL^2(u_1\partial_\rho f-f\partial_\rho u_1)]_0^\infty=-I_1$，并不依赖数值拟合。这里的 $I_1$ 是所选 $j=1$ **径向谐波振幅的兼容矩**，不是规范不变荷，也不是能量；对取实后的角函数再作整圈积分自然可能为零，与此矩无关。

这个例子同时满足局部原场方程、轴光滑、外端生成元点值趋零和领先源不变，故这些条件本身 **不能推出 $I_1=0$**。它不反驳另行规定“所有允许规范必须保持完整外端域”的命题，因为它正好不满足后一个要求。

### 5.3 有限范数与 Friedrichs 二次型是两个条件

写 $\delta g_{AB}=2r^2\begin{pmatrix}a&iJ\\iJ&c\end{pmatrix}Ye^{i\xi}$、$\delta g_{ij}=2\psi g_{ij}Ye^{i\xi}$、$\delta w=vYe^{i\xi}$、$\delta a=iDYe^{i\xi}$。上述反例在外端有

$$
 (\alpha,J,D)\sim(-1,\sqrt2,-1)R^{1-\sqrt2},\quad
 \alpha=(a-c)/2,\quad
 \psi\sim(1+\sqrt2)R^{1-\sqrt2},\quad
 v\sim{1+\sqrt2\over\sqrt2}R^{-\sqrt2},
$$

而 $S=a+c=b^2f=O(R^{-1-\sqrt2})$ 更快。归一化度量变化与物质扰动趋零，领先源不变；实际坐标分量 $\delta g_{ij}=O(R^{3-\sqrt2})$ 仍增长，不能笼统称“全部度量分量趋零”。

由该 exceptional 扰动的分量形成辅助四向量 $Z=(\alpha,J,v,D)$，使用第六轮的变换

$$
 \Psi=\sqrt{\tan\beta}\operatorname{diag}(1,1,1,\sqrt B)Z,
 \quad\beta=\arctan R,\quad s=\pi/2-\beta\sim R^{-1},
$$

得到 $\Psi\sim s^{\sqrt2-3/2}(-1,\sqrt2,0,-1)$。其 $L^2(d\beta)$ 范数收敛，但第六轮完成 Hardy 平方后的二次型发散。确切地，对截断积分 $F(X)=\int_0^X d\widetilde X\,(Q-\|\Psi\|^2)$ 的正密度有

$$
 F(X)\sim4(2-\sqrt2)e^{(4-2\sqrt2)X}\longrightarrow\infty.
$$

可由 $M_1(1)c=(2-\sqrt2)^2c$、$c=(-1,\sqrt2,0,-1)$ 与平方项共同核对；密度系数为 $8(2-\sqrt2)^2$。因此 **此辅助四向量不属于普通型的 Friedrichs 二次型域**。它并非普通型算子的 $\lambda=-2$ 本征解；更不能把这个辅助二次型称为纯规范扰动的物理正则能量。

本轮解决的是边界兼容问题的真伪：保领先源与点值趋零不够。下一步必须先定义完整 exceptional 相空间及其允许规范，再讨论能否将其映入普通型域。不能为获得想要的稳定结论而默默增加或删除分支。

## 6. 常数 $Y$：独立原方程与静态响应证据

对 $D_iY=0$，采用基底共形规范 $\delta g_{AB}=2\chi g_{AB}e^{ij\xi}$、切片振幅 $\psi$ 与物质振幅 $(v,iD)$。这里不存在普通型混合约束；从原方程得到下列系统。记 $w'=\sqrt{m/2}$、$B=x(1+x)/2$、$B_w=2w'(1+2x)$、$A_w=-4w'$：

$$
\begin{aligned}
\psi''&=-4x\psi'+j^2\psi-2m\psi+4x\chi-xA_wv,\\
v''&=-2xv'+(j^2+1+2x-4x^2)v-2w'\psi'+xA_w\chi-jB_wD,\\
D''&=-(2x+B_ww'/B)D'+j^2D-j(2\psi+B_wv/B),\\
\chi''&=j^2\chi-\psi''+j^2\psi-2x\psi'-2w'v'-2w'v+2jBD+2x(1+x)\chi.
\end{aligned}
$$

还必须保留两个 Einstein 约束：

$$
\begin{aligned}
0&=\psi''+j^2\psi+2(2x-1)\psi'-2x\chi'+2w'v'-B_wv+2jBD,\\
0&=j\psi'+j(2x-1)\psi-jx\chi+jw'v+BD'.
\end{aligned}
$$

在 $j=0,1,3$ 的独立状态上，代入这两条约束后，以四维 Ricci 与标量方程重建验证全部原线性残差。未把 ordinary 模式缺失的方程补回。

$j=0$ 的第二条给出 $D'=0$；常数角场变化被固定角场源条件排除。偶扇区令 $v=\sqrt{m/2}\,V$，得到数值更稳定的三变量系统

$$
\begin{aligned}
\psi''&=-4x\psi'-2m\psi+4x\chi+2xmV,\\
V''&=-2hV'+8mV-2\psi'-4x\chi,\\
\chi''&=-\psi''-2x\psi'-mV'-2mhV+2x(1+x)\chi.
\end{aligned}
$$

轴正则级数有三个参数 $(\chi_0,\psi_0,V_0)$。精确残余解 $(\chi,\psi,V)=(h,x,1)$ 是径向共形 Lie 变化；它改变领先切片源，不能当作已允许的小规范删除。它不改变下面的两个源响应，所以可以用它与 $(0,1,0)$、$(0,0,1)$ 两组轴数据构成响应分析的基底；若两组响应均为零，余下的该 Lie 方向再由固定切片源条件排除。

令 $\kappa=\sqrt5-1$，测量外端的 radion 增长系数与 BF 对数系数估计

$$
 A=\chi e^{-\kappa X},\qquad B=V'-V''/\kappa.
$$

第二式消去领先的 radion 污染，仍有衰减的次领级误差。以 $X=-8$ 的四阶轴级数出发，对两组正则数据形成 $2\times2$ 响应矩阵。在容差 $10^{-13}$、外截断 $X=10$，

$$
\det\begin{pmatrix}A_\psi&A_V\\B_\psi&B_V\end{pmatrix}
\simeq0.8105357713681,\qquad
B_\psi-(A_\psi/A_V)B_V\simeq1.107434882213.
$$

容差 $10^{-9},10^{-11},10^{-13}$ 与截断 $X=6,8,10$ 的九组结果显示收敛。这提供了 **$j=0$ 固定源静态零模不存在的数值证据**，不是区间算术证书或解析无核证明。$j\ne0$ 常数谐波的完整源响应仍未分类；也不能由常数 $Y$ 本身不随时间变化推导整个系统的动力学稳定。

## 7. 当前状态及可复现入口

| 问题 | 本轮状态 |
|---|---|
| Killing 矢量的非零曲率模式 | 已由轴与外端条件排除 |
| 三个嵌入谐波的大边界 Lie 方向 | 精确构造，需保留其边界对称解释 |
| $j=1$ 去迹规范的外端兼容条件 | 精确导出；闭式反例证明无源条件不自动保证它 |
| 将全部 embedding 模映入 ordinary Friedrichs 域 | 未完成；不得引用普通正谱完成此步 |
| 常数 $Y,j=0$ 固定源静态无核 | 有收敛数值证据，未有严格证书 |
| 常数 $Y,j\ne0$ 源响应与完整分类 | 未完成 |
| 包含全部例外扇区的线性稳定 / 非线性稳定 | 均未证明 |

代码与数据：

- `solver/axis_exceptional.py`：Lie 振幅、兼容矩、正二次型密度、静态原方程与缩放射击。
- `validation/test_axis_exceptional.py`：5 项检查；包括原四维 Einstein 与两个标量方程、静态两约束、非零矩与边界条件。
- `experiments/axis_exceptional.py`：生成 `axis_exceptional_embedding.csv` 9 行、`axis_exceptional_boundary.csv` 8 行、`axis_exceptional_static.csv` 9 行，共 26 行。
- `validation/audit_axis_exceptional.py`：独立端点 Wronskian 检查兼容矩，以五点导数独立检查正二次型，并检查静态响应的代数关系与收敛。

```bash
python -m experiments.axis_exceptional --output results
python -m unittest validation.test_axis_exceptional
python -m validation.audit_axis_exceptional results
```

本轮形成的下一步问题是具体的：指定保持完整边界域的规范群和渐近辛结构，再处理 $j=1$ embedding 的完整物理解空间；对常数扇区继续完成受约束源响应及严格无核判断。这些工作有了明确的反例、方程与审计入口，但尚不能以“完整稳定性已解决”表述。
