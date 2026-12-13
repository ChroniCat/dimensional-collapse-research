# M4 · 跨过整个外部过渡层的矢量型引力扰动

**结果。** 对[共同实验用的直线模型](M4-normal.md)和[反差无界的直线族](M4-family.md)，任意圆周波数 $k$ 都满足下述矢量型径向算子的谱底 $\inf\lambda=1/4$。结论覆盖外部过渡区，包括 $k\ne0$。它只控制一个极化通道。携带物质场扰动的标量型系统仍需单独求解。

## 1. 几何、谐波和规范

令 $s=0$ 在光锥端，$b'=+\sqrt{1+b^2F}$，$r=e^u$，$L=b/r$，撇号指 $d/ds$。把四维度量分成正定的二维基底和单位二维 de Sitter 切片

$$
 h_{AB}dx^A dx^B=r^{-2}ds^2+r^2d\xi^2,\qquad
 g_4=h+L^2\gamma,\qquad \det h=1 .
$$

令 $D$ 为切片联络，$\Box_\gamma Y=\lambda Y$，$V_i=\epsilon_i{}^jD_jY$。曲率交换关系给出

$$
 D^iV_i=0,\quad D^jD_jV_i=(\lambda+1)V_i,\quad
 D^j(D_jV_i+D_iV_j)=(\lambda+2)V_i.
$$

只取 $V\ne0$、$D_{(i}V_{j)}\not\equiv0$ 的普通矢量型扰动。用切片微分同胚消去 $ij$ 矢量剪切，剩下 $\delta g_{Ai}=L^2H_A V_i$。背景标量只依赖基底，置 $\delta a=\delta w=0$ 与其线性方程相容，因为由逆度量产生的项正比于 $D_iV^i$，度量迹扰动为零。混合 Einstein 方程中，物质对 $\delta g_{Ai}$ 的各向同性响应恰与背景切片 Ricci 项抵消。

记 $\mathcal F_{AB}=\partial_A H_B-\partial_B H_A$。令基底指标用 $h$ 升降。混合方程及切片剪切约束为

$$
 \partial_B(L^4\mathcal F^{BA})+(\lambda+2)L^2H^A=0,\qquad
 \partial_A(L^2 H^A)=0 .
$$

可由 [Ishibashi 与 Kodama 第 5.1 节式 (5.2)–(5.3)](https://arxiv.org/pdf/1103.6148#page=20) 的局部张量公式核对。取切片维数 2、曲率 1，将其 $F_A$ 替成 $L H_A$，$k_v^2$ 替成 $-(\lambda+1)$。这里切片为洛伦兹号差，只用上面的微分恒等式。不能沿用紧致黎曼切片的特征值范围或其模展开完备性。结论针对满足这些分离条件的通道。

## 2. 从度量扰动到标量方程

取 $\exp(ik\xi)$，$k=\ell/R_0$。记 $P=L^4\mathcal F_{s\xi}$，$m=r^4/b^2$（这里 $m$ 是正权函数），$\mu=\lambda+2$。若 $\mu\ne0$，两个分量及旋度定义给出

$$
 H_s=\frac{ikP}{\mu b^2},\quad H_\xi=-\frac{mP'}{\mu},\qquad
 -(mP')'+\frac{k^2}{b^2}P=\frac{\mu}{L^4}P .
$$

重建后自动满足剪切约束。我们在 $C_c^\infty(0,\infty)$ 上取径向二次型再作 Friedrichs 闭包，内积权重为 $L^{-4}$。没有允许额外边界源。对 $\mu=0$，原方程直接给出 $P'=ikP=0$，光锥端可积性排除非零常数 $P$。若 $k\ne0$，写 $H_A=\partial_A Q$，则 $(b^2 Q')'-k^2 Q/m=0$，乘 $\bar Q$ 积分排除紧支解。若 $k=0$，$H_\xi$ 与 $b^2H_s$ 为常数，紧支也只能为零。这不分类特殊 Killing 模、边界荷或其他延拓。

## 3. 两次平方配方给出尖锐下界

先取任意紧支 $P$。构造辅助函数 $J(s)=-\int_s^\infty P/L^4\,ds$，令 $t=J/m$。这一步独立于 $k$。沿[背景方程](M4-normal.md)有 $(b^2u')'=b^2V_u/2$，$(bb')'=1-2b^2V$，因此

$$
 (L^4m')'=(4b^2u'-2bb')'=2b^2(V_u+2V)-2=-4B/m-2 .
$$

展开 $J'=m't+mt'$ 并分部积分，得到

$$
 I:=\int\frac{|P|^2}{L^4}ds=\int L^4|J'|^2ds
 =2\int\frac{|J|^2}{m}ds+\int\big[r^4|t'|^2+4B|t|^2\big]ds .
$$

这里 $B$ 是四维缠绕场动能系数。$J$ 靠近零端为常数，$t=O(s^2)$，远端 $J=0$，故两次配方的边界项均消失。令 $h_*=b'/(2b)$，再展开一次

$$
 I=\frac94\int\frac{|J|^2}{m}ds+
 \int r^4\left[|t'-h_*t|^2+\mathcal D |t|^2\right]ds ,
$$

$$
 \mathcal D=4B/r^4-h_*'-h_*^2-4u'h_*-\frac1{4b^2}
 =\frac{15F-3nyf}{4}-c(4g+1)\sqrt{nfT}.
$$

这里 $n=d\log f/d\log z$，其余量沿用直线模型。上式用到了 $b''/b=F-nyf/2$ 和 $u'b'/b=c\sqrt{nfT}/2$。下一节给出 $\mathcal D>0$ 的区间验证。最后分部积分及 Cauchy 不等式给出

$$
 I^2=\left|-\int\bar J P'\,ds\right|^2\le
 \int |J|^2/m\,ds\int m|P'|^2ds\le \frac49 I\int m|P'|^2ds .
$$

从而 $\int(m|P'|^2+k^2|P|^2/b^2)ds\ge(9/4)I$，即 $\lambda\ge1/4$。增加圆周波数只会加上非负项。

下界无法提高。取非零 $\eta\in C_c^\infty((-2,-1))$，令 $P_j=s^{3/2}\eta(\log s/j)$，$j\to\infty$。在支集上 $b=s+O(s^3)$、$r=r_c+O(s^2)$，$r_c>0$。换元 $\log s$ 后导数项与 $I$ 之比趋于 $9/4$，窗函数导数只给出 $O(j^{-2})$ 的修正，混合项积分为零。固定 $k$ 时圆周项与 $I$ 之比为 $O(k^2e^{-2j})$。这证明了谱底，未声称存在底点归一化本征态。

## 4. 连续区间复核与剩余范围

置 $X=z^2$，$x=(1+X/\delta^2)^{1/4}$，$v=x^{-4}$。用 $D_0=(15F-3nyf)/4$ 检验 $D_0>0$ 及 $D_0^2-c^2(4g+1)^2nfT>0$。程序同时复核 $B$ 正性。全程取有理端点。

- $c=0.9$ 的单组在 $1\le x\le101$ 使用 375 段。
- $c=1/2$ 的连续族在 $1\le x\le100$ 同时包含 $0\le\delta^2\le10^{-16}$。大于 100 的部分用 $0\le v\le10^{-8}$、$0\le1/f\le1/59$，将检验量除以 $f$ 或 $f^2$，把 $0\le X\le1$ 分成 64 段。前后合计 180 段。

[验证程序](../validation/test_vector.py)另用径向积分检验完整配方，并用局部差分独立核对 $H_s,H_\xi$ 的旋度和散度。此前[渐近真空标量检查](M4-normal.md)与本节的极化不同。这里仍然没有处理非零圆周波数下由切片标量、缠绕场、径向物质和引力组成的耦合系统。

~~~bash
python -m validation.test_vector
~~~
