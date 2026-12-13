# M4 · 小圆半径的真空泡能否靠压差持续扩大？

**指定两个真空和壁张力后，2+1 维自引力薄壁模型有精确的扩张阈值。** 但即使通过阈值，也必须另查势能的四维来源。本文的四次势在外部平坦时无法通过四维零能量条件。把两侧真空能都下调后，可以出现很小的参数交集，最简单的单场缠绕源仍会在势垒顶失去双曲性。

这里的 $R$ 是爱因斯坦标架下泡的半径，紧致圆的半径记为 $r=e^u$。泡变大指更多区域进入较小的 $r$ 真空。两个真空的 $r$ 都严格大于零。

## 1. 从光滑有效场出发

取外部圆半径为长度单位，$\theta$ 周期 $2\pi$，不激发 Kaluza–Klein 矢量。取 $\kappa=8\pi G_3$。在四维爱因斯坦项中代入度量，积分掉圆方向并略去全散度，再加上待检验的有效势，得到

$$
 ds_4^2=e^{-2u}g_{ab}dx^a dx^b+e^{2u}d\theta^2,\qquad
 S_3=\int\sqrt{-g}\left[\frac{\mathcal R_3-2(\partial u)^2}{2\kappa}-V(u)\right]d^3x .
$$

三维方程为 $\mathrm{Ric}_{ab}^{(3)}=2u_a u_b+2\kappa Vg_{ab}$ 和 $\Box u=\kappa V_u/2$。指定 $a,\Delta>0$，$L\ge0$，$B>3\Delta$，取

$$
 z=-u/a,\quad V=V_0(z)-L,\quad
 V_0=Bz^2(1-z)^2-\Delta z^2(3-2z).
$$

外部 $u_+=0$，$V_+=-L$，内部 $u_-=-a$，$V_-=-(L+\Delta)$。两端的 $V_{uu}$ 分别为 $2(B-3\Delta)/a^2$、$2(B+3\Delta)/a^2$，所以三维半径模在两个真空都有正质量平方。内部真空压强较大，差值为 $\Delta$。势垒顶 $z_t=(1-3\Delta/B)/2$。

## 2. 有自引力的薄壁判据

单独研究一个张力恒定为 $\sigma>0$ 的圆环，表面压强为 $-\sigma$。此处 $\sigma$ 是输入。取内区正则，外区质量参数 $0\le\mu<1$，两侧法向都朝半径增加的方向。真空度量及参数为

$$
 ds_\pm^2=-f_\pm dt_\pm^2+f_\pm^{-1}dR^2+R^2d\varphi^2,\qquad
 f_-=1+(c+\kappa\Delta)R^2,\quad f_+=1-\mu+cR^2,\quad c=\kappa L.
$$

记壁固有时间为 $\tau$，$\beta_\pm=\sqrt{\dot R^2+f_\pm}>0$。由 Israel 拼接条件的两个分量得到

$$
 \beta_- -\beta_+=sR,\qquad
 \frac{\ddot R+(c+\kappa\Delta)R}{\beta_-}
 -\frac{\ddot R+cR}{\beta_+}=s,\qquad s=\kappa\sigma.
$$

取平方差后与原式联立，得

$$
 h=\frac{\Delta/\sigma-s}{2},\quad b=\frac{\mu}{2s},\quad
 \lambda=h^2-c,\qquad
 \beta_+=\frac{b}{R}+hR,\quad \beta_-=\frac{b}{R}+(h+s)R.
$$

故 $\dot R^2=\lambda R^2+b^2/R^2+2hb-1+\mu$。时间分量给出 $\ddot R=\lambda R-b^2/R^3$，在静止点仍成立。要从有限半径扩张到任意大半径，需 $\beta_+>0$ 且 $\dot R^2\ge0$。在本分支由静止出发，存在持续扩张解的充要条件为

$$
 h>\sqrt c\qquad\Longleftrightarrow\qquad
 \Delta>\kappa\sigma^2+2\sigma\sqrt{\kappa L}.
$$

只检查 $\lambda>0$ 会误收 $h<0$ 的解。若 $h\le0$，由 $\ddot R=\beta_+(2h-\beta_+/R)-cR$ 知初加速度严格为负。若 $0<h\le\sqrt c$，则 $\lambda\le0$，静止出发仍向内收缩。等号时 $b=0$ 与静止约束不相容。

在允许增长时，静止初值 $R_0$ 确定 $b=R_0[\sqrt{1+(c+\kappa\Delta)R_0^2}-(h+s)R_0]$。令 $k=\sqrt{\lambda}$，由 $b\ge0$ 和初加速度变号点 $b=kR_0^2$ 得

$$
 R_0\le R_z=1/k,\qquad R_{\rm crit}=[2k(h+s+k)]^{-1/2}.
$$

$R_0<R_{\rm crit}$ 时收缩，等号时为不稳定静止解，$R_{\rm crit}<R_0\le R_z$ 时持续扩张。加速度对固定 $b$ 随 $R$ 严格递增，故离开临界点后不会折返。该区间 $\mu$ 在临界点取最大值 $s/(h+s+k)<1$。弱引力极限 $R_{\rm crit}\to\sigma/\Delta$，$R_z\to2\sigma/\Delta$。前者是力平衡半径，后者对应 $\mu=0$。

例如 $\kappa=\Delta=1,\ \sigma=1/2,\ L=0$ 时，$R_{\rm crit}=1/\sqrt3$，$R_z=4/3$。初半径取临界值的 0.999 倍，在 $\tau=4.414$ 时减半。取 1.001 倍，在 $\tau=5.339$ 时加倍。这里比较的是不同初态，各自的 $\mu$ 由静止约束决定。

## 3. 回到四维检验能量条件

**本节只对光滑场使用回升公式。** 两端 $u$ 不同，直接拼接两块四维真空会让壁上的圆周长不连续。三维薄壁轨迹本身没有给出四维光滑解。

对第 1 节的光滑解，四维 Ricci 张量满足

$$
 \mathrm{Ric}^{(4)}_{ab}=\mathrm{Ric}^{(3)}_{ab}-2u_a u_b+g_{ab}\Box u,\qquad
 \mathrm{Ric}^{(4)}_{\theta\theta}=-e^{4u}\Box u.
$$

设 $K$ 是四维零向量，$K^{\hat\theta}=e^u K^\theta$，则

$$
 \mathrm{Ric}^{(4)}_{KK}=-\kappa e^{2u}(2V+V_u)(K^{\hat\theta})^2.
$$

故四维经典爱因斯坦方程所需的零能量条件（NEC）等价于 $(e^{2u}V)_u\le0$。从 $u=-a$ 到 $0$ 的端点约束为 $L\ge\Delta/(e^{2a}-1)$，排除 $L=0$。沿全段的精确条件更强，要求

$$
 L\ge L_{\rm NEC}=\max_{0\le z\le1}
 \left[V_0(z)-\frac{V_0'(z)}{2a}\right].
$$

这也解释了为何三维正号标量动能不足以保证四维 NEC。表格用多项式的端点和所有区间内驻点求最大值。若实际解超出两真空之间的区间，还需检验超出部分。

## 4. 一种张力估计下的窄窗口

取 $\Delta=0$ 的平直静态畴壁近似。在横向固有距离 $\ell$ 上有 $|dz/d\ell|=\sqrt{\kappa B}\,z(1-z)/a$。积分能量及从 $z=0.1$ 到 $0.9$ 的宽度给出

$$
 \sigma_0=\frac{a}{3}\sqrt{B/\kappa},\qquad
 w=\frac{2a\ln9}{\sqrt{\kappa B}}.
$$

替换 $\sigma=\sigma_0$ 仅给出估计。需关注倾斜量 $16\Delta/B$、$w/R$、$w\sqrt{\kappa(L+\Delta)}$ 和 $w\kappa\sigma_0$ 等是否足够小。这些诊断不构成误差上界，也没有建立相对高阶模或量子引力尺度的有效场论适用范围。

令 $q=\kappa\sigma_0^2/\Delta=a^2B/(9\Delta)$。增长要求 $q<1$ 且 $L<L_g=\Delta(1-q)^2/(4q)$。若 $B/\Delta\ge36$，在 $z=(3+\sqrt3)/6$ 处有 $V_0\ge0$ 和 $-V_0'=B\sqrt3/9+\Delta$，故

$$
 \frac{B\sqrt3}{18a}<L_{\rm NEC}\le L<L_g<
 \frac{9\Delta^2}{4a^2 B}
 \quad\Longrightarrow\quad
 a<\frac{27\sqrt3}{2}\left(\frac{\Delta}{B}\right)^2.
$$

取 $B/\Delta=1024$，必要条件为 $a<2.23\times10^{-5}$。在 $\Delta=\kappa=1,\ a=10^{-5}$ 时，$L_{\rm NEC}\simeq9.904\times10^6$，$L_g\simeq2.197\times10^7$。取 $L=1.05L_{\rm NEC}$，$w/R_{\rm crit}\simeq0.0102$，估计能增长的泡只将圆半径降至原来的 $0.99999000005$。同一组扫描到半径比 $1/20$ 时，$q\simeq1021$ 且 $w\kappa\sigma_0\simeq13.1$，薄壁近似本身已失控。**上述界只约束这一势族与张力估计的组合，不能排除大幅变化的厚壁解。**

## 5. 两类四维标量源的障碍

先取任意个最小耦合标量 $\chi^I$，普通二次动能的靶空间度规 $H_{IJ}(\chi)$ 正定，势能 $W(\chi)$ 任意，且没有其他物质。第 3 节对所有 $K^\theta=0$ 的零向量都给出

$$
 0=T_{KK}=H_{IJ}(K^a\partial_a\chi^I)(K^b\partial_b\chi^J).
$$

三维零向量张成切空间，所以每个标量只能依赖 $\theta$。在这类背景上将物质作用量沿圆积分，可得 $V=A_1e^{-2u}+A_2e^{-4u}$，其中 $A_1=\int Wd\theta$，$A_2=\tfrac12\int H_{IJ}\partial_\theta\chi^I\partial_\theta\chi^Jd\theta\ge0$。此势至多有一个非退化驻点，无法提供两个稳定的圆半径。这个约束依赖第 1 节不含其他低维场的几何与方程。

再尝试四维拉格朗日密度 $-P(X)$，其中 $X=(\partial\chi)^2$，周期标量 $\chi=n\theta$，$n\ne0$。在无矢量的背景上 $X=n^2e^{-2u}>0$，降维给出 $V=CXP(X)$，$C=2\pi/n^2$。这也允许 $P$ 含常数。四维 NEC 要求 $P_X\ge0$，因为 $T_{KK}=2P_X(K\cdot\partial\chi)^2$。

在势垒顶 $P+XP_X=0$，且 $V_{uu}=4CX^2(2P_X+XP_{XX})<0$。若 $P_X>0$，线性扰动的主部 $P_X g_4^{\mu\nu}+2P_{XX}\partial^\mu\chi\,\partial^\nu\chi$ 给出沿紧致圆传播的局部速度平方

$$
 c_\theta^2=1+\frac{2XP_{XX}}{P_X}
 =\frac{2(2P_X+XP_{XX})}{P_X}-3<-3.
$$

这是四维两导数方程在类空缠绕背景上的短波梯度失稳。若 $P_X=0$，时间动能退化。即便四维 NEC 通过，这类单场源也无法健康地跨越非退化势垒。该判据针对指定源的局部主部，未计算有限壁中的全局扰动谱，不涉及含额外场或高阶导数的模型。

## 6. 复现和独立检查

运行 python -m experiments.bubble 生成[薄壁轨迹检验](../results/bubble_ring.csv)及[势阱扫描](../results/bubble_wells.csv)，可用 --output 指定目录。运行 python -m unittest validation.test_bubble -v 复核。

数值积分直接解含两个根式的时间拼接方程，同时检验未平方的角向约束和 $\beta_+$ 符号。独立解析解由 $X_R=R^2$ 的线性方程 $\ddot X_R=4\lambda X_R+4hb-2(1-\mu)$ 得到

$$
 R^2=R_0^2+R_0\ddot R(0)S_\lambda^2,\qquad
 S_\lambda=
 \begin{cases}
 \sinh(\sqrt{\lambda}\tau)/\sqrt{\lambda}&\lambda>0,\\
 \tau&\lambda=0,\\
 \sin(\sqrt{-\lambda}\tau)/\sqrt{-\lambda}&\lambda<0 .
 \end{cases}
$$

DOP853 积分到半径减半或加倍，临界静止例只积分 $\tau=R_0$。301 个采样点下，17 个算例分类均一致，最大角向相对残差约 $6.38\times10^{-11}$，最大 $|\delta R^2|/R_0^2$ 约 $4.37\times10^{-10}$。持续扩张来自解析判据。测试另用 $\mu=0$ 的精确加倍时间 $\operatorname{arcosh}(2)/\sqrt\lambda$ 检验容差收紧，用直接积分复核张力，用网格与有限差分复核 NEC 阈值和缠绕源主部。

## 参考文献和推导范围

- [Mann 与 Oh，Gravitationally Collapsing Shells in (2+1) Dimensions，式 (2.8)–(2.13)](https://arxiv.org/pdf/gr-qc/0609094#page=4) 给出圆环拼接条件。本文取恒张力状态方程，恢复 $\kappa$。
- [Grimm，The N=1 effective action of F-theory compactifications，附录 B](https://arxiv.org/pdf/1008.4133#page=50) 可核对四维到三维的圆约化及爱因斯坦标架。四次势是本文另外指定的模型输入。
- [Babichev、Mukhanov 与 Vikman，k-Essence, superluminal propagation, causality and emergent geometry，式 (2.4)–(2.5)](https://arxiv.org/pdf/0708.0561#page=4) 给出非标准动能的主部与双曲性判据。这里使用 $(-+++)$ 和无 $1/2$ 的 $X$，单场缠绕障碍及参数交集界由上文推导。
