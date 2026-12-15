# 空间降维研究

## 第十一轮 · 物理约束、态转移与永久低维传播

**本轮把“重模式变重”推进成可审计的能隙、态转移和目标传播三个结果。** 在原弦模型中补齐一致经典扇区的纵向约束，并证明辅助 Ramond 重多重态全部圆周模式的增长能隙，含玻色和费米伙伴；另在一个明确的四维目标 Dirac 模型中，得到从有限起始时刻起对全部未来成立的二维传播算子误差界。后一个模型的轻基态由自旋–质量梯度项保护，但其源的引力反作用会增长，因此尚未完成含引力的永久空间维数消失。

[本轮研究记录](research-log/round11.md) · [精确续接检查点](research-log/round11-checkpoint.md) · [联合审计](results/round11-verification.json) · [交叉审阅](validation/round11-review.md)

| 路线 | 已证明的新增结果 | 仍需保留的边界 |
|---|---|---|
| [改进约束](theory/M5-lightcone-constraints.md)与[完整重多重态能隙](theory/M5-ramond-multiplet-gap.md) | 任意满足 level matching 的经典横向解有显式周期纵向补全；辅助 Ramond 重多重态足够晚时的 out 真空正交能量下界为 M/2，包含玻色、费米、零模和全部 UV 尾 | 固定背景、指定周期 spin structure；完整异质弦 BRST、GSO、ghost 和统一目标时间尚未接上 |
| [态转移](theory/M5-state-transfer.md) | 精确玻色/费米 Bogoliubov 系数、全圆周真空权重、零模准备条件和无限乘积尾界 | 指定辅助初态的投影权重；不是任意物体穿越概率，也不是自动冷却机制 |
| [目标 Dirac 通道](theory/M5-null-waveguide.md) | 对 m(u,Y)=Ω(u)Y，Dirac 光前约束自然产生 −Ω 项；在固定正 p 带和守恒光前范数中，二维压缩演化的全部未来误差 ≤6βp_max/[5Ω(u₀)] | 指定质量背景；四维度规仍满秩；标量源应力增长，简单 pp-wave 不能补全其引力反作用 |
| [有限局域观测](theory/M5-local-observables.md) | 紧支撑源/探测器的 CAR 幅度，三大空间维严格为零、二维有严格正下界；固定实验可在 stationary HE9 free endpoint 任意晚重复 | 使用完整局域场与内部零模准备；噪声、非局域自能、弦圈修正和过渡时传播仍需计算 |

![四组独立计算：目标传播误差、非零模真空权重、零模准备、局域响应。各图的物理范围分开标明。](results/round11-overview.svg)

### 本轮的三个关键数值

- **永久传播门槛：** 相容单位下 β=1、p_max=2、Ω(u₀)≥240 时，目标 Dirac 指定轻通道的全部未来误差不超过 1%。这是包含相位的算子范数界。
- **初态不是自动保留：** 非零玻色模早期真空的晚期全真空权重在 γ=1、10、100 时，分别为约 0.998129、0.236804、4.27892×10⁻¹¹。零模必须另行准备，不能套用质量零振子真空。
- **局域端点信号：** 默认有限协议给 A₃=0、A₂≈0.00542613675，二维解析下界约 0.00291376474。它是有符号传递幅度；加入明确的 KK 泄漏和局部势预算后，仍可保持严格信号分离。

证明与计算已分开记录。完整交付通过 **31 项新测试、4 项复用模块回归、20 张表 / 323 行联合审计，以及 21 个产物逐字节重建**；各公式的量子投影、时间切片与范数均明确限定。没有将目标场模型、世界面自由场和弦论端点拼接成已经完成的物理空间降维证明。

```bash
python -m unittest validation.test_lightcone_constraints validation.test_ramond_multiplet_gap validation.test_quench_state_transfer validation.test_local_dimension_probe validation.test_null_waveguide validation.test_worldsheet_quench_bounds -q
python -m experiments.round11 --output reproduced11 --jobs 4
python -m validation.audit_round11 reproduced11 --compare-with results --write-report
```

## 第十轮 · 持续机制、稳定终态与可观测维数

**本轮得到两类有明确适用范围的持续机制。** 自主 Casimir 紧致化有开放捕获区间和永久低能二维定理；采用已发表的闭弦快子凝聚解，并对六个旁观方向作普通紧致化后，可以构造三个大空间方向到两个大空间方向的晚期理论。第二类不预先把被消去的方向卷成小圆，但依赖特定弦真空及渐近终态。

[离线交互页 sustained_dimension.html](results/sustained_dimension.html) · [本轮完整研究记录](research-log/round10.md) · [可恢复核心检查点](research-log/round10-checkpoint.md) · [联合审计](results/round10-verification.json)

| 机制 | 已得到的结论 | 适用边界 |
|---|---|---|
| [自主捕获](theory/M2-sustained-effective-phase.md) + [Casimir 势](theory/M3-casimir-stabilization.md) | 明确场谱的势具有唯一有限零极小与右势垒；从任意有限大半径出发存在开放捕获速度区间；进入紧能量阱后，半径趋稳、未来完备，并永久满足指定探针误差界 | 齐次、两导数、准静态一圈有效理论；圆周仍有非零半径，局域维数仍为 3 |
| [紧致 Kasner 几何](theory/M4-sustained-collapse.md) | 圆半径按 t⁻¹ᐟ³ 永久减小，曲率按 t⁻⁴ 衰减；固定尺度几何趋向平面，热核门槛可明确求出 | 已有 KK 粒子与 Casimir 应力的相对反作用增长，尚非一般量子初态的稳健吸引子 |
| [弦论维数淬灭](theory/M5-string-dimension-quench.md) | 原来非紧致的 Y 方向在晚期世界面理论中退出，反作用维持中心荷；选定普通 T⁶ 后，大空间 3→2，总空间 9→8；逐类证明该紧致终态无快子 | UHE10→HE9 模型；有限时刻仍有重场；没有现实标准模型初态或全局非微扰完成 |
| [目标时空探针](theory/M5-target-space-probe.md) | 用 canonical 费米子的空间 Dirac 平方热核与低能态计数区分两端；内部 KK 未开放时，态数标度从 E³ 变为 E²；另控制有限时间世界面单模及指定圆周核的误差 | 比较两个端点的惯性空间切片；世界面核尚未转换成满足物理弦约束的有限时间目标传播余项 |

维数淬灭机制来自 [Hellerman–Swanson 的精确解](https://arxiv.org/abs/hep-th/0612051)及[稳定 E₈ 终态](https://arxiv.org/abs/0710.1628)，本仓库不宣称发现该原始机制。新的工作是对本项目所需大空间维数的具体选取、普通环面谱的检查、持续弱耦合区域及观测量的推导与复现。

### 稳定紧致化的具体结果

主例使用 100 个无质量实标量、100 个质量为 m 的周期 Majorana 场，以及两种领先引力偏振。调节正真空项后，

$$
mR_*=0.3853747735,\qquad R_b/R_*=1.6062229514.
$$

在 $u=\log(R/R_*),\;\tau=\sqrt N m^2t_E/M_4$ 变量中，

$$
u'=v,\qquad v'=-2hv-\tfrac12U'(u),\qquad
h^2=v^2+U,\qquad (v^2+U)'=-4hv^2\le0.
$$

取初始 $R_i/R_*=100$，数值稳定流形给出约

$$
-621.644966<v_i<-35.041256
$$

的捕获窗。示例 $v_i=-100$ 在约 $\tau=45.2426$ 降到逃逸势垒以下。之后更低能量条件给出永久 $R<1.05R_*$；所记录的严格数值裕量时刻为 $\tau\simeq242.4512$。

对固定探针 $E=m/10$，永久半径界使非零圆周模式永远不可激发。保守解析证明给出动量传播子重模相对修正低于 1%；默认参数的更紧数值上界约为 0.539%。空间热核谱维有远小得多的正修正，但它不能当作所有传播误差共同的大小。每个有限时刻仍严格有 $2<d_s<3$。

这些浮点阈值有独立积分变量、容差及势积分核验，但没有区间轨迹认证。严格部分是势的全局形状、捕获区间的存在性与条件满足后全部未来的蕴含。完整时变量子应力及一般非齐次稳定性尚未闭合。

### 验证与重建

全轮通过 **42 项新模块测试、22 表 / 3,151 行联合审计及 23 个产物逐字节重建**。包括独立连续积分、不同动力学变量、Bessel/Hankel 与 Cauchy ODE 比较、目标时空整数动量和及有理证书。离线页面通过 Node 数据与交互逻辑检查；当前环境的 Chromium 包装器缺少浏览器二进制，因此不声称完成真实浏览器渲染或移动布局验证。

```bash
python -m unittest validation.test_compact_kasner validation.test_casimir_stabilization validation.test_effective_dimension validation.test_radion_capture validation.test_string_quench validation.test_string_target_probe validation.test_worldsheet_quench_bounds -q
python -m experiments.round10 --output reproduced10
python -m validation.audit_round10 reproduced10
node validation/check_sustained_lab_logic.js reproduced10/sustained_dimension.html
# 有完整 Chromium 的机器可运行真实浏览器检查：
python -m validation.check_sustained_lab --results reproduced10 --executable /path/to/chromium
```

第九轮旧未推送对象在本轮恢复环境时已丢失，详见[恢复说明](research-log/round9-recovery.md)。本轮在可核验的第八轮远端基线上重建，没有把旧测试或旧文件计入新成果。

## 第八轮 · 同时形状、实际成像与三个理论缺口

**三条路线继续使用同一个正则轴：得到任意方向的连续能量–厚度界，算出原最小耦合场的径向应力，并把一个特殊静态扇区的数值证据升级为严格无核证明。** 新增[离线交互页 axis_round8.html](results/axis_round8.html)，首次把有限自由云的光传播时间、相机视角和频移接入可视化。

页面默认停在中心穿轴对应的接收事件。左侧是中心 Fermi 同时面上的 55 点自由云，可以拖动旋转；右侧是同一相机事件实际收到的像，各光点来自不同发光时刻。两边使用空间长度和角度正切这两种单位，各自保持等比例坐标。按“释放 → 中心穿轴 → 穿轴后”检查差别；切换“连续物质”“量子应力”“几何证书”查看本轮三条路线的数据。

| 路线 | 第八轮结果 | 成立范围与开放项 |
|---|---|---|
| [M2 连续物质](theory/M2-axis-constitutive.md) | 固定总质量模型中，$2\le p<3$ 时有限能量与二阶矩给出全方向 RMS 正厚度下界，无需镜像对称；$0\le p<2$ 的均匀平面虽有有限能量，但任意有限二次束缚仍不能使零厚度成为此变化族的局部极小 | 连续能量与旧有限节点质量缩放明确分开。奇核演化的存在性、因果材料和微观本构仍待建立 |
| [M3 原场径向应力](theory/M3-axis-radial.md) | Green 核的精确共轭加原处方有限项，给出原最小场全径向表达；原场与共形控制共 72 个静止读数和 122 个随体读数；轴心静止能量约 $+0.0020435319$，外端极限约 $-0.00026809145$，全径向有界 | 单位 $\hbar/L_{\rm ext}^4$；欧氏态、固定外端逆核、$\mu L_{\rm ext}=1$、无额外有限曲率平方反项。数值有独立控制，未给全域区间误差证书；自洽反作用仍开放 |
| [M4 静态与辛边界](theory/M4-axis-phase.md) | 常数切片谐波、$j=0$ 指定边界问题的归一化连接矩阵满足 $-22.254<\det\widehat C<-22.253<0$，严格排除非零静态核；慢 Lie 模在明确伙伴类内零辛配对 | 轴光滑、固定源、快径向支和 BF 无对数条件。限定辛命题不等于完整相空间；没有由此证明全部动力学稳定性 |

[光学推导](theory/M4-axis-optics.md)还给出穿轴时的像宽高比：

$$
\frac{\sigma_{\rm minor}}{\sigma_{\rm major}}
=\frac{\sqrt{35/48}}{r_i}a+O(a^3)
=0.9487917376a+O(a^3),\qquad r_i=0.9.
$$

在页面格距 $a=0.001$、相机位置 $\phi=0.05$ 下，中心穿轴的光在相机时刻 $\tau_o\simeq1.70414049$ 到达；像的短轴/长轴约为 $0.000948798$，并非精确零。图像变薄涉及有限云形态、迟滞光线和观察方向，不能用屏幕的两个坐标认定空间维数改变。该观测层仍使用无内力的持续弱发光标记，材料世界线与遮挡尚未接入。

本轮新增 **19 张表、2,624 条记录**。原量子应力的配置变化与独立参考差均小于 $1.9\times10^{-10}$，独立径向守恒残差小于 $9.8\times10^{-10}$；几何证书使用精确有理区间和全阶尾界。这两类证据没有混作同一种数值精度承诺。

**正则轴的三个局域空间方向仍然存在。** 本轮闭合的是几个明确的模型问题；真正持续改变空间维数的机制、完整背景稳定性和半经典自洽性仍未得到。

[第八轮研究检查点](research-log/round8.md) · [续接核验与重建差异](research-log/round8-verification.md) · [联合数据审计](validation/audit_round8.py) · [浏览器检查](validation/check_axis_round8.py)

~~~bash
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s validation -q
python -m validation.axis_phase_proof
python -m validation.audit_round8 results
OPENBLAS_NUM_THREADS=1 python -m experiments.round8 --output reproduced8 --jobs 3
python -m validation.audit_round8 reproduced8
~~~

## 第七轮 · 薄状态有多稳健？

**在同一个正则轴上，保持整个初始样品的线性振动谱相同，仅改变强压缩接触律，最薄主尺度就从约 1.67% 变到 41.65%。** 第六轮的 4.88% 由材料模型和几何共同决定，不能视为几何的普适预测。新增[离线比较页 axis_round7.html](results/axis_round7.html)，可直接下载后打开。

页面左侧固定第六轮的接触律，右侧可切换九种压缩幂；两边各取自己的最薄事件，使用同一比例尺。试选 $p=1.01$ 与 $1.02$，可看到同一 5% 分辨阈值下窗口的出现与消失；再选 $p=8,16$，查看最薄时已经分块的样品。节点来自积分，不是预设的展开动画。[第六轮沿时间播放页](results/axis_lab.html)继续保留。

| 路线 | 第七轮结果 | 成立范围与开放项 |
|---|---|---|
| [M2 接触律](theory/M2-axis-contact.md) | 28 组演化比较九种同初始刚度模型；证明正厚度的 Jensen 能量界，强压缩极限的整体主尺度下极限至少为 $\sqrt{7/32}\approx46.77\%$；另给出发散力但有限势垒的碰撞反例 | 镜像对称、全对接触和局域线性潮汐；硬极限下界不要求每个有限 $p$ 已达到该值。真实强应变本构尚未标定 |
| [M3 原最小耦合场](theory/M3-axis-minimal.md) | 原四维连续谱直接算出轴心完整应力；规定处方下静止能量密度为 $+0.0020435319\,\hbar/L_{\rm ext}^4$，同一下落者为 $+0.010762040\,\hbar/L_{\rm ext}^4$；同算法复现上轮共形场的绝对有限值 | 欧氏态、轴正则、外端 Friedrichs 逆核、$\mu L_{\rm ext}=1$，未另加有限曲率平方反项。原场全径向应力及半经典反作用待求 |
| [M4 特殊几何模](theory/M4-axis-exceptional.md) | 找到三个保持领先源的边界 Lie 模；又构造趋零规范向量的闭式反例，证明领先无源条件不自动保持普通 Friedrichs 闭包 | 普通谱界在原指定域内仍成立。完整渐近相空间、常数谐波的一般分类与全背景稳定性仍待闭合 |

另完成[有限自由云的全时段满秩证明](theory/M4-axis-sync.md)：固定冷初态，对足够小的非零格距，有限 FCC 云在整个 $[0,\pi]$ 内均保持三个非零位置主尺度。近焦点的紧致向最薄事件略晚于中心穿轴：

$$
\lambda_{\min}-\pi/2=0.9176523815a^2+O(a^4),\qquad
s_{Z,\min}=2.204303334a^2+O(a^4).
$$

这里的满秩是解析结论，不是从有限帧外推；证明没有给出显式的正常管格距上限。自由云数值控制不能直接替代有强内力材料的全程误差界。

共同背景、作用量及释放轨道均延续第六轮。正则轴附近仍有三个局域空间方向；本轮推进了形态、量子应力及稳定性边界问题，尚未得到空间维数消失的机制。

[第七轮研究检查点](research-log/round7.md) · [联合数据审计](validation/audit_round7.py)

~~~bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -q
python -m validation.audit_round7
python -m experiments.round7 --output reproduced --jobs 3
python -m validation.audit_round7 reproduced
~~~

## 第六轮 · 同一个正则轴上的物体、量子场与引力扰动

**一个仍连成整块的样品，可以短暂压到初始厚度的约 4.88%，随后回弹。** 三条路线现在共同使用第五轮的正则轴精确解，固定 $\ell=1$。新增的[离线研究页 axis_lab.html](results/axis_lab.html)同时展示材料变形、量子应力和普通扰动的谱界。下载后直接用浏览器打开，无需联网或安装依赖。

先选“弱 · $\omega=0.5$”，依次查看“释放”“中心穿轴”“物体最薄”，再切换正面、侧面。两侧是同一时刻、同一比例尺下的自由粒子与材料节点。材料位置来自实际积分帧，自由对照使用解析式。分辨阈值只改变能分辨几个方向的判断，不改变节点运动。画面显示同时面上的几何位置，尚未模拟光线传到相机的过程。

| 路线 | 第六轮结果 | 条件与尚未完成的部分 |
|---|---|---|
| [M2 材料](theory/M2-axis-material.md) | 弱材料最薄时三轴比例约 $(0.201618,1.418592,0.0488437)$，216 条键中仅断 4 条，55 点仍连为一块；5% 阈值下只分辨两个方向的时长约为 0.017389 | 局域潮汐、全对接触排斥和示例断键模型。三轴对齐样品严格不共面；实际材料参数和自引力尚未加入 |
| [M3 量子](theory/M3-axis-quantum.md) | 发现精确共形乘积，求出新增共形标量的完整一圈应力。指定约定下轴心静止能量密度约 $-0.0009400623\,L_{\rm ext}^{-4}$，同一下落者约 $-0.007605492\,L_{\rm ext}^{-4}$，均有限 | 无质量共形耦合探针、欧氏态、$\mu L_{\rm ext}=1$，未另加有限曲率平方反项。原最小耦合场的完整应力与量子反作用仍待计算 |
| [M4 几何](theory/M4-axis-stability.md) | 全部整数圆周波数下，普通标量型有严格谱界 $\Lambda\ge1$，普通矢量型最低允许值为 $4\sqrt2$ | 轴光滑、指定 Friedrichs 闭包及度量重建无源条件。尚缺特殊切片谐波、一般初值问题及非线性稳定性 |

另完成[有限尺寸自由云的精确同时性检验](theory/M4-axis-finite.md)。无穷小测地偏离在穿轴时有两个方向归零；对有限 FCC 点集，在中心落体者的 Fermi 同时面上，两个归一化残留尺度分别为 $0.982385a+O(a^2)$ 与 $3.04811a^2+O(a^3)$。在材料格距 $a=10^{-5}L_{\rm ext}$ 下，它们远小于材料组的百分比厚度。这项自由对照不构成有限固体全程近似误差的严格上界。

**本轮确定的是指定模型中的聚焦、变形和扰动性质。正则轴附近仍有三个局域空间方向，尚未得到一片三维空间持续转化为二维的机制。**

[第六轮研究检查点](research-log/round6.md) · [完整数据审计](validation/audit_round6.py) · [浏览器检查](validation/check_axis_lab.py)

~~~bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -q
python -m validation.axis_stability_proof
python -m validation.audit_round6
python -m experiments.round6 --output reproduced --jobs 4
python -m validation.audit_round6 reproduced
~~~

## 第五轮 · 圆周缩到零，空间还剩几个方向？

[穿轴实验](results/axis.html) · [晶格断裂对照](results/orientation.html) · [第五轮检查点](research-log/round5.md) · [数据审计](validation/audit_round5.py)

下载上面两个 HTML 文件，分别用浏览器打开。穿轴实验里，青色粒子沿半径落向轴心，橙色粒子带有圆周速度。右侧跟踪青色粒子周围的一小团自由粒子。把分辨阈值设为 5%，依次点击色带的“面”“线”“面”，比较下列三个读数。

| 量 | 通过轴心前后的变化 | 含义 |
|---|---|---|
| 可分辨的主轴数 | 3 → 2 → 1 → 2 → 3 | 有多厚能被测到。将阈值降至 1%，两段“面”的时长各缩短约五倍 |
| 位置映射的精确秩 | 3 → 1 → 3 | 初始相对速度为零的无穷小粒子球有两个方向同时聚焦，粒子随后穿过彼此 |
| 局域空间维数 | 始终为 3 | 换到轴心处光滑的坐标，三个空间方向都存在 |

[正则轴解](theory/M4-axis.md)的圆轨道在轴上确实缩成一个点。轴从初始时刻就存在。在固定圆对称、光滑时空和无轴初态的条件下，[依赖域论证](theory/M4-persistence.md)排除了轴在初值决定的区域内凭空出现。另给出了不需要圆对称的自由粒子聚焦时长界。尚未得到能把一片三维空间持续转化为二维的动力学机制。

| 研究方向 | 第五轮结果 |
|---|---|
| [M2 材料](theory/M2-orientation.md) | 205 次计算。两份仅相差 0.004° 的 55 点晶格，因两条连接键的存亡，末帧最大块分别有 13 和 37 点。另证明了一类带初始误差的晶格在有限时间内精确共面的概率为零 |
| [M3 量子](theory/M3-window.md) | 缩小方位探测窗时，两种选态的梯度差在初始切片按对数增大。另对无固定点的周期圆推导出紧致化应力差的符号和下界。正则轴不满足该拓扑条件 |
| [M4 几何](theory/M4-critical.md) | 一族解的曲率不变量一致有界，但指定落体者的潮汐迹量级随半径反差按六次方增长。[第四轮主模型的耦合谱](theory/M4-polar.md)还显示，通过外部真空检验并不足以保证过渡层稳定 |

~~~bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -q
python -m validation.polar_proof
python -m validation.audit_round5
python -m experiments.round5 --output reproduced --jobs 4
python -m validation.audit_round5 reproduced
~~~

## 第四轮 · 共用一个几何背景

**当自由粒子恰好排成一个面，受内力约束的物体会怎样？** 在同一条下落轨迹上，把 55 个初始位置分别当作自由粒子和有短程排斥、可断键的晶格。自由粒子发生径向交叉时，中等刚度晶格仍有初始径向尺寸的 **74.8%**。继续落到紧致圆半径为外部 5% 的位置，晶格断开 144 条键，分为五块。

![两个样品同尺度对照。中列侧视显示自由组交叉时晶格仍有宽度，末列斜视显示五个连通块。](results/fracture.svg)

下载 [fracture.html](results/fracture.html) 用浏览器离线打开。选“自由交叉”和“看交叉”检查径向尺寸，再选“末帧”和“看分层”检查断键。拖动任一幅图可同步旋转。三种材料各与自由组共享 52 个时刻，按采样帧播放，固有时间间隔不均匀。

[研究检查点](research-log/round4.md) · [逐帧数据](results/falling_normal_history.csv) · [断键时刻](results/falling_normal_bonds.csv) · [量子模式](results/modes_radial.csv) · [联合审计](validation/audit_round4.py)

| 研究方向 | 本轮结果 | 适用范围 |
|---|---|---|
| [M2 材料](theory/M2-falling-material.md) | 晶格与潮汐主轴对齐、镜像对称且所有节点对保留发散接触排斥时，三轴二阶矩始终满秩。将初始晶格转过 22.5°，末帧最大块从 13 点变为 37 点 | 局域线性潮汐，示例材料参数。旋转组用数值检验 |
| [M3 量子探针](theory/M3-wall.md) | 每个紧致波数的径向谱底相同。在指定小半径面，第一非零模与零模的归一化强度相差约 820 个数量级 | 零裸质量、径向参数为 1、外圆半径为 1/8。另有方位平均后两种选态的解析差界 |
| [M4 几何和物质源](theory/M4-normal.md) | 两个标量场支撑约 22.20 倍半径反差。外区两个普通零模标量通道和[任意圆周波数的矢量型通道](theory/M4-vector.md)均通过谱下界检验 | 仍缺非零圆周波数的标量型耦合谱、量子反作用和成核机制 |

**能把一个空间方向缩到零吗？** 在[另一族解](theory/M4-family.md)中，外部和核心的半径比可以任意大，代价是核心曲率无界。不同成员的作用量不同。这两组直线模型的每个有限参数解都预先有一个紧致圆，始终保留三个局部空间方向。自由粒子交叉、材料断裂和低能模式受抑分别描述不同的物理现象。

~~~bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -q
python -m validation.audit_round4
python -m experiments.round4 --output reproduced
python -m validation.audit_round4 reproduced
~~~

## 第三轮 · 自由粒子的径向交叉

**一团自由粒子真的能在一瞬间变成一个面吗？** 在第三轮的扩张厚壁几何中，无穷小粒子球的三个方向有一个先聚焦到零。这时紧致方向还保留原长的 **70.8%**。先归零的是径向间距，随后粒子穿过彼此，左右位置互换。空间本身始终有三个局部方向。

![自由粒子球的等比例双视图](results/fall.svg)

下载 [fall.html](results/fall.html) 后用浏览器打开。可旋转、拖时间或选择“径向交叉”。所有位置来自[测地偏离计算](theory/M4-fall.md)，播放器按中心固有时间插值。三个起点各有 101 帧和一个单独定位的交叉事件。

### 第三轮的三项检验

| 检验 | 结果 | 目前的边界 |
|---|---|---|
| [M2 物体会保持完整吗？](theory/M2-material.md) | 同一脉冲下，三种晶格分别断 164、44、0 条键。最硬的一组几乎保持球形 | 局域小样品，参数未经材料标定。[另看有初速的自由粒子](theory/M2-warm.md) |
| [M3 能否忽略第三方向的量子激发？](theory/M3.md) | 固定横向动量下的激发能可以趋零，积分所有横向动量后的每面积能量却发散 | 自由标量场、外部指定的均匀收缩，未反馈给几何 |
| [M4 小半径区域能持续扩大吗？](theory/M4-thick.md) | 在负真空能外部，构造出反差超过 20 倍的连续厚壁解，四维零能量条件有整数证书 | 预先存在紧致圆。[简单四维源](theory/M4-bubble.md)有稳定性障碍，未建立成核机制 |

[第三轮检查点及复现方法](research-log/M2-M3-M4.md) · [外区剖面](results/thick_exterior.csv) · [自由落体数据](results/thick_fall.csv) · [交叉事件](results/thick_focus.csv)

这些模型各自检验一个物理环节。第三轮只有自由落体探针直接接入了厚壁几何。材料和量子结果不能直接移植到厚壁内。研究尚未得到三维空间彻底变成二维的机制。

~~~bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -q
python -m validation.thick_proof
python -m validation.audit_round3
python -m experiments.round3 --output reproduced
python -m validation.audit_round3 reproduced
~~~

## 第二轮 · 真空引力波中的冷粒子云

**圆周缩小后，粒子云会变成一张薄片吗？** 我们把预先周期化的一个空间方向放入真空圆柱引力波解，计算 512 个自由粒子的测地线。脉冲聚焦时，云团的圆周方向尺度约为横向尺度的 **0.427%**。随后厚度回升，横向分布没有同步复原。全程保留三个局部空间维度。

![三时刻同尺度投影，颜色跟踪粒子初始分层](results/cloud.svg)

[联合实验及测量定义](research-log/M2-M4.md) · [逐粒子坐标](results/pulse_cloud_points.csv) · [按时间查看](results/pulse_cloud.csv)

## 已验证的模型与适用范围

| 路线 | 研究结果 | 核心限制 |
|---|---|---|
| [M1 单粒子](theory/M1.md) | 从守恒量求穿透和反射阈值 | 外部给定的平移界面 |
| [M2 多粒子](theory/M2.md) | 圆周动量可以转移，整团同时进入仍有上界 | 瞬时相互作用用于比较，不是协变材料模型 |
| [M4 平面几何](theory/M4.md) | 完整正则光线上的平均零能量条件限制横截面变化 | 两个空间对称方向，横截面全程正则 |
| [M4 静态精确解](theory/M4-Melvin.md) | Melvin 外支存在小圆周区域，有限能量有质量粒子的可达范围有限 | 静态轴对称磁场 |
| [M4 动态精确解](theory/M4-pulse.md) | 圆周可以暂时大幅缩小，有界半径比上的反差长期消失 | 有限能量、极化圆柱真空波 |

这些实验没有建立维度消失的机制。联合实验用无碰撞试验粒子，未引入物质对几何的反作用。M2 相互作用实验与 M4 真空实验分别计算。

### 复现 M2 与 M4

在仓库根目录安装依赖并运行。仅检查已提交结果可省略最后两行。

~~~bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -v
python -m validation.audit_followup
python -m experiments.followup --output reproduced
python -m validation.audit_followup reproduced
~~~

## M1 单粒子动力学

**一个正在缩小的空间方向，能让粒子进入小半径区吗？** 在给定的模型里，答案取决于粒子沿该方向的运动和界面的速度。相同粒子遇到静止界面会反射，遇到足够快的迎面界面却能穿透。

本项目最终希望用可复现的物理模型解释三维物质的降维图景。M1 先研究一个更窄、能解析检验的问题。我们指定一个始终存在的圆形空间方向，改变它的周长，求经典自由粒子的运动。所有半径均为正。**这里没有模拟维度消失、原子解体或三维物体在平面上展开。**

[数学推导](theory/M1.md) · [实验记录与下一步](research-log/M1.md) · [原始参数扫描](results/scan.csv) · [求解器](solver/) · [验证代码](validation/)

![左图为三个速度下粒子相对界面的位置，右图为反射和穿透的解析分界及数值样本](results/phase.svg)

图 A 纵坐标是粒子相对界面中心的位置。橙线先越过中心，再掉头返回。**越过中心并不足以证明穿透。** 图 B 中蓝点为穿透，橙叉为返回，黑线为从守恒量推导的速度阈值。负速度表示小半径一侧向左扩张。

## 读懂第一个实验

取光速和粒子质量为 1。让一个空间方向首尾相接形成圆，圆半径从左侧约 1 过渡到右侧 0.05。粒子从左侧 $x=-8$ 出发，$p_x=1$、$p_y=0$，圆周方向的共轭动量 $J=0.10$。除了界面速度，其他条件完全相同。

| 界面速度 $v/c$ | 结果 | 可复核的量 |
|---:|---|---|
| 0 | 反射 | 转向半径 0.099504 |
| −0.45 | 反射 | 转向半径 0.054439 |
| 约 −0.508133，取解析阈值 | 临界 | 粒子相对界面的速度渐近趋于零 |
| −0.60 | 穿透 | 右侧远处实验室速度约 −0.190175，界面向左移动得更快 |

沿圆周的局域动量大小为 $|J|/R$。半径越小，保持同一 $J$ 需要的能量越高。静止界面下粒子能量守恒，移动界面则可与粒子交换能量。匀速平面的守恒组合为 $E-vp_x$。这里的速度阈值依赖初态和目标半径。

为检验几何形状的影响，我们还计算了一个在平面上扩张的圆盘。初始平面动量为零时，扩张速度 $0.6c$ 对应 $|J|$ 临界值约 0.03757346。$J=0.0375$ 时粒子进入核心，$J=0.0376$ 时在核心外转向。斜入射要另算，见[圆盘数据](results/disk.csv)。

## 验证到什么程度

| 检验 | 本轮结果 |
|---|---|
| [平移界面参数扫描](results/scan.csv) | 285 组中 109 组穿透、176 组反射，全部匹配解析分类 |
| [同一临界邻域](results/critical_long.csv) | 延长积分后两组穿透、两组反射，精确阈值由解析式处理 |
| [固有时测地线与坐标时间哈密顿方程](results/affine.csv) | 6 条轨迹各对比 201 个时刻，最大绝对分量差小于 4.74 × 10⁻¹⁰ |
| [均匀缩小](results/uniform.csv) | 平面动量不变，能量变化符合显式时间依赖给出的功 |
| [背景的能量条件](results/null.csv) | 解析上违反平均零能量条件，两种积分写法数值吻合 |

**主要物理限制**　在固定平直底度量、单一圆纤维和经典爱因斯坦方程的假设下，完整的平移剖面需要违反平均零能量条件的源。[第 5 节](theory/M1.md) 给出证明。这限制了用常规物质自洽地产生该界面的可能性。当前结果是外部指定几何下的试验粒子预测，不能据此推断现实宇宙可以发生这样的过程。

## 复现 M1

Python 3.10 或更高版本，在仓库根目录执行。建议先在独立的虚拟环境中安装依赖。计算使用 CPU，无需图形窗口。

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -v
python -m experiments.run --output reproduced
python -m validation.audit reproduced
```

第三步生成 M1 的 CSV 表和 SVG 图。省略输出参数将重建仓库中的 results 目录内的同名文件。仅检查已提交数据可执行 `python -m validation.audit`。运行时长依硬件而异，临界样本耗时最长。

最小单例可以在 Python 中运行。

```python
from solver.dynamics import Initial
from solver.geometry import Plane
from solver.scattering import predict, observe

particle = Initial(x=-8, px=1, j=0.1)
for speed in (0.0, -0.45, -0.60):
    wall = Plane(v=speed, r=0.05)
    theory = predict(wall, particle)
    measured, trajectory = observe(wall, particle)
    print(speed, theory.critical_v, theory.outcome, measured)
```

无相互作用极限和加入粒子间相互作用后的对照见 [M2](theory/M2.md)。三个方向的最新研究边界及恢复入口见[第六轮检查点](research-log/round6.md)。
