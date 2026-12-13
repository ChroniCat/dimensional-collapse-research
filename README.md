# 空间降维研究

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

## 本地复现

Python 3.10 或更高版本，在仓库根目录执行。建议先在独立的虚拟环境中安装依赖。计算使用 CPU，无需图形窗口。

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s validation -v
python -m experiments.run --output reproduced
python -m validation.audit reproduced
```

第三步生成全部 CSV 表和 SVG 图。省略输出参数将重建仓库中的 results 目录内的同名文件。仅检查已提交数据可执行 `python -m validation.audit`。运行时长依硬件而异，临界样本耗时最长。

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

无相互作用极限和加入粒子间相互作用后的对照见 [M2](theory/M2.md)。当前研究边界及下一次可直接复现的起点见[联合检查点](research-log/M2-M4.md)。
