# 第十轮可恢复检查点：持续机制

日期：2026-12-15（Asia/Singapore）。本轮已有明确提交授权。

## 已闭合的模型问题

- **稳定紧致化**：明确自由场谱的 Casimir 势有全局唯一有限零极小与唯一右势垒；推导开放捕获速度区间、进入紧能量阱后的全未来收敛、未来完备及永久观测上界。对应 M2/M3 文档。
- **几何塌缩**：compact Kasner 在无限未来缩圆而曲率趋零；给出 NEC 幂律分类及 GH/热核阈值。已有 KK 粒子和 Casimir 项的相对反作用增长，故不把裸真空解当一般物质初态的稳定机制。对应 M4 文档。
- **弦论维数淬灭**：采用已有 UHE10→HE9 解，六旁观方向普通 T6 紧致化使大空间方向 3→2；本轮检查中心荷、固定弱耦合区域、全部半径下的无快子谱、可正规化半径扰动与非零横向激发的代价。对应 M5 及独立审查。

原快子机制属于 Hellerman–Swanson 文献，本仓库不宣称发现它。维数退出是指定理论的渐近终态；没有证明现实宇宙中有限时间的无损降维。

## 本次核心检查点的验证

当前五组新模块共有 32 项 unittest 通过；19 个 CSV、3,065 行通过联合审计。所有 19 表与离线 HTML 在独立目录重建后逐字节一致。

最关键的数值控制不是初态归一化的累计能量差。独立使用 z=h+v，初值由 z=U/(sqrt(v²+U)−v) 得到，避免初始大能量相消。与主积分在所列检查时刻的 u 差小于 7.4e−11、v 差小于 1.8e−10；独立 Friedmann 相对缺陷小于 5.6e−10。原来演化 log(h) 的形式会把极小绝对约束误差保留成晚期相对误差，已被这个更合适的交叉核验替换。

具体捕获轨道：R_i/R*=100，v_i=−100；势垒等式交叉约 τ=45.2426，更紧半径门槛约 τ=241.4512。使用各自事件之后 +1 的时刻记录正裕量。数据是高精度见证，不冒充区间证明。初态已经捕获的情况与逃逸远区低能量的情况分别处理，避免假阴性和假阳性。

HTML 的 Node 数据/控制逻辑检查通过，覆盖 605 个收缩帧、61 个 Kasner 帧和三个面板。实际 Chromium 渲染核验没有完成：当前安装的启动包装器指向不存在的浏览器二进制。可运行的真实浏览器检查脚本仍保留；本检查点不声称视觉或移动布局已经在浏览器验证。

## 恢复命令

```bash
python -m unittest validation.test_compact_kasner validation.test_casimir_stabilization validation.test_effective_dimension validation.test_radion_capture validation.test_string_quench -q
python -m validation.audit_round10 --write-report
python -m experiments.round10 --output reproduced10
python -m validation.audit_round10 reproduced10
node validation/check_sustained_lab_logic.js
```

## 正在继续的下一处缺口

把弦论晚期机制接到真正的目标时空观测，而不是把世界面 M 直接当实验室能量。正在建立 canonical Majorana 的空间 Dirac 平方热核、低能态计数与 retarded 传播比较。初态空间切片应使用 X0，末态使用晚期惯性时间 T；T 在早期度规中是 null，不能在两端混用同一个 T=const 切片。有限 X+ 的目标时空传播误差尚未闭合。

另需继续完整时变量子应力、非齐次稳定性，以及紧致后弦圈与强耦合区域。不要重复正则轴的短暂聚焦来替代这些问题。
