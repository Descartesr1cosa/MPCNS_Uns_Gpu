# EarthUns 压力正性、耗散改进与三网格复验

> 2026-12-06 的三层加密 98.73 s 负压修复、180 s 续算和新增低 beta 回归见 [EarthNonconformalCT.md](EarthNonconformalCT.md)。初态/内边界敏感性、质量通量分账、磁拓扑核对和计算缓存结果见 [EarthStructure.md](EarthStructure.md)。本页保留 2026-12-05 当时的算法版本与试验结果。

2026-12-05，承接 [上一轮网格检查](EarthConvergence.md)。本轮复现并定位了近内边界的压力耗尽，增加守恒的 CT 能量通量修正、受限 MUSCL 重构和局部一阶回退。原来 69.265 s 失败的 8232 单元工况已推进到 800.346 s，由墙钟上限正常停止；648/3000 单元均到达 1200 s。三组均没有压力正性中止，也没有截断压力或注入能量。

**小测试的耗散明显改善，但全球稳态及磁层顶位置收敛仍未通过。** 修正后处理的一处漏检后，3000/8232 单元在共同 780 s 时可识别瞬时弓激波，约为 14.431/14.952 R_E；局部格宽仍约 1.210/0.889 R_E，不能据此宣称达到了百分之几的定位精度。

## 1. 失效定位

保持上一轮 `earth_uct=0.5`、总 IMF 入流及远场偶极屏蔽条件，关闭能量同步，先复现 n7 失败。最后失效单元为 `gid=6356`，中心约 `(0.794642,0,-3.516946) R_E`，位于内边界附近。新增 `earth_probe_gid` 可输出该单元压力变化率的分项，不改变状态。

由于 `E1 = p/(gamma-1) + rho*u²/2 + b²/2`，有

```text
dp/dt = (gamma-1) [dE1/dt - d(rho*u²/2)/dt - b · db/dt]
```

在 `t=67.553646 s`，该单元的无量纲压力只有 `0.001569631`，记录到以下对无量纲时间的导数：

| 项 | 值 |
|---|---:|
| E1 变化率 | +0.284220507 |
| 动能变化率 | +0.000005729 |
| CT 磁场对应的扰动磁能变化率 | +0.305608556 |
| 面 Riemann 感应通量对应的扰动磁能变化率 | −0.405546447 |
| 使用实际 CT 磁场得到的压力变化率 | −0.014262519 |
| 使用 FV 磁场预测得到的压力变化率 | +0.459840817 |

证据表明此处 CT 更新与 FV 能量通量不匹配，CT 磁能增长消耗了原本很小的热能。仅减小时间步不能消除这个半离散压力下降趋势。定位原始数据在 `TEMP/earth_fix/probe_original/pressure_probe.csv`，失败状态和日志均保留。

## 2. 最终采用的数值改动

### 2.1 用 CT 边电动势修正共享面的 Poynting 通量

新增 `earth_ct_energy_flux=true`。边 owner 计算并通信 CT 电动势后，在每个面上用相同的边线积分作几何加权最小二乘，得到面电场 `E_CT`。原来 Riemann 感应通量确定的面电场记作 `E_FV`，面扰动磁场记作 `b_f`；E1 面通量加上

```text
delta F_E1 = n · [(E_CT - E_FV) × b_f]
```

`b_f` 的法向分量取 CT 面磁通，切向取左右重构状态的平均。最小二乘矩阵及几何系数在固定网格上预计算。内部面两侧使用同一通量、相反符号，物理边界的修正也进入边界收支。因此这是空间通量修改；没有在单元内重置 E1。主试验始终 `earth_ct_energy_sync=false`，绝对补能账本为零。

### 2.2 MUSCL、热能尺度限制与局部回退

- `earth_second_order=true`：对密度、速度、压力、扰动磁场作距离加权最小二乘重构，使用相邻单元极值限制；密度和压力外推还限制在单元均值的 ±50% 内。
- 冷等离子体中分别限制各原始变量还不够。对每个面的速度/扰动磁场增量计算 `rho*(|u·du|+|du|²/2)+|b·db|+|db|²/2`，统一缩小速度及磁场斜率，使这一估计不超过单元热能的一半。密度接触斜率保留。这是已测试的稳健性限制，不是任意曲面网格上的严格保正定理。
- SSPRK2 候选不满足密度/压力要求时，将坏单元及共享边的 CT 依赖单元标记为一阶，保持 8 个已接受步；通信标记后，从原状态重算所有共享面通量和边电动势。没有新降阶单元时才按原机制减半时间步。
- `first_order_update_fraction` 记录累计显式回退单元步数占全部单元步数的比例，**不包含上述连续热能斜率限制**。不能用它声称全域几乎处处保持二阶。

新增 `earth_ct_scheme=contact`，以 `2*加权面 Riemann 电场 - 加权单元物理电场` 构造边电动势，采用 [Gardiner & Stone (2005)](https://arxiv.org/abs/astro-ph/0501557) 的一维一致性思路。Cartesian 一维测试验证了该一致性；本文使用的几何加权曲面扩展没有完整多维 UCT 的理论保证。该模式不使用旧的 `earth_uct` 补偿项。

### 2.3 HLLD 的状态

新增基于 [Miyoshi、Minoshima、Matsumoto 的 CANS+ 原作者说明](https://www.astro.phys.s.chiba-u.ac.jp/cans/doc/riemann.html) 实现的 HLLD 通量内核；包含退化/非正中间态回退到 HLL。通量单测、接触输运及短 Brio–Wu 通过，但全球低热压启动的独立探索仍失败，**最终全球三网格使用 LLF，HLLD 仅保留为实验选项**。简单替换 Riemann 求解器并没有解决此次 CT/FV 耦合问题。

## 3. 小测试与 MPI 核对

先完成回归，再运行三组主网格。C++ 的普通测试和真实全球启动回归均在 1/2 ranks 上通过，共 4 个 CTest 目标；之后补加当前 LLF/MUSCL 组合的 Brio–Wu 小测试，普通 1/2-rank 目标再次通过。

| 测试 | 原配置 | 新组合 | 结果 |
|---|---:|---:|---|
| 32×2×2 接触输运，密度 L1 | 0.3050105 | 0.1325750 | 误差降低 56.5% |
| 32×2×2 小振幅 Alfvén，归一化 L1 | 0.02791762 | 0.002677418 | 相对旧 LLF/UCT 组合降低 90.4% |
| 新组合 Alfvén，16 → 32 格 | 0.009915232 | 0.002677418 | 误差比 0.270；只代表此平滑小测试 |
| LLF/MUSCL Brio–Wu，64×2×2，t=0.03 | — | rho_min=0.124517，p_min=0.0993629 | 75 步；横向波产生，质量/E1 收支、divB 通过 |
| 与主试验相同的 n3/n7 全球启动 | 60 / 90 s | 均达到时限 | 覆盖粗网格回退和原 n7 失效时间 |

另用完整文件工作流顺序运行 n3 到 60 s，按 global owned cell ID 合并单、双分区 CSV，648 个单元的所有字段最大 `|a-b|/max(1,|a|,|b|)` 为 **5.18e-14**。两次显式一阶回退比例均为 `0.0022884673`，说明实际触发回退时也保持了分区一致性。

证据：`TEMP/earth_fix/logs/regression_final.log`、`regression_shock.log`、`partition_comparison.json`；普通测试详细输出另存 `logs/ctest_shock_details.log`。后处理共 7 个合成诊断测试通过。

## 4. 三网格主试验

沿用上一轮太阳风、内边界和网格：`n_sw=5 cm^-3, p_sw=0.007 nPa, u=(-400,0,0) km/s, B=(0,-2.5,5) nT`；内边界节点 3.5 R_E，初始内部密度 350 cm^-3；外部椭球 X 端点 −40/20 R_E、Y/Z 端点 ±25 R_E。没有增加电离层耦合或改变初态来对齐边界。

三组均 `LLF + MUSCL + contact CT + CT能量通量修正`，能量同步关闭。1 rank、顺序运行；每组最多 8232 单元、12000 步、1200 物理秒、120 墙钟秒。墙钟每 50 步检查一次，有少量检查延迟。

| 网格 | 单元 | 实际物理时间/s | 接受步数 | 求解墙钟/s | 停止原因 | 正性/CFL 拒绝次数 |
|---|---:|---:|---:|---:|---|---:|
| n3 | 648 | 1200 | 4308 | 4.72 | 时间上限 | 1 |
| n5 | 3000 | 1200 | 7825 | 40.27 | 时间上限 | 0 |
| n7 | 8232 | 800.346 | 7800 | 120.18 | 墙钟上限 | 0 |

| 诊断 | n3 | n5 | n7 |
|---|---:|---:|---:|
| 最终全域最小压力，无量纲 | 8.3983e-3 | 5.2060e-3 | 3.5548e-3 |
| 最大已记录相对 divB | 4.62e-15 | 7.45e-15 | 1.06e-14 |
| 最大已记录 E1 边界收支相对误差 | 7.78e-16 | 2.30e-15 | 1.22e-14 |
| 累计绝对能量同步 | 0 | 0 | 0 |
| 累计显式一阶回退比例 | 0.01089% | 0 | 0 |

以上压力是终态最小值；诊断 CSV 每 500 步记录，不能把其中的最小值当作每个时间步的全程最小值。每个已接受 RK 状态仍执行正性检查。守恒及无散通过也不等价于热力学解已经正确。

## 5. 稳态和文献位置检查

沿用五个完整 60 s 区间、日侧变化 <1%、全域变化 <2%、位置在 300 s 内变化 <0.2 R_E 的验收条件。n3/n5 窗口结束于 1200 s，n7 结束于 780 s；800.346 s 的末尾不足 60 s 区间不计入稳态。

| 最近五个完整区间的最大日侧相对变化 | n3 | n5 | n7 |
|---|---:|---:|---:|
| 密度 | 1.148% | 1.253% | 7.563% |
| 压力 | 1.428% | 2.054% | 8.237% |
| 速度 | 1.182% | 1.593% | 5.541% |
| 扰动磁场 | 1.626% | 1.730% | 8.127% |

三组都未通过稳态，不能计算有物理依据的稳态 Richardson 阶数或 GCI。共同 **780 s** 的日地轴相邻网格相对 L1 差异如下；这里没有混用不同网格的终止时刻：

| 对比 | 密度 | 压力 | ux | Bz |
|---|---:|---:|---:|---:|
| n3 → n5 | 15.05% | 23.26% | 46.65% | 7.64% |
| n5 → n7 | 13.50% | 14.10% | 23.79% | 3.31% |

### 后处理漏检修复

旧分析器把“显著梯度”定义为整条轴线最大压缩梯度的 15%。内侧高密度初态的非激波梯度因此可以遮掉真实外侧激波。新增独立合成测试：外侧已解析激波不变，仅加入更陡的亚快磁声内侧密度前沿；旧算法错误地丢失弓激波。诊断版本 2 将相对阈值的归一化范围改为**先通过马赫数跨越、压缩比及熵增条件的候选峰**，绝对阈值仍为 `0.05*n_sw/R_E`。未修改压缩比 1.5、熵增 1.2 或上游保持条件，也没有使用文献位置挑选峰。

`analysis_original_threshold.json/md` 保留修正前“未识别弓激波”的结果。修正只影响后处理，不改变任何求解结果。

### 同一时刻的边界比较

本工况质子动压为 `1.338097539 nPa`。独立经验参考：[Shue (1998)](https://faculty.epss.ucla.edu/~ctrussell/russell_bib.html/papers/mpause_extreme/) 磁层顶 `10.994 R_E`，[Jelínek (2012)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2011JA017252) 弓激波 `14.367 R_E`。这是统计经验位置，不是当前固定导体内边界的精确解。

| 共同 780 s 的指标 | n3 | n5 | n7 |
|---|---:|---:|---:|
| 瞬时弓激波识别位置/R_E | 未识别 | 14.431 | 14.952 |
| 与 Jelínek 参考的相对差 | — | +0.45% | +4.07% |
| 弓激波候选附近轴向格宽/R_E | — | 1.210 | 0.889 |
| 候选采样内/外密度比 | — | 2.669 | 2.925 |
| 候选采样内/外熵代理比 | — | 3.616 | 4.233 |
| 上游保持检查 | 未通过 | 通过 | 通过 |
| 原始最大亚快电流峰/R_E | 12.778 | 13.716 | 14.484 |
| beta_star=1 辅助交叉/R_E | 9.229 | 10.845 | 12.086 |
| 磁层顶可靠识别 | 否 | 否 | 否 |

n5/n7 的弓激波仅在该快照通过物理及上游检查。n7 最近 300 s 的弓激波位置极差约 **0.585 R_E**，大于 0.2；n5 最后窗口也没有六个都通过上游检查的位置。n5 在 1200 s 的瞬时弓激波约 14.420 R_E，但不能拿它直接与 n7 的 800 s 终态比较。

磁层顶仍未可靠分离：最大电流峰靠近弓激波下游，n5/n7 没有附近 beta_star 交叉支持；把该峰直接标为磁层顶会混淆磁鞘中的电流结构。内部高密度区仍在演化，10–14 R_E 初始屏蔽电流的影响也未通过敏感性试验排除。小测试的耗散下降不能证明全球磁层顶已经足够锐利。

## 6. 复现与后续开发

历史默认输入保留；本轮方法需要明确开启。`run_convergence.py --method muscl` 会写入新组合；`--method conservative` 是同样 CT/能量通量的一阶方案；`--method legacy` 保留旧算法。主试验实际输入、命令、源码和二进制 SHA256 在 `TEMP/earth_fix/validated_grids/study.json`，不要覆盖原目录。

在 Dev 目录中顺序执行，所有缓存和输出留在 TEMP：

```powershell
$env:PATH = 'D:\mingw64\bin;' + $env:PATH
$env:TEMP = "$PWD\TEMP\earth_fix\tmp"
$env:TMP = $env:TEMP
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:PYTHONIOENCODING = 'utf-8'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
New-Item -ItemType Directory -Force $env:TEMP | Out-Null
& D:/CMake/bin/cmake.exe --build TEMP/mpcns_check/build --target EarthUns test_earth mpcns_pre --parallel 1
if ($LASTEXITCODE) { throw 'build failed' }
& D:/CMake/bin/ctest.exe --test-dir TEMP/mpcns_check/build -R '^test_earth(_startup)?_np[12]$' -j1 --output-on-failure
if ($LASTEXITCODE) { throw 'tests failed' }
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tests/test_convergence.py
if ($LASTEXITCODE) { throw 'diagnostic tests failed' }
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/run_convergence.py `
  --work TEMP/earth_fix/repeat_new --method muscl --solar-wind-boundary --wall-seconds 120
if ($LASTEXITCODE) { throw 'runner failed' }
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/analyze_convergence.py TEMP/earth_fix/repeat_new --plots
if ($LASTEXITCODE) { throw 'analysis failed' }
```

runner 的退出成功表示记录完成，必须再看各算例 `run_status.txt` 和 `analysis.json`，不能把它当成科学验证通过。若手写输入，需设置 `earth_riemann: llf`、`earth_second_order: true`、`earth_ct_scheme: contact`、`earth_ct_energy_flux: true`、`earth_ct_energy_sync: false`；本轮还使用 `earth_solar_wind_boundary: true`。

下一阶段优先级：

1. 在同样的小算例中检查热能斜率限制的实际激活范围、内区熵收支及初始密度/屏蔽半径敏感性，区分启动排空、CT 能量再分配和剩余数值耗散。
2. 给磁层顶增加磁拓扑/电流片分离诊断；不能仅选择最强电流峰或最接近经验模型的峰。
3. 为固定几何缓存磁场重构系数、增加可核对的重启后，再决定是否延长物理时间；本轮没有扩大主网格或追跑更长时间。
4. 用低 beta 曲面局部问题完善 HLLD 与多维 CT 的兼容性，再考虑用它替代全球 LLF。

本轮只修改 EarthUns 及其说明/测试。所有试算、探针、图和编译产物均在 Dev/TEMP；求解最多 2 ranks、主运行均 1 rank，构建单任务，未并行启动多个求解器。没有安装软件、修改工作路径外数据、Git commit 或 push。
