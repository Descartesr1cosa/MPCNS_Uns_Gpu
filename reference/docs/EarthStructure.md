# EarthUns 磁层顶识别、初态与稳态收敛诊断

2026-12-05，承接 [正性修复记录](EarthPositivity.md)。本轮将识别算法、初始条件、内边界、数值输运和计算成本分别检查。**压力正性通过不等于磁层顶已经解析；目前也没有获得不依赖初态的全球稳态。** 新增的径向初态和混合通量保留为明确选择的开发选项，不替换历史默认值。

## 1. 已定位的原因

1. 原磁层顶算法先取最大亚快磁声电流峰，再检查其压力支持。更强的弓激波下游电流会遮掉内侧独立的候选峰；这是后处理问题。
2. 原高密度初态把 350 cm^-3 的平台延伸到约 7 R_E，形成很大的冷等离子体质量负担。参考论文中的 350 cm^-3 实际规定在内边界内部，不是整个内磁层的初始密度。
3. 低 beta 区 LLF 的质量耗散仍然显著。新增离散质量通量分账直接证实：648 单元、600 s 时，MUSCL 基线内区质量损失约七成来自 Riemann 耗散项。
4. 内边界反射并非目前内区排空缓慢的唯一或主要解释；开放沿场流出后，受限试验的变化较小。单纯放松热能斜率限制也没有显著加快稳态。
5. 低密度初态提高 Alfvén 速度，缩小显式 CFL 时间步。物理上较轻的初态，反而需要更多计算才能推进相同物理时间；不能把墙钟停止当作物理收敛失败。

## 2. 初始条件与论文设置的差异

[Paul 等 (2023)，MagPIE §2.2–2.3](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JA031718) 使用 1 cm^-3 的静止初始等离子体，由太阳风入流建立磁层；350 cm^-3 和 0.0048 nPa 是内边界内部的规定值。其北向 IMF 预运行超过一小时，再改变 IMF。先前 Earth 的 350 cm^-3 流体平台是开发初态，不能算作该论文初始条件的复现。

本轮保留原配置作对照，并增加：

- `earth_initialization=static`：全域静止，密度/热压由 `earth_inner_n_cc/earth_inner_p_nPa` 指定；测试使用 1 cm^-3。它只改变流体初态，磁场仍遵循所选矢势/屏蔽设置。
- `earth_initial_density_power=q`：在 magnetosphere 模式内，将原密度平台改为 `n_bg+(n_inner-n_bg)*min(1,r_ref/r)^q`，再按原 7–9 R_E 区间平滑过渡到太阳风。默认 q=0 保留旧平台；本轮 q=6、r_ref=3.5 R_E、n_bg=1 cm^-3。

径向剖面是用于减少人为初始质量负担的数值试验，**不是自洽磁静力平衡或经过验证的等离子体层模型**。没有在演化中重置密度、温度或速度。

在 648 单元网格中，按单元中心 r<7 R_E 定义内区，初始无量纲质量由 100335.36 降至 13624.95，减少 86.4%；3000 单元时减少 86.9%。该区域由整单元组成，是球面的阶梯近似，不是精确球面积分。

648 单元独立因素试验均使用相同太阳风、网格和外边界，单次最多 20 墙钟秒、12000 步、1200 物理秒：

| 试验 | 单独改变的因素 | 实际停止时间/s | 原因 |
|---|---|---:|---|
| baseline | 原密度平台、MUSCL、LLF | 1200 | 时间上限 |
| radial6 | 径向初始密度 | 917.67 | 墙钟上限 |
| low10 | 平台密度降到 10 cm^-3 | 431.50 | 墙钟上限 |
| static1 | 1 cm^-3 静止流体初态 | 151.35 | 墙钟上限 |
| screen10 | 屏蔽中心从 12 移至 10 R_E | 12.61 | 正性重试耗尽 |
| screen14 | 屏蔽中心移至 14 R_E | 1200 | 时间上限 |
| field_outflow | 内边界允许单向沿场流出 | 1200 | 时间上限 |
| thermal1 | 热能斜率限制系数 0.5 → 1 | 1200 | 时间上限 |
| first_order | 关闭 MUSCL | 1200 | 时间上限 |

低密度试验达到资源上限的物理时间较短，不能用不同终止时刻的状态作优劣排序。分析器只在共同存在的固定物理时刻比较。把屏蔽层向内移动引发的失败已保留，没有通过移动屏蔽半径来“匹配”经验磁层顶。

## 3. 内边界与质量输运分账

新增实验性 `earth_inner_bc=field_outflow`：内表面的速度只保留沿总磁场、指向挖空区域的分量；不允许从内部注入质量。由于速度平行磁场，E=0 与原内表面锚定的 CT 磁通兼容。密度、热压和扰动磁场由内部流体状态取值，不规定额外储库。默认仍为 `reflect`。

新增 `inner_mass_exchange_nd/inner_E1_exchange_nd` 记录真实内边界通量。在 648 单元、1200 s 时，field_outflow 累计移走的质量为初始内区质量的约 **2.39%**；reflect/field_outflow 的内区剩余质量分别约 **48.1%/46.1%**。这说明此试验中单纯开放内表面排出，并没有消除缓慢的内区演化；不能据此推断真实电离层边界不重要。

另将 r<7 的有限体积质量收支拆成：

```text
F_mass_central = 0.5*(rho_L*u_L + rho_R*u_R) · n
F_mass_Riemann = F_mass_actual - F_mass_central
M_inner(t)-M_inner(0) = integral[-sum(A*n_sign*F_mass_central)] dt
                    + integral[-sum(A*n_sign*F_mass_Riemann)] dt
```

两个 RK 阶段使用与实际更新完全相同的权重，拒绝的试探步不计入账本。在 LLF 中第二项就是 `-a*(rho_R-rho_L)/2` 的贡献；HLLD 中它表示相对中心通量的差，不能全部解释成简单黏性系数。

| 648 单元，共同 600 s | 中心对流导致的内区质量损失/初始量 | Riemann 项导致的损失/初始量 |
|---|---:|---:|
| 一阶 LLF | 0.82% | 78.42% |
| MUSCL + LLF | 11.58% | 26.98% |
| MUSCL + 混合通量 | 11.48% | 27.02% |
| 径向初态 + LLF | 11.06% | 33.55% |
| 径向初态 + 混合通量 | 10.94% | 33.77% |

离散内区质量分账误差约 1e-15。低 beta 内区仍使用 LLF，所以混合通量没有显著减小此处的质量耗散。不同初态的分母不同，不能用表中比例直接比较其绝对排出质量。

这解释了一个重要现象：高扩散可以使某些变量较快变得平滑，却也在排空人为初态。小残差可能来自数值输运，不能单独作为正确稳态的证据。图见 `TEMP/earth_structure/initialization_transport.png`。

## 4. 剩余斜率限制与混合通量

新增 `region_history.csv`，在固定物理时刻输出全域、内区、日侧、尾部的质量、热能、扰动磁能、动能、熵代理及真实热能斜率衰减。`thermal_theta_mean` 为体积加权均值，`theta_below_half_volume_fraction` 为斜率缩至一半以下的体积分数；它们补充原先只统计显式降阶的诊断。熵代理 `sum(V*rho*log(p/rho^gamma))` 尚无对应区域熵通量分账，不能当作纯数值熵产生率。

3000 单元、600 s 时，把限制系数从 0.5 放宽至 1，日侧 theta 均值由 0.878 提高到 0.948，强限制体积分数由 14.5% 降到 4.8%。但该时刻最大日侧变量变化由约 4.32%/60 s 变为 4.84%/60 s，并未改善稳态。因此主试验继续使用 0.5。

新增 `earth_riemann=hybrid`：在面两侧的总场热压比均满足 `beta=2p/|B|² >= earth_hlld_min_beta` 时使用 HLLD，其余面保留 LLF；显式局部回退涉及的面强制使用 LLF。共享面只选择一次相同通量，CT 能量修正和边界收支仍适用。

阈值 0.1 的独立探索在约 30.6 s 的远上游低热压区失败，已保留记录。最终阈值取 **1**，即仅在热压不低于磁压时启用 HLLD，原平台和径向初态的 648 单元试算均到达 600 s；1/2-rank 启动回归也通过。`hybrid_hlld_area_fraction` 记录最近 RHS 中选择 HLLD 的 owned 面面积比例；HLLD 内核仍可能因退化中间态退回 HLL。该模式是开发选项，不是一般非结构网格上的保正证明。

## 5. 磁层顶识别与独立磁拓扑检查

诊断版本 3 改为对每个亚快磁声电流峰先检查：

1. 附近有 beta_star=1 的压力支持；
2. 电流峰的三点括区与弓激波梯度峰括区完全分开；
3. 在合格峰中排序，并保留近等强多峰的歧义。

这样更强的磁鞘电流不再遮掉较弱的内部电流峰。没有使用经验磁层顶位置来指定搜索窗口。合成测试覆盖更强的弓激波下游电流、只有弓激波电流而无磁层顶、稠密内区前沿、污染上游等情况。

新增 `trace_topology.py`：从同一终态的 owned 单元扰动磁场 b 插值，并在每个追踪位置加入解析偶极；从日地轴种子向磁场两向追踪，区分两端回到内球、单端回到内球、两端离开计算域及未确定。比较 8/16 邻点和 0.12/0.06 R_E 两种步长，保留闭合边界括区。纯解析偶极、均匀 IMF、磁零点及非连续闭合区测试通过。

该插值不是严格无散重构，实际多面体内外边界又以名义球/椭球停止面近似，**其结果只能作为独立支持或不一致证据，不能替代网格收敛的磁拓扑真值**。代码拒绝直接从旧的总场单元平均值减去解析偶极来伪造 b；新 CSV 明确输出 bx/by/bz。

例如，在 3000 单元原平台 LLF、600 s 的同一快照中，新剖面算法给出约 **10.759 R_E** 的磁层顶候选，但两种磁力线追踪的闭合边界括区为 **12.25–12.50 / 12.50–12.75 R_E**。所以“电流峰恢复识别”本身不能宣布可靠磁层顶。此差异大于种子间隔，需要同时考虑过渡层扩散、初态记忆、网格与插值误差。

文献中的电流峰/密度梯度定位方法见 [Mejnertsen 等 (2018)，§2.3](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2017JA024690)。该论文采用长时间预运行和不同内边界；本任务的小网格短算例不能直接当成它的复现。

## 6. 固定几何缓存与一致性

缓存面磁通到单元磁场的线性重构权重、固定偶极边场；在 U 和面磁通未改变时复用已同步的状态，所有 Euler 更新、RK 组合、同步能量修正、回退和重新初始化均显式失效缓存。没有改变 CFL、时间推进顺序或守恒方程。

对同一 8232 单元径向/混合通量工况顺序比较 500 步：优化前 19.734 墙钟秒，优化后 15.675 秒，实测约 **1.26 倍**；所有单元 CSV 字段的最大 `|a-b|/max(1,|a|,|b|)` 为 **4.86e-13**。这是本机一次配对测量，不是跨硬件性能保证。回归还直接比较了缓存与公共未缓存重构结果，并检查重新初始化后不存在陈旧状态。

## 7. 最终三网格复验与文献位置比较

最终程序使用径向 q=6 初态、MUSCL/contact CT、守恒 CT 能量面通量、beta 阈值 1 的 hybrid、反射内边界。太阳风为 n=5 cm^-3、p=0.007 nPa、u=(-400,0,0) km/s、B=(0,-2.5,5) nT；三组网格采用相同计算域和径向端点网格尺度比，同时细化角向和径向。每组 1 rank，目标 600 物理秒，墙钟限额 90 秒。

| 单元数 | 推进到/s | 步数 | 墙钟/s | 停止原因 | 稳态判据 |
|---:|---:|---:|---:|---|---|
| 648 | 600.000 | 4915 | 8.889 | 物理时间上限 | 未通过 |
| 3000 | 564.516 | 6900 | 90.426 | 墙钟上限 | 未通过 |
| 8232 | 208.255 | 2450 | 91.104 | 墙钟上限 | 未通过 |

三组已接受状态均保持正密度/正压力；诊断采样最小无量纲压力分别为 3.16e-4、1.79e-3、2.01e-3。最大相对 divB 约 1.04e-14，E1 边界收支相对误差小于 8.64e-15，内区质量分账误差小于 3.10e-15。没有开启非守恒能量同步，也没有通过压力/密度地板补值继续演化。这些检查证明的是离散实现和本组运行的有效性，不能证明物理边界已收敛。

三组最后共同采样时刻为 **180 s**。同一太阳风下经验参考为 [Shue 等 (1998)](https://faculty.epss.ucla.edu/~ctrussell/russell_bib.html/papers/mpause_extreme/) 的磁层顶 10.994 R_E、[Jelinek 等 (2012)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2011JA017252) 的弓激波 14.367 R_E。这些是统计模型值，不是本初边值问题的精确解。

| 单元数，180 s | 弓激波候选/R_E | 瞬时物理与上游检查 | 激波处格宽/R_E | 磁层顶剖面筛选 |
|---:|---:|---|---:|---|
| 648 | 12.877 | 未通过，上游第二层单元仍受污染 | 1.858 | 未通过，电流层与激波括区重叠 |
| 3000 | 13.116 | 通过 | 1.119 | 未通过，电流层与激波括区未分离 |
| 8232 | 13.158 | 通过 | 0.797 | 候选 11.118 R_E，三点括区 10.690–12.045 |

中/细网格瞬时弓激波位置只差 0.042 R_E，但分别比经验值小约 8.7%/8.4%，且仍处在启动阶段。这种接近不能用于计算稳态收敛阶或宣称已对上文献。细网格 180 s 的磁层顶候选虽接近经验值，到了 208.255 s 的终态又无法通过剖面筛选，说明识别尚不稳定。

对**各自终态**另做磁力线核对；下表行间时间不同，只用于同一快照内交叉检查，不作网格收敛比较：

| 单元数 | 终态/s | 磁层顶剖面候选/R_E | 两种追踪均给出的最后闭合括区/R_E |
|---:|---:|---:|---:|
| 648 | 600.000 | 无 | 13.00–13.25 |
| 3000 | 564.516 | 10.954 | 11.75–12.00 |
| 8232 | 208.255 | 无 | 11.50–11.75 |

3000 单元剖面候选 10.954 R_E 与经验值非常接近，但其三点电流括区 9.680–11.459 R_E 仍未覆盖闭合边界括区。**不能因为一个峰值“对上”经验公式就判定磁层顶正确。** 当前 JSON 的 `MP_identified` 只表示电流/压力/激波分离的剖面筛选通过，未包含磁拓扑确认。

648 单元在最后五个完整 60 s 间隔内，日侧变量最大相对变化仍达 6.74%，高于 1% 判据；3000 单元截至 540 s 的五间隔最大变化为 16.11%，且未达到 600 s 最短时间要求。8232 单元还没有足够的观察窗口。三组均未建立稳态，初态独立性和稳态网格收敛也未建立。

最终代码通过 4 个 CTest 目标（普通/全球启动，各 1/2 ranks）、9 个边界诊断合成测试和 2 个磁拓扑测试。另对最终径向/hybrid 配置做 648 单元、60 s 的单/双进程独立运行，合并 owned gid 后，所有单元字段最大归一化差异为 1.80e-13。最终二进制和 C++ 源码与主三网格清单哈希一致；运行后只调整了后处理报告标签以明确“剖面筛选”不等于“拓扑确认”。

后续开发优先级由这些结果确定：先解决低 beta 区保正与接触波/Alfvén 波耗散之间的矛盾，再在受控计算预算中比较不同初态到达的共同后期状态；候选峰必须同时经过时间稳定性、网格分辨率和磁拓扑检查。当前没有证据支持用更强耗散、扩大高密度储库或移动屏蔽层来人为获得“稳态”。

## 8. 复现入口与证据

全部求解均串行启动，主试验 1 rank，回归最多 2 ranks；任务相关总进程控制在 6 以内，线程数均为 1。单次主网格不超过 8232 单元、12000 步，最终复验目标 600 物理秒、90 墙钟秒。墙钟每 50 步检查，允许这段检查延迟。未修改工作路径外数据，未安装依赖，未 Git commit 或 push。

在 Dev 目录中设置本地环境后执行；各 runner 要求新的空输出目录：

```powershell
$env:PATH = 'D:\mingw64\bin;' + $env:PATH
$env:TEMP = "$PWD\TEMP\earth_structure\tmp"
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
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tests/test_topology.py
if ($LASTEXITCODE) { throw 'topology tests failed' }
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/run_convergence.py `
  --work TEMP/earth_structure/repeat_new --method muscl --solar-wind-boundary `
  --riemann hybrid --hlld-min-beta 1 --density-power 6 --end-seconds 600 --wall-seconds 90
if ($LASTEXITCODE) { throw 'runner failed' }
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/analyze_convergence.py TEMP/earth_structure/repeat_new --plots
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/trace_topology.py TEMP/earth_structure/repeat_new --panel 5 --plots
```

可用 `run_sensitivity.py --work TEMP/earth_structure/factors_new` 复现 648 单元的独立因素筛查，再用 `analyze_sensitivity.py` 比较固定物理时刻。拓扑工具使用已有 NumPy/SciPy；其余分析在不绘图时只需标准库。本机未创建额外环境或安装软件。

证据目录均在 `TEMP/earth_structure`：

- `coarse_factors`、`medium_factors`：独立因素对照及固定时间分析；失败和资源停止都保留。
- `coarse_ledger`：600 s 内区中心/数值质量通量分账。
- `hybrid_pilot`、`hybrid_beta1`：混合通量阈值探索，前者保留负压失败。
- `improved_grids`：缓存优化前的三网格受限验证；`final_grids`：最终程序复验。
- `cache_benchmark.json`、`cache_benchmark_before/after`：等步数、同状态的一致性及运行时间比较。
- `logs/regression_cache.log`、`logs/ctest_cache_details.log`：最终 C++ 回归，普通和真实全球启动均在 1/2 ranks 上通过。
- `final_grids/analysis.json`、`profiles.png`、`steady.png`、`topology_n*.json/png`：同一物理时刻的剖面、时间变化和各终态磁力线核对。
- `final_partition_np1/np2`、`partition_comparison.json`、`final_audit.json`：最终配置分区一致性及源码/二进制哈希与数值收支复核。

历史默认参数仍保留。新的径向初态、field_outflow 与 hybrid 均需显式选择；其中 field_outflow 只用于本轮边界敏感性检查，最终三网格仍使用反射内边界。当前数据尚不支持把降低初始质量、放开内边界或增加耗散当作已经验证的稳态加速方案。
