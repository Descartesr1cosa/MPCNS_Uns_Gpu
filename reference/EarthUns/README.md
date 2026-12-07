# EarthUns：单流体地球全球 MHD 开发基线

2026-12-06：三层加密后 98.73 s 的负压缺陷已修复；59,007 单元算例稳定续算到 180 s，连续/中途重启检查点逐字节一致，云端 11/11 回归通过。修复和验证范围见 [内部非共形 CT 记录](../docs/EarthNonconformalCT.md)。代码、测试和说明以本地仓库为维护与提交来源，云端作为调试部署副本。

采用固定偶极背景场、恒定太阳风和球形挖空内边界，可在现有立方球壳及非共形网格上推进单流体理想 MHD。**全球稳态和磁层顶位置网格收敛仍未通过。** 初态、内边界、质量扩散分账和磁拓扑检查见 [EarthStructure.md](../docs/EarthStructure.md)，前一阶段见 [正性修复记录](../docs/EarthPositivity.md)、[初始开发记录](../docs/EarthDevelopment.md)、[历史网格检查](../docs/EarthConvergence.md)。尚无磁层—电离层双向耦合。

## 1. 实现范围

- 独立 `earth_core` / `EarthUns`，复用 `uns` 的几何、通信、分区和 VTK，以及公共程序入口；不改变 Mercury/Mars/Lunar 的物理路径。
- 密度、三分量动量、分裂能量的有限体积通量；磁场采用面磁通与边电场 CT。
- 包含完整的磁应力、磁能通量和快磁声波速。默认空间一阶 LLF/Rusanov；可选受限 MUSCL、CT 一致性电场及守恒能量通量；时间 SSPRK2。
- 固定、可倾斜的地球偶极场；恒定太阳风；内边界导体条件；外边界按太阳风方向分入流/出流。
- MPI 1/2 rank 验证；正性检查、局部一阶回退与整步拒绝重试；质量及分裂能量的边界收支诊断。
- VTK/PVTU/PVD、带物理单位的单元 CSV、时间诊断 CSV。
- 不依赖 PETSc，也不需要 Hall、化学反应或多离子模型。

HLLD 内核和简单回归已实现，全域 HLLD 的低热压启动探索未通过。新增实验性 hybrid，仅在面两侧 beta 均不低于阈值时启用 HLLD，低 beta 或局部回退面保留 LLF；阈值 1 通过受限回归，未作为默认值。已支持专用检查点、同网格重启和离线局部加密插值续算，见 [EarthRestart.md](../docs/EarthRestart.md)。操作流程与 Mercury 相同，字段语义独立，不能互读旧分支检查点。尚未实现：经充分验证的多维上风 CT、电阻模型、Boris 修正、时间序列太阳风、动态 AMR、FAC 映射、电离层电势和热粒子耦合。

预处理器 `mpcns_pre` 单独编译 [io/RefineCheckpoint.cpp](io/RefineCheckpoint.cpp) 为 `earth_checkpoint_transfer` 静态库，用于 Earth 检查点校验和守恒插值；该库只依赖 `uns_refine`、`uns_io` 及其底层库，不链接 `earth_core`、Earth 求解器或 MPI。源码位于 `EarthUns` 是按模型组织文件的选择。Mercury/Mars/Lunar 的检查点继续走通用场插值分支，预处理器不依赖这些模型的求解器库。打包源码时须保留 `EarthUns/io` 及其头文件依赖。

## 2. 方程、状态与单位

网格长度单位为地球半径。内部参考量默认

\[
L_*=6.371\times10^6\ {\rm m},\quad U_*=4\times10^5\ {\rm m/s},\quad
n_*=5\times10^6\ {\rm m^{-3}},\quad \rho_*=m_p n_*.
\]

取 \(p_*=\rho_*U_*^2\)、\(B_*=\sqrt{\mu_0p_*}\)、\(t_*=L_*/U_*\)。默认对应 `p_ref=1.33809754 nPa`、`B_ref=41.006133 nT`、`t_ref=15.9275 s`，内部磁应力公式的 \(\mu_0=1\)。`p` 是单流体总热压；不再另加电子压力源项，避免重复计入。

分裂磁场与能量为

\[
\mathbf B=\mathbf B_0+\mathbf b,\qquad
E_1=\frac{p}{\gamma-1}+\frac{\rho u^2}{2}+\frac{b^2}{2},\qquad
q=\left(\rho,\rho u_x,\rho u_y,\rho u_z,E_1\right).
\]

这里 \(\mathbf B_0\) 固定、无散、无旋；IMF 属于演化场 \(\mathbf b\)，不属于固定背景。`U()[4]` 既不是纯流体能量，也不是包含偶极场能量的总能量，不能与旧分支的五变量重启互换。

对公共单位面法向 \(\mathbf n\)，定义 \(u_n=\mathbf u\cdot\mathbf n\)、\(b_n=\mathbf b\cdot\mathbf n\)、\(B_n=\mathbf B\cdot\mathbf n\)、\(p_m=b^2/2+\mathbf B_0\cdot\mathbf b\)。无源分裂通量为

\[
F_\rho=\rho u_n,
\]
\[
\mathbf F_m=\rho u_n\mathbf u+(p+p_m)\mathbf n-B_n\mathbf b-b_n\mathbf B_0,
\]
\[
F_{E_1}=(E_1+p+p_m)u_n-(\mathbf u\cdot\mathbf b)B_n,
\qquad
\mathbf F_b=u_n\mathbf B-B_n\mathbf u.
\]

背景磁应力在离散前扣除。因此 `b=0,u=0,p=constant` 不因偶极场的大梯度产生伪磁力。能量式可由总能量方程减去 \(\mathbf B_0\) 点乘感应方程得到；剩余梯度收缩项因背景无旋而消失。若以后换成带电流或时变背景，这个无源推导不能直接使用。

左右状态的法向 `b_n` 统一取 CT 面磁通，面背景法向同样取背景磁通；背景切向由解析偶极计算。LLF 耗散速度为 \(\max(|u_n|+c_f)\)，耗散作用于扰动磁场，不作用于固定偶极。

## 3. CT、时间推进和守恒检查

背景矢势 \(\mathbf A_0=\mathbf m\times\mathbf r/r^3\) 沿网格直边用四点 Gauss 积分，再按整数面—边关联取旋度，得到 \(\Phi_0=d_1 A_0\)。初始均匀 IMF 也由矢势取离散旋度。

每个阶段只通过

\[
\dot\Phi=-d_1\mathcal E
\]

更新扰动面磁通。owner 计算边 EMF 并通信，面 owner 更新磁通；SSPRK2 两阶段都使用同一路径。面通量给出电场切向分量；对翘曲面补回中心物理电场的法向分量后，按几何权重形成边积分。否则翘曲边不一定垂直于面积法向，会破坏均匀流。此处是**一阶加权 flux-CT**，不宣称等同于高阶 UCT/HLLD。

可选 `earth_uct=0.5`，以边周围快波速度和面法向磁通相对边平均场的差构造横向耗散，补足 Cartesian 一维极限中算术 flux-CT 丢失的 LLF 磁耗散。均匀流、纯偶极平衡、Alfvén 波以及一维 CT/FV 一致性在 1/2 ranks 上已测试。默认 `0` 保留原方案；`0.5` 是上一轮试验配置，不能据此宣称完整上风 CT 已完成。

当前三层加密验证使用 `earth_ct_scheme=contact`、`earth_ct_energy_flux=true`、`earth_second_order=true` 和 `earth_riemann=hybrid`。contact 模式在规则内部边及物理边界上保留双倍面 Riemann 电场减去单元物理电场的构造；内部非四单元/非四面边自动改用几何加权电场与系数 0.5 的横向 LLF 补偿，不受 `earth_uct` 覆盖。`weighted` 模式仍采用配置的 `earth_uct`。能量通量修正从同一组 CT 边线积分重构面电场，只修改共享面的 Poynting 通量，并计入边界收支；不改变单元能量账本。MUSCL 对原始变量作最小二乘及极值限制，并按局部热能尺度共同限制速度/磁场斜率。最新规则见 [非共形 CT 记录](../docs/EarthNonconformalCT.md)，历史推导见 [EarthPositivity.md](../docs/EarthPositivity.md)。历史默认值保留，新组合需显式开启。

全局时间步为

\[
\Delta t=\min\left(\Delta t_{\max},\;0.9\,CFL\min_c\frac{V_c}{\sum_f a_f A_f}\right).
\]

第二阶段重新检查 CFL；RK 候选检查所有 owned 单元的有限性、密度、压力。MUSCL 候选失败时先对坏单元及共享边邻域执行一阶回退，保持 8 步，并重算共享通量和 CT 电动势；没有新增回退单元时才减半时间步。所有 rank 同步拒绝，超过重试次数报错。`earth_rho_min/earth_p_min` 是拒绝阈值，**不会把状态截到 floor，也不会静默注入质量或能量**。这套机制已通过有限回归，尚无一般网格的正性定理。

`diagnostics.csv` 中：

- `divB_relative` 使用总磁通闭合残差，分母为各面 `|Phi|+|Phi0|` 之和；`divB_abs_nd` 为残差除体积。
- `mass_balance_error`、`E1_balance_error` 扣除了两个 RK 阶段积分的实际物理边界通量，再以初始总量（至少 1）归一化。
- `E1_sync_nd`、`E1_sync_abs_nd` 记录可选磁能同步的净量及累计绝对量；`E1_budget_error` 另扣净同步量。只有同步关闭时，预算闭合才同时意味着原 E1 的边界收支闭合。
- 守恒检查针对**离散质量与分裂能量 E1**，不是背景磁能占主导时的“总能量相对变化很小”。
- `rejected` 为累计拒绝次数，含第二阶段 CFL 与正性检查；不是 floor 次数。
- `first_order_update_fraction` 为累计显式一阶回退的单元步数占比，不包含连续的热能斜率限制。
- `inner_mass_exchange_nd/inner_E1_exchange_nd` 是内表面累计边界通量，负值表示流出计算域。
- `inner_region_*` 是中心 r<7 R_E 单元集合的质量和中心/Riemann 通量分账；`inner_region_balance` 检查实际更新闭合。LLF 下 Riemann 差值即耗散项，HLLD 下不能完全等同于简单黏性。
- `hybrid_hlld_area_fraction` 是最近 RHS 选择 HLLD 的 owned 面面积占比，包含 HLLD 内部可能发生的 HLL 回退。

`earth_ct_energy_sync=true` 会在两个 Euler 子阶段用 `0.5*(|b_CT|²-|b_FV|²)` 修正分裂能量，再做 RK 凸组合。这是**显式的非守恒试验选项，默认关闭**；它不是通用保正证明。在本轮定位试算中，虽然延长了运行，却带来过大的能量修正，未用于主网格验证。不能只看扣掉补能后的预算误差就判定物理能量守恒。

## 4. 坐标、初始条件和边界

采用右手 GSM 风格坐标：`+X` 朝太阳、太阳风速度通常为 `(-400,0,0) km/s`，`+Z` 为北向。零倾角偶极矩朝 `-Z`，所以赤道面偶极磁场朝 `+Z`。倾角为绕 `Y` 方向的静态倾斜参数，不包含按日期计算的真实 GSM/GSE 坐标变换。

网格要求：所有单元为流体；偶极原点挖空；球壳内边界 tag 名为 `inner`。模板内边界节点在 `3.5 R_E`，平面面片位于球内侧，粗网格的面心半径并不恰好等于 3.5。

| 位置 | 处理 |
|---|---|
| 内边界 | 默认反射所有速度分量；可选 field_outflow 只允许指向挖空区域的沿场流出。密度/压力/扰动场外推，边 EMF 为 0，内表面法向磁通保持初值 |
| 外部入流 | 密度、速度、压力和切向扰动场使用太阳风，法向磁场仍由 CT 提供；边界 EMF 使用太阳风速度与背景加 IMF |
| 外部出流 | 零梯度；尚未做特征边界分解 |
| MPI 界面 | 使用 owner 状态与边电场，不作为物理边界 |

这是固定导体内边界，不能用来解释极冠电势、FAC 闭合或焦耳加热。

`earth_initialization=uniform`：全域使用太阳风流体状态与均匀 IMF。`magnetosphere`：在半径 `transition_r ± transition_width/2` 之间，以平滑函数把静止的高密度内部初态过渡到太阳风。内部密度/压力参数只规定初态，**不是运行中持续重置的内边界储库**。这不是自洽磁层平衡，前期演化明显受初态影响。

`earth_initialization=static` 使用全域静止流体初态，密度/压力取 `earth_inner_n_cc/earth_inner_p_nPa`。在 magnetosphere 模式下可设 `earth_initial_density_power=q`，内部密度变为 `n_bg+(n_inner-n_bg)*min(1,r_ref/r)^q`；默认 q=0，测试 q=6、r_ref=3.5 R_E、n_bg=1 cm^-3。它是可控初态，不是物理平衡模型。参考 MagPIE 论文的 350 cm^-3 是内边界内部值，其初始流体域为 1 cm^-3；旧 350 平台不能当作论文初始条件的复现。

可选 `earth_solar_wind_boundary=true` 覆盖上述磁场初值和入流定义：初始扰动矢势为 `A_IMF-s(r) A_dipole`，其中 `s` 从 0 平滑增至 1，默认过渡范围 10–14 R_E。外部总场因此为纯 IMF，ghost 扰动场取 `B_IMF-B0_face`，边 EMF 取 `-u_sw × B_IMF`。几何上检查整个入流边均在过渡区外，否则拒绝输入；不能仅重置面磁通而破坏 CT。矢势屏蔽在过渡区产生初始电流，必须等待其影响消退并做初态敏感性检查，不能把这个电流层当成自然形成的磁层顶。`uniform` 此时只指流体初态均匀。

## 5. 输入与输出

完整可运行模板在 [cases](cases)。主要键：

| 键 | 单位/默认值 |
|---|---|
| `sw_n_cc`, `sw_p_nPa` | `cm^-3`, `nPa`；5、0.007 |
| `sw_u_kms`, `sw_B_nT` | 三分量 `km/s`、`nT`；默认 `[-400,0,0]`、`[0,0,5]` |
| `earth_dipole_eq_nT`, `earth_dipole_tilt_deg` | 1 R_E 赤道场强、倾角；30000、0；场强 0 可关闭偶极做数值测试 |
| `earth_inner_n_cc`, `earth_inner_p_nPa` | 内部**初态**密度/热压；代码默认 100、0.007，论文驱动模板为 350、0.0048 |
| `earth_transition_r`, `earth_transition_width` | `R_E`；8、2 |
| `earth_initial_density_power`, `earth_initial_density_radius`, `earth_initial_background_n_cc` | 默认 0、3.5 R_E、1 cm^-3；径向初始密度参数 |
| `earth_inner_bc` | 默认 reflect；field_outflow 为单向沿场流出敏感性选项 |
| `earth_radius_m`, `earth_velocity_ref_m_s`, `earth_density_ref_m3` | 参考单位，不使用旧分支 `L_ref/U_ref/n_ref` |
| `gamma`, `CFL` | 5/3、0.35；要求 `gamma>1`、`0<CFL<=0.5` |
| `earth_rho_min`, `earth_p_min` | 无量纲拒绝阈值；1e-7、1e-9 |
| `earth_max_retries` | 拒绝后最多进行 12 次重试，含局部降阶和减半 |
| `earth_end_time_s`, `max_Nstep` | 绝对物理秒、本次调用新增步数双上限；代码默认 60、200，模板 60、300；重启后继续累计步号 |
| `earth_sample_interval_s` | 固定物理秒采样间隔；默认 0 关闭，网格 runner 为 60 |
| `earth_wall_limit_s` | 求解墙钟秒上限；默认 0 关闭，每 50 步检查，有检查延迟 |
| `earth_uct` | weighted 模式的横向 CT 耗散系数；默认 0；允许范围 [0,1] |
| `earth_riemann` | 默认 llf；hlld 和 hybrid 为实验选项 |
| `earth_hlld_min_beta` | 默认 1；hybrid 使用的面两侧最小热压/磁压比阈值 |
| `earth_thermal_slope_fraction` | 默认 0.5，允许 (0,1]；联合速度/磁场斜率的热能预算比例 |
| `earth_ct_scheme` | 默认 weighted；contact 保留规则/物理边界处理，内部非四价边自动使用横向 LLF(0.5)，不受 earth_uct 覆盖 |
| `earth_ct_energy_flux` | 默认 false；本轮 true，从 CT 边电动势修正守恒能量面通量 |
| `earth_second_order` | 默认 false；本轮 true，受限 MUSCL 及局部回退 |
| `earth_probe_gid` | 默认 −1 关闭；指定 global cell id 记录压力变化率分项 |
| `earth_solar_wind_boundary` | 默认 false；true 同时启用远场偶极初值屏蔽和总 IMF 入流 |
| `earth_screen_radius`, `earth_screen_width` | R_E；12、4；过渡区须完全位于入流边界内侧 |
| `earth_ct_energy_sync` | 默认 false；非守恒试验选项，开启后必须审查修正账本 |
| `log_every`, `output_every` | 诊断/VTK 间隔；输出间隔 0 仍保存初始和终态 |
| `write_vtk`, `earth_write_csv` | 默认 true |
| `write_fields`, `restart_step` | 默认 true、0；结束时保存检查点，非零 restart_step 按累计步号周期保存 |
| `init_fields` | 默认空；Earth 专用检查点或预处理生成的 fine_fields.unsb |
| `geometry_dir`, `output_dir`, `nproc`, `task` | 公共入口/文件位置；模板 `task: run` |

`max_Time`、`time_order`、`second_order` 等旧分支键不控制 Earth。`init_fields/write_fields/restart_step` 已接入 Earth 专用检查点，不能加载 Mercury 的 U_H/U_Na 字段。不要把旧分支配置直接复制来当 Earth 的完整设置。

输出 `n_cm3,p_nPa,u_km_s,B_nT,b_nT,plasma_beta`。VTK 坐标单位 `R_E`，PVD 时间单位秒；CSV 的 `gid` 是 global cell id，便于跨分区比较。输出失败时先同步错误状态，避免仅写文件的 rank 退出而其他 rank 继续等待。

默认另存 `fields_final.unsb`，包含 U_Earth、扰动面磁通 B、单位/网格校验、物理时间、累计步数及局部回退状态。重启从新分段建立守恒和采样账本。加密支持 2/3 层、常数/受限线性守恒插值及正压检查；后续时间推进仍受现有低热压数值限制，不能将一次插值成功等同于长期稳定。具体命令和失败条件见 [检查点与加密续算说明](../docs/EarthRestart.md)。

开启采样时另写 `steady_history.csv` 和各 rank 的 `axis_rNNNNN.csv`：后者仅记录中心位于 +X 轴的 owned 单元（本轮采用奇数角向网格），包含单元 X 范围、`J_nA_m2`、`Mfast_x` 和 `beta_star`。终止时写 `run_status.txt`，区别 `end_time / step_limit / wall_limit / numerical_failure`；正常达到资源上限并不代表稳态。数值失败时也保存最后有效状态，然后以非零返回码结束。

同时输出 `region_history.csv`，包含全域、内区、日侧、尾部的状态变化、能量分项和实际热能斜率限制程度；区域可重叠。终态单元 CSV 增加 `bx_nT/by_nT/bz_nT/thermal_theta`。`trace_topology.py` 对显式输出的扰动场作独立磁力线连通性诊断，并检查两种插值/步长；这是有空间插值误差的辅助证据。

## 6. 有限资源下复现

在工作目录 `Dev` 中，使用已安装的 CMake/编译器/Python。构建放 `MPCNS_Uns/build`，全部工作数据放仓库外的 `Run`，编译 `-j1`；不要运行旧模板的默认多进程配置。

```powershell
$env:PATH = 'D:\mingw64\bin;' + $env:PATH
$env:TEMP = "$PWD\Run\_tmp"
$env:TMP = $env:TEMP
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
New-Item -ItemType Directory -Force $env:TEMP | Out-Null

cmake -S MPCNS_Uns -B MPCNS_Uns/build -G Ninja `
  -DCMAKE_CXX_COMPILER=D:/mingw64/bin/g++.exe -DCMAKE_BUILD_TYPE=Release `
  -DUNS_BUILD_TESTS=ON -DUNS_ENABLE_PETSC=OFF
if ($LASTEXITCODE) { throw 'configure failed' }
cmake --build MPCNS_Uns/build --target EarthUns test_earth test_earth_restart test_earth_nonconformal_positivity test_io test_refine_spec test_refine_mesh mpcns_pre --parallel 1
if ($LASTEXITCODE) { throw 'build failed' }
ctest --test-dir MPCNS_Uns/build -R '^(test_earth.*|test_io|test_refine_spec|test_refine_mesh)$' -j1 --output-on-failure
if ($LASTEXITCODE) { throw 'tests failed' }

& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/run_smoke.py `
  --work Run/earth_smoke_new --ranks 1
if ($LASTEXITCODE) { throw 'case failed' }
& D:/Python/python.exe -B MPCNS_Uns/EarthUns/tools/analyze_smoke.py Run/earth_smoke_new
if ($LASTEXITCODE) { throw 'analysis failed' }
```

runner 要求工作子目录为空；默认两个工况顺序运行，每个固定 2100 单元、最多 300 步。`--ranks 2 --mpiexec 'C:/Program Files/Microsoft MPI/Bin/mpiexec.exe'` 可做两分区运行。不要同时启动多个 runner。绘图可为分析命令加 `--plots`，使用已有 matplotlib，缓存也写入算例目录；不绘图时仅依赖 Python 标准库。

小规模网格试验使用独立的 `tools/run_convergence.py` 和 `tools/analyze_convergence.py`，最新复现命令见 [EarthStructure.md](../docs/EarthStructure.md)。用 `--method muscl --solar-wind-boundary` 选择守恒组合，再通过 `--density-power 6 --riemann hybrid` 选择最新实验参数；runner 默认 legacy 保留旧基线。最多 648/3000/8232 单元、12000 步、1200 物理秒，每组墙钟默认 60 秒、最多 120 秒，固定时间采样，逐个网格运行。`run_sensitivity.py` 顺序检查初态、内边界和耗散，`analyze_sensitivity.py` 只比较共同物理时刻。诊断版本 3 先逐个筛选压力支持且与激波括区分离的电流峰，再排序；候选仍须独立磁拓扑核对。`test_convergence.py` 和 `test_topology.py` 覆盖误识别场景。拓扑工具使用 NumPy/SciPy；不绘图的其他分析仅用标准库。

原项目用 `UNS_BUILD_MERCURY` 作为整个 MPI 应用集合的开关，因此当前构建 Earth 时保持该选项 ON。旧安装脚本的模型选项尚不包含 Earth；本分支使用上述构建目标和独立 runner。Windows 的历史问题仅记录于 [WindowsRun.md](../docs/WindowsRun.md)，本次未修复那些兼容性问题。
