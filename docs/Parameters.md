# 水星 GPU 默认参数与使用说明

## 四阶段依赖

01 输出完整单分区基础网格。02 在该网格上从太阳风初值求解，导出 `fields_final.unsb`。
03 读取 01 的网格和 02 的场，按区域/指标加密并插值，输出细网格和 `fine_fields.unsb`。
04 读取 03 的结果，从场文件保存的时间继续求解；02 与 04 共用物理和数值参数。

默认 02 到 t=25、04 到 t=25.6。安装仅建立目录，不执行任何阶段。
没有 GPU 的多卡通信要求；本版本每次只启动一个进程、使用一张卡，`nproc` 固定为 1。
不要把原 48 分区的某个 part 文件当作完整网格。

## 配置规则

`config.yml` 只支持 CPU 模板所用的平面键值和 `settings: [a.txt, b.txt]`，不支持任意嵌套 YAML。
txt 允许 `int / double / bool / string` 类型前缀，`//` 注释和 `/* ... */` 注释块。
覆盖顺序为 settings 中的文件 → config.yml → 命令行。路径相对配置文件目录解析，`--dry-run` 显示每个参数的来源。

02 的 `physics.txt` 与 `numerics.txt` 被 04 共享。只需对 04 改一个数值参数时可以放在 04 的 run.txt 中覆盖，但原生重启会拒绝与原 bundle 不一致的物理/数值参数。
每次实际运行都保存完整有效参数快照，便于复现。

## 基础网格与加密

| 参数 | 默认值 | 含义 |
|---|---|---|
| cs_ncube | 12 | 6 个 cubed-sphere 面板每边的单元数 |
| cs_nr / cs_nsolid | 32 / 6 | 总径向层数 / 固体层数；流体 26 层 |
| cs_r_in / cs_r_surf | 0.8 / 1.0 | 固体内边界 / 水星表面，单位为水星半径 |
| cs_r_stretch | 1.07 | 流体径向层厚增长率 |
| cs_ell_lo / cs_ell_hi | (-12,-10,-10) / (4,10,10) | 椭球外边界所对应的包围盒 |
| refine_max_level | 3 | 加密级别上限 |
| refine_solid_max_level | 1 | 固体允许的最大级别 |
| refine_spherical_snap | 1 | 保持壳层节点的径向插值几何 |
| refine_budget_cells | 0 | 不限制指标加密预算；正数也不是硬性单元上限 |

基础网格 `6 × 12² × 32 = 27,648` 单元，其中固体 5,184。
默认加密区域为半径 1.0–1.05 的 3 级壳层、1.05–1.15 的 2 级壳层、
1.15–1.4 的 1 级壳层，以及 x=[-4,-1.5]、y,z=[-1.6,1.6] 的 3 级磁尾盒子。
指标 `current 0.5 3` 表示 h|J|/|B| > 0.5 时目标 3 级，
`density 0.3 2` 表示 h|grad rho|/rho > 0.3 时目标 2 级。

这些数值来自此前只读参考的 Mercury3 算例，已修正旧注释中的“0.57M”“固体完全不加密”等描述。
实际细网格数量取决于 02 的解。提高级别上限不会自动提高区域/指标目标级别。
预算只调节流场指标，不缩减手动区域，预处理器仍可能输出超预算网格。显存规划见 [容量记录](MercurySingleGpuCapacityAndStability.md)。

## 物理参数

完整参数保留在模板 `02_MercuryRun/physics.txt`，名称和单位与 CPU 版相同。

| 类别 | 主要默认值 | 解释 |
|---|---|---|
| 无量纲尺度 | L_ref=2.44e6 m，U_ref=4.031e5 m/s，T_ref=1.7407e5 K，n_ref=4e7 m⁻³，B_ref=1e-9 T | 时间单位 L_ref/U_ref≈6.05 s；模拟 t 不是直接以秒计 |
| 气体 | gamma=1.6667；mole_mass1=0.001、mole_mass2=0.023 kg/mol | H⁺ 与 Na⁺ |
| 太阳风 | sw_U=4.03112887e5 m/s，sw_T=1.7407e5 K，sw_n=4e7 m⁻³ | 同时用于远场和默认初值 |
| 速度方向 | sw_cy=0.1240347346，sw_cz=0 | x 分量取向水星的负方向 |
| IMF | (-1.52e-8, 8.4e-9, -8.5e-9) T | sw_Bx / sw_By / sw_Bz |
| Na⁺ 种子 | sw_rho_small=1e-6 | 初始稀薄 Na⁺ 密度相对 H⁺ 的比例 |
| 偶极场 | 中心 (0,0,4.88e5) m，矩 (0,0,-2.83e19) A·m² | 背景场，平滑尺度 dipole_a_m=500 m |
| 行星电阻 | eta_max_mercury=1.25e7 Ω·m，半径过渡 0.84–1.04，宽度 0.02 | 代码按参考尺度转换成无量纲系数 |
| 模型开关 | chemistry=1、lorentz_force=1、is_Hall_Efield=1、is_Ambipolar_Efield=1 | 默认包含化学、洛伦兹力、Hall、双极项 |
| Hall 过渡 | r_min=1.0，r_max=1.012 | 表面附近径向平滑 |
| 边界 | bc_inner=wall，bc_outer=farfield | 内部固体壳层与外部远场 |

其他常量和固体冻结状态在 physics.txt 中逐项列出。修改物理后应重新建立 bundle；
已保存的原生 npz 仅允许在相同网格、相同物理/数值参数下恢复。

## 数值方法

| 参数 | 默认值 | 解释 |
|---|---:|---|
| CFL | 1.0 | 流体稳定性时间步比例；实际 dt 由场和网格决定 |
| time_order | 1 | 前向 Euler + Hall/电阻半隐式感应；GPU 只支持 1 |
| second_order | 0 | 空间一阶；设为 1 开启受限 MUSCL |
| recon_rel_limit | 0.25 | 二阶重构的相对密度/压力限制；0 表示关闭该限制 |
| cuct | 0.5 | 理想电动势的 UCT 项强度 |
| induction_rtol | 1e-4 | 每步 GMRES 相对残差容限，不等于物理稳态残差 |
| induction_max_it | 100 | 最大线性迭代次数；未收敛会报错停止 |
| induction_restart | 20 | GMRES 重启长度；增大时显存也增加 |
| induction_ilu | 0 | GPU 使用 Jacobi；ILU 尚不支持 |

`steady`、`implicit_ideal`、多重网格、`time_order=2` 和多 GPU 暂不支持。不要通过改变这些开关来复用不兼容的检查点。
GPU 保留原双精度和 floor 行为；诊断检查所有场量有限且流体密度/压力为正。GMRES 收敛不代表磁层达到稳态。

## 运行控制和输出

| 参数 | 02 默认 | 04 默认 | 解释 |
|---|---:|---:|---|
| max_Time | 25.0 | 25.6 | 绝对模拟终止时间 |
| max_Nstep | 1000000 | 1000000 | 本次调用最多新增步数 |
| log_every | 1000 | 100 | 诊断间隔，包含显存、GMRES、divB 和平均计算速度 |
| output_step | 0 | 2000 | 中间 ParaView 间隔；0 只保留初始/最终输出 |
| restart_step | 2000 | 500 | 更新 latest.npz；write_fields=1 时同时更新 fields_final.unsb |
| write_vtk | 1 | 1 | 是否导出 ParaView |
| write_fields | 1 | 1 | 是否发布原格式 fields_final.unsb；03 依赖 02 的该文件 |
| write_profile | 1 | 1 | 逐步计时和 GPU 性能 JSON；诊断与最终报告仍独立保留 |
| device | 0 | 0 | CUDA 设备序号，每次一张卡 |

日志/检查点间隔按本次新增步数计算。正常退出总会保存 final.npz，即使没有走到 max_Time。
结果的 `stop_reason=end_time` 或 `step_limit` 可以区分实际停止原因。
检查点、诊断、导出耗时与纯求解计算分别记录，不混作计算加速比。

原生续算（保持网格/物理/数值参数）：

```bash
# 在 04 目录内。默认目标仍为 run.txt 中的 max_Time。
./MercuryUns restart_checkpoint=DATA/final.npz max_Nstep=200
# 若中断后已有周期检查点：
./MercuryUns restart_checkpoint=DATA/latest.npz
# 保留原输出，在新目录中延续同一个 bundle：
./MercuryUns restart_checkpoint=DATA/final.npz output_dir=DATA_continue max_Time=26
```

原格式场续算（例如需要改变数值参数）：

```bash
./MercuryUns init_fields=DATA/fields_final.unsb restart_checkpoint="" \
  output_dir=DATA_new second_order=1 max_Time=26
```

原格式 UNSB 不携带 GMRES warm start，原生 npz 携带。两种方式都要求场与网格对应。
不要删除原运行的 bundle/case.json 后仅留 npz；续算校验需要它们。

## 环境与路径

所有运行/安装/构建/缓存都限制在 `/workspace/case/Mercury4/tmp`。
配置模板和源代码位于 `MPCNS_Uns_Gpu`；读取外部网格/初值可以，但输出到 tmp 外会被拒绝。
程序从任何目录调用时都会将内部工作目录切到 tmp；配置路径仍按配置文件所在目录解析。

| 环境变量 | 默认值 | 用途 |
|---|---|---|
| CONDA_PYTHON | /workspace/software/miniconda3/envs/Mercury/bin/python | 已有 Conda 环境解释器 |
| CUDA_HOME | /usr/local/cuda | 已有 CUDA 工具与运行库 |
| MERCURY_MPI_ROOT | /opt/hpcx/ompi5 | CPU 预处理/导出适配器依赖的 MPI |
| CUDA_ARCH | sm_89 | RTX 4090 架构；构建时使用 |
| JOBS | 8 | CMake 构建并行数 |

这些设置只影响当前进程和子进程，不修改 Conda、MPI/CUDA、shell 启动文件或系统配置。
修改 MPI 安装后应在 tmp 内使用一致的构建配置重新编译，不要混用不兼容的 MPI。
安装后的启动器引用源码项目和 tmp/build；移动源码后重新安装以刷新路径。
