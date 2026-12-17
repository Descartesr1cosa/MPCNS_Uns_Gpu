# 月球与火星的单卡 CUDA 版本

按水星版本的规范移植了 `MPCNS_Uns` 的 `LunarUns` 和 `MarsUns`：CUDA float64，单 GPU，`time_order=1`。
网格生成、加密、插值和原格式导出仍由 CPU 程序完成。地球分支未移植。

## 安装与运行

一个安装目录只放一个模型，参数与 CPU 版一致（`config.yml` + 各类 `*.txt`）：

```bash
cd MPCNS_Uns_Gpu
bash install.sh /path/to/lunar_run Lunar --env-path /path/to/envs/mpcns-gpu
bash install.sh /path/to/mars_run  Mars  --env-path /path/to/envs/mpcns-gpu
```

| 模型 | 步骤 |
|---|---|
| 月球 | `01_Meshgen ./mpcns_pre` → `02_LunarRun ./LunarUns` → `03_LunarRefine ./mpcns_pre` → `04_LunarRunFine ./LunarUns` |
| 火星 | `01_Meshgen ./mpcns_pre` → `02_MarsRun ./MarsUns` |

常用覆盖值与水星相同：`device=1`、`max_Nstep=200`、`restart_checkpoint=DATA/latest.npz`、`--dry-run`。
不写模型名时默认安装水星，重装沿用目录里已有的模型。改过 C++/CUDA 源码后用 `--rebuild`。

月球另支持 CPU 版的 `output_times_s`（步长落在指定秒数，写 VTK 和 `DATA/fields_tXXXXX.XXXs.unsb`）、`max_Time_s`
和时变来流 `sw_wave`（step / ramp / smooth / sine / table）。火星壳场用 `is_Crustal_Bfield 1`，偶极子表由 `config.yml` 指定。

## 月球剩磁（默认关闭）

与 CPU 版 `MPCNS_Uns` 是同一份代码：背景场在 CPU 适配器里初始化（`reference/LunarUns/physics/CrustalField.*`），导出为数据包里的 `pbg`（面通量）和 `bg`（单元场），GPU 内核不需要改。

- 开关与参数在 `physics.txt`：`lunar_crustal_field 1`、`lunar_crustal_nmax`（默认 30）、`lunar_subsolar_lon_deg`、`lunar_subsolar_lat_deg`、`lunar_crustal_scale`。数据路径 `lunar_crustal_file` 写在 `config.yml`（02 与 04），相对路径以配置文件所在目录为基准。
- 数据 `case_template/Lunar/02_LunarRun/LunarSVM_SHC_v01.dat`（Tsunakawa 等 2015 SVM 球谐系数）随安装复制到 `CASE/02_LunarRun/`；来源、许可和 md5 见同目录 `LunarSVM_SHC_v01.dat.SOURCE.txt`。数据文件按下载时的字节保存（`.gitattributes` 中 `-text`）。
- 原理、参数含义和验证见 `MPCNS_Uns` 的 `LunarUns/docs/Lunar.md`“月球剩磁”一节。
- 校验：带剩磁时 GPU 与 CPU 单核对比 20 步，U_H 相对差 1.7×10⁻¹³，Φ 相对差 4×10⁻¹⁰（15.2 万单元，GMRES 容差内）；数据包中背景通量的 div B 为 2×10⁻¹⁶。
- 关闭时（默认）数据包与之前逐位相同，不读取数据文件。

## 与 CPU 版的差别

| 项目 | 说明 |
|---|---|
| 分区 | 只支持单分区（`nproc: 1`）。多张卡用于同时跑不同算例，不做区域分解。 |
| GMRES 不收敛 | GPU 版报错停止且不改动状态（与水星 GPU 一致）；CPU 版会用未收敛的解继续算。月球模板 `induction_max_it=1000`。 |
| 月球 ILU(0) | 按层调度的 ILU(0)，保持自然编号，因子与 CPU 单核相同（CPU 多核是分块 Jacobi ILU，本来就与单核不同）。 |
| 检查点 | `DATA/latest.npz`、`final.npz` 与网格/参数包绑定；改参数后请用 `init_fields` 和新的 `output_dir`。 |

## 验证

基准是同一份网格和参数下的 **CPU 单核参考程序**。表中为最终场的相对 L2 差。

| 算例 | 步数 | 相对差 |
|---|---:|---:|
| 月球：ILU、阶跃/表格/正弦/余弦/线性来流、二阶重构、理想导体、滑移壁面、无 Hall、显式 | 40–300 | ≤ 3×10⁻¹⁴ |
| 月球默认网格（36,288 单元） | 10 | ≤ 3×10⁻¹⁴ |
| 火星：默认网格，含/不含 4840 偶极子、二阶、无 Hall | 20–800 | ≤ 4×10⁻¹² |
| 火星默认模板完整算例到 t=1（9,216 单元） | 5,351 | ≤ 3×10⁻¹⁰ |

月球用 Jacobi 预条件（`induction_ilu 0`）且 `induction_rtol=1e-4` 时，刚性系统的解对舍入敏感：3 步后 Φ 差约 4×10⁻⁷，
仍在求解容差内；把容差收紧到 1e-11 后差 4×10⁻¹³。

另外检查了：检查点续算逐位一致、换包的检查点被拒绝、GMRES 不收敛被拒绝、四阶段安装流程、VTK 引用完整。
水星路径在抽出公共内核后与改动前**逐位一致**（200 步），原有 `tools/validate.py`、`tools/test_workflow.py` 通过。

复跑（所有产物写在 `MERCURY_WORK_ROOT` 下）：

```bash
export MERCURY_WORK_ROOT=/path/to/tmp MERCURY_BUILD_ROOT=$PWD/build
python -B tools/validate_models.py Lunar --device 0     # CPU/GPU 对比与续算
python -B tools/test_models.py    Mars  --device 1     # 安装到运行的整套流程
```

## 性能与容量（RTX 4090）

| 算例 | 单元 | 每步 | GMRES 次/步 | 显存 |
|---|---:|---:|---:|---:|
| 月球粗网格，到 t=20 | 36,288 | 0.027 s | 8（最多 206） | 0.59 GiB |
| 月球细网格，从 t=20 起 200 步 | 398,335 | 1.02 s | 142（最多 282） | 1.96 GiB |
| 火星默认，到 t=1 | 9,216 | 0.0013 s | 0.7 | 1.10 GiB |
| 火星加密测试（含偶极子），200 步 | 221,184 | 0.018 s | 6 | 2.10 GiB |

- 同网格同步数下：火星默认算例 CPU 单核 269 s，GPU 计算 7.2 s；月球默认网格前 10 步 CPU 11.0 s，GPU 1.6 s。
- 月球细网格的耗时主要在 ILU 三角回代（约 4.6 ms/次，约 650 层依赖），每步另有一次约 30 ms 的分解。
- 火星每次导出场/VTK 要经 CPU 适配器重建大气与壳场，22 万单元约 10 s 一次；频繁输出会盖过计算时间。
- 火星加密测试网格的 dt 约 4×10⁻⁶，算到 t=1 约需 1.3 小时。

## 未做与注意

- 长时间稳定性未测：月球细网格只跑了 200 步（模板目标 t=30），火星只在默认粗网格上跑到 t=1。
- 月球模型本身的未决问题（参考表 `Conductivity=inf` 的含义、屏蔽半径差异，见 `MPCNS_Uns` 的 `LunarUns/docs/Lunar.md`）原样保留。
- 火星与 CPU 版一样只有一套网格两步流程，没有加密续算阶段。

## 代码位置

```text
gpu/mesh_kernels.cuh, flux_kernels.cuh, gmres.cuh   三个模型共用的网格算子、通量、GMRES
gpu/kernels.cuh, solver.cu                          水星
gpu/lunar*.{h,cu,cuh,cpp}, ilu.cuh                  月球（内核、CPU 适配器、ILU）
gpu/mars*.{h,cu,cuh,cpp}                            火星
gpu/mars_chemistry.cuh                              由 tools/gen_mars_chemistry.py 从 CPU 化学源码生成
mercury_workflow/models.py                          各模型的阶段、物种、库文件
case_template/{Lunar,Mars}/                         安装模板
reference/{LunarUns,MarsUns}/                       CPU 源码副本
```

对 `reference/` 副本只加了两处只读访问接口（`UpstreamWave::raw`，`MarsSolver` 的中性大气与壁面状态），原 `MPCNS_Uns` 未改动。
