# MPCNS_Uns_Gpu — Mercury CUDA version

本项目先迁移水星模拟。使用 Python 驱动 CUDA/C++ 求解器，单张 GPU、全程 float64。网格生成、参数解析和结果导出复用原 C++ 实现；流体通量、空间重构、源项、回旋积分、UCT 电动势、CT 磁场更新、Hall/电阻算子及 GMRES 大向量运算在 GPU 上执行。GMRES 的小型 Hessenberg 矩阵和迭代控制留在 CPU。

原项目 `/workspace/case/Mercury4/MPCNS_Uns` 未改动。`reference/` 是所需源代码的独立副本，数值源文件保持不变；其中 Earth 的文件仅用于原网格预处理器已有的链接依赖，不表示已迁移地球模型。`SOURCE_MANIFEST.json` 记录 103 个参考源文件的 SHA256（精简 reference/ 后保留的、与原项目一致的文件）。仅参考副本的 CMake 入口作了目标裁剪和适配器添加。

以下旧版验证数据保留在 `/workspace/case/Mercury4/tmp`。当前工作目录已可配置，默认是源码目录/run；输出校验跟随所选工作目录。新版安装器复用按依赖清单准备的 Python 环境并复制运行依赖，不改现有 Conda 环境、MPI/CUDA 安装或 shell 配置。现有 MPI 包装器需要的 `OPAL_PREFIX` 等变量仅对子进程设置。

## 已支持的数值路径

- 水星 H+ / Na+ 双离子模型，原背景偶极场和 IMF，流固界面、滑移/吸收壁面及入流/出流条件。
- `time_order=1`：流体前向 Euler，Hall/电阻半隐式感应，带 warm start 的右 Jacobi 预条件 GMRES。
- 一阶空间离散，或 `second_order=1` 的受限 MUSCL 重构；保留 `recon_rel_limit`。
- 原 Na 外逸层、光电离、阻力、温度弛豫、热漂移、双极电场/力和精确离子回旋分裂。
- 基于有向 cell-face-edge 关联的 CT；CSR 数据结构没有固定面数/边价数限制。
- 原生 GPU `.npz` 检查点（包括隐式 warm-start correction）及逐位一致重启。
- 导入原 `init_fields=...unsb`；导出原 `.unsb`、`.vtu/.pvtu/.pvd`，可交回原程序继续计算或网格加密。
- 已有网格必须是完整单分区网格（`proc_num=1`），不能只取多 MPI 分区中的 `part_00000.unsb`。

本阶段不支持多 GPU/MPI 域分解、`time_order=2`、稳态局部时间步/多重网格、ILU 预条件或其他行星模型。不支持的积分/预条件设置在适配时显式报错。GPU 内存不足和 GMRES 不收敛也会报错，不会静默切回 CPU 或接受未收敛步。双精度 floor 行为与原求解器一致。

## 本页历史路径的使用

本页保留首次移植时的底层 CLI 和已验证数据路径。新算例优先使用项目首页的 install.sh 四阶段入口。
若需要继续使用下面的旧 tmp 路径，先在当前终端明确选择原工作目录：

```bash
export MERCURY_WORK_ROOT=/workspace/case/Mercury4/tmp
export MERCURY_BUILD_ROOT=/workspace/case/Mercury4/MPCNS_Uns_Gpu/build
```

## 环境与构建

本次使用：`/workspace/software/miniconda3/envs/Mercury/bin/python`（Python 3.12.14，已有 NumPy），CUDA 13.4，NVIDIA RTX 4090，GNU C++ 13.3。这是首次迁移时使用的环境；新版 install.sh 只验证、记录并复用已有 Python 环境。

```bash
ssh lab
cd /workspace/case/Mercury4/tmp

# 已构建完成；修改代码后可重新构建。
bash ../MPCNS_Uns_Gpu/tools/run.sh build
```

当前构建产物位于源码 `build/`（旧结果使用的 `tmp/build` 仍保留）：`libmercury_gpu.so`、`mercury_export`、`Preprocess/mpcns_pre`、`MercuryUns/MercuryUns`。CUDA 编译架构自动检测，也可用 CUDA_ARCH 显式指定。Python 启动器使用 Conda 环境的解释器，无需修改全局 Python 或激活脚本。

## 新建并运行水星算例

下面的 `my_mercury` 是新目录名，请勿与已完成的验证目录重名。

```bash
cd /workspace/case/Mercury4/tmp
bash ../MPCNS_Uns_Gpu/tools/run.sh prepare --name my_mercury
bash ../MPCNS_Uns_Gpu/tools/run.sh run run/my_mercury/mercury.bundle \
  --device 0 --steps 50000 --end-time 25 --log-every 1000 \
  --checkpoint-every 2000 --output run/my_mercury/gpu
```

默认采用原模板的 24,192 单元网格和完整水星物理参数。`--steps` 是本次调用的最大步数，`--end-time` 是绝对无量纲目标时间，两者先到即停止；查看 `report.json` 中的实际时间。`--device 0` 可选择为 1/2/3，每次求解只使用一张卡。

创建二阶空间重构算例：

```bash
bash ../MPCNS_Uns_Gpu/tools/run.sh prepare --name my_mercury_o2 \
  --set second_order=1 --set recon_rel_limit=0.25
```

准备后配置已打包到 `mercury.bundle`；修改物理/数值参数应新建 bundle。`prepare --set KEY=VALUE` 沿用原程序参数命名。它读取 `case_template/Mercury/02_MercuryRun/{physics,numerics}.txt`，路径和时间上限由 Python 命令控制。`--ncube`、`--nr`、`--nsolid` 控制生成的网格。

已有单分区网格与原场文件：

```bash
bash ../MPCNS_Uns_Gpu/tools/run.sh prepare --name my_refined \
  --geometry /workspace/case/Mercury4/tmp/run/refined_geometry \
  --set init_fields=/workspace/case/Mercury4/tmp/run/refined_geometry/fine_fields.unsb
```

`prepare` 只读取已有网格/场文件。输出目录应位于当前 `MERCURY_WORK_ROOT` 内。

## 检查点和 ParaView

```bash
# 使用相同 bundle，从保存的绝对时间继续；warm start 也会恢复。
bash ../MPCNS_Uns_Gpu/tools/run.sh run run/my_mercury/mercury.bundle \
  --restart run/my_mercury/gpu/final.npz --steps 50000 --end-time 30 \
  --output run/my_mercury/resumed

# 将 GPU 检查点转成原格式和 ParaView 文件。
bash ../MPCNS_Uns_Gpu/tools/run.sh convert run/my_mercury \
  run/my_mercury/gpu/final.npz --output run/my_mercury/paraview
```

`final.npz` 是带 bundle SHA256 校验的完整 GPU 重启文件。`latest.npz` 是周期检查点。`.state` 是本项目适配器使用的中间格式，不是原 UNSB。`convert` 输出的 `fields_final.unsb` 才是原程序可读取的格式，`solution.pvd` 可在 ParaView 打开。原 UNSB 不携带 GPU GMRES warm start；GPU 原生重启要使用 `.npz`。

现有已完成结果：

- `tmp/run/coarse/long/final.npz`：原粗网格、完整物理、一阶空间离散，已到 `t=25`。
- `tmp/run/coarse/long/paraview/solution.pvd`：上述结果的 ParaView 入口。
- `tmp/run/coarse/long/paraview/fields_final.unsb`：上述结果的原格式场文件。
- `tmp/run/second_order/gpu/`：二阶重构 50 步 CPU/GPU 对照。
- `tmp/run/refined/gpu/`：33,628 单元局部加密网格，从 t=25 继续 10 步的对照。

## 验证记录（2026-12-08，Asia/Singapore）

完整机器可读记录见 `VALIDATION.json`；运行日志和原始数据留在 `tmp/`。

| 相同网格/参数的验证 | CPU 步进耗时 | GPU 步进耗时 | 最大场量相对 L2 差 |
|---|---:|---:|---:|
| 原粗网格 24,192 单元，一阶，50 步 | 9.645 s | 0.451 s | 4.84e-13 |
| 原粗网格 24,192 单元，二阶，50 步 | 10.154 s | 0.447 s | 2.41e-15 |
| 从原 UNSB t=25 重启，10 步 | 1.486 s | 0.050 s | 3.77e-17 |
| 局部加密 33,628 单元，10 步 | 2.437 s | 0.094 s | 2.37e-17 |

CPU 是原数值实现的单 MPI 进程；GPU 是单张 RTX 4090。计时仅覆盖步进阶段，GPU 计时还包含指定间隔的诊断/检查点；不包含网格生成、编译或最终导出。粗网格 50 步约 21.4 倍加速，不能据此推断相对多进程 CPU 的加速比。

完整粗网格长时间运行：12,292 步到 t=25，33.28 s；相对磁场散度 4.23e-14，H+ 最小密度 0.04196、最小压力 0.005061，Na+ 密度与压力为正，所有场量有限。此结果说明该迁移路径在此算例上的数值稳定性，不代表所有参数、网格和长期物理结果均已验证。二阶和局部加密目前完成短程一致性验证。

其他已通过检查：

- 完整物理、关 Hall、关 Hall/电阻、关流体源项四组 CPU/GPU 对照。
- 连续 20 步与 10 步保存/恢复再算 10 步，U_H/U_Na/Phi/GMRES correction 逐位相同。
- 错误 bundle 的检查点、外部输出路径、未收敛 GMRES 均明确拒绝。
- 导出的 VTK 密度/压力与 GPU 检查点独立解析对照通过；原 C++ 可从导出的 UNSB 继续。
- NVIDIA Compute Sanitizer：显式 API 检查和设备内存检查 0 错误，泄漏 0 字节。
  命令使用 `--report-api-errors explicit --leak-check full`。默认 extended 模式另外报告了 16 条 cuBLAS 初始化时的 IMEX 能力探测提示；保留在 `tmp/sanitizer.log`，显式 API/内存检查结果在 `tmp/sanitizer-explicit.log`。未修改系统 IMEX 配置。

重新运行回归（自动生成新的验证目录）：

```bash
cd /workspace/case/Mercury4/tmp
/workspace/software/miniconda3/envs/Mercury/bin/python -B \
  ../MPCNS_Uns_Gpu/tools/validate.py
```

## 文件组织

- `mercury_gpu.py`：Conda Python CLI、路径约束、检查点、诊断、比较、格式导出。
- `gpu/model.h`：CPU/GPU 网格和参数交换格式。
- `gpu/export.cpp`：原 C++ 网格/配置适配器及 CPU 数值参考入口。
- `gpu/kernels.cuh`：CUDA 物理和离散算子。
- `gpu/solver.cu`：设备内存管理、GMRES、时间推进和 ctypes 接口。
- `tools/build.sh`、`tools/run.sh`、`tools/validate.py`：构建、启动及回归。
- `reference/`：原程序所需参考代码（不含文档、模板和 Earth 求解器）。

236 万单元参考网格的显存容量、同起点速度对照和长段测试记录：[单卡容量与稳定性](MercurySingleGpuCapacityAndStability.md)。
