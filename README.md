# MPCNS_Uns_Gpu：水星单卡版本

在 Conda Python 中驱动 CUDA float64 求解器。使用方式与 CPU 项目一致：安装生成 `CASE`，进入编号目录，修改 `config.yml` / `*.txt`，运行该目录中的程序。

目前支持水星 H⁺/Na⁺ 双离子、Hall/电阻半隐式感应、CT、GMRES 和一阶/二阶空间重构；单 GPU，`time_order=1`。网格生成、加密、插值和原格式导出仍使用 CPU 预处理器。已验证的数值内核保持不变。

## 安装

在 lab 上执行：

```bash
cd /workspace/case/Mercury4/tmp
bash ../MPCNS_Uns_Gpu/install.sh /workspace/case/Mercury4/tmp/MercuryGpu
```

省略工作目录时也默认安装到 `tmp/MercuryGpu`。安装会构建所需程序并建立以下目录，**不会启动任何模拟**：

```text
tmp/MercuryGpu/
├── installation.json
└── CASE/
    ├── README.md
    ├── 01_Meshgen/          mpcns_pre、run.sh、config.yml、mesh.txt、partition.txt
    ├── 02_MercuryRun/       MercuryUns、run.sh、config.yml、physics.txt、numerics.txt、run.txt
    ├── 03_MercuryRefine/    mpcns_pre、run.sh、config.yml、refine.txt
    └── 04_MercuryRunFine/   MercuryUns、run.sh、config.yml、run.txt
```

重复安装保留已有参数和说明文件，只刷新启动器。`--skip-build` 可复用已有构建。
02/04 中的 `MercuryUns` 是 **GPU 启动器**，名称与 CPU 版相同；启动时打印 `CUDA float64` 和设备信息。每个目录也可使用 `./run.sh`。

现成环境：`/workspace/software/miniconda3/envs/Mercury/bin/python`、NumPy、CUDA、CMake、C++ 编译器和 MPI。不会安装包或修改环境。可通过 `CONDA_PYTHON`、`CUDA_HOME`、`MERCURY_MPI_ROOT`、`CUDA_ARCH`、`JOBS` 指定现有工具，详见 [环境说明](docs/Parameters.md#环境与路径)。

## 四阶段运行

下面每条命令由使用者手动执行，安装器不自动串行运行：

```bash
cd /workspace/case/Mercury4/tmp/MercuryGpu/CASE/01_Meshgen
./mpcns_pre                       # 01：建立基础网格，默认 27,648 单元

cd ../02_MercuryRun
./MercuryUns                      # 02：GPU 粗网格基础解，默认积分到 t=25

cd ../03_MercuryRefine
./mpcns_pre                       # 03：加密并插值，产生 geometry/fine_fields.unsb

cd ../04_MercuryRunFine
./MercuryUns max_Nstep=200 write_vtk=0   # 04：先做 200 步细网格短测
```

04 默认目标为 `t=25.6`，参数取自 `run.txt`。`max_Time` 是绝对无量纲时间；`max_Nstep` 是本次最多新增步数，两者先到即停止。短测完成后若决定继续：

```bash
./MercuryUns restart_checkpoint=DATA/final.npz
```

这会恢复原生检查点中的时间、场量和 GMRES warm start。中断后可用 `DATA/latest.npz`。
默认不覆盖已有运行结果；重新从太阳风或 UNSB 初值开始时，指定新的 `output_dir`。
原生重启要求网格、物理和数值参数保持一致；改变这些参数时应使用原格式场和新输出目录重新准备。

## 参数在哪里

| 文件 | 内容 |
|---|---|
| 每阶段 `config.yml` | 输入输出路径、阶段任务、GPU 序号、参数文件列表 |
| 01 `mesh.txt` | 基础网格、固体/流体层数、计算域 |
| 01 `partition.txt` | 原预处理器分区设置；单卡固定 `nproc=1` |
| 02 `physics.txt` | 无量纲参考尺度、太阳风、偶极场、化学和边界条件 |
| 02 `numerics.txt` | CFL、离散阶数、限制器和 GMRES；04 共用 |
| 02/04 `run.txt` | 目标时间、最大步数、日志、检查点和 ParaView 输出 |
| 03 `refine.txt` | 壳层/尾区加密、流场指标和级别上限 |

格式与 CPU 版一致：`config.yml` 使用平面 `key: value`；txt 使用 `type name value // comment`。
覆盖顺序为 `settings` 列表从左到右 → config.yml → 命令行 `key=value`。相对路径以配置文件目录为基准。

```bash
./MercuryUns --dry-run                   # 只显示生效参数与来源
./MercuryUns device=0 max_Nstep=100       # 本次覆盖，不修改参数文件
./MercuryUns other.yml max_Time=26       # 使用另一份平面配置
```

完整默认值、含义及续算例子见 [参数与使用说明](docs/Parameters.md)。

## 输出与运行记录

- 02/04 `DATA/final.npz`：正常完成后的原生 GPU 检查点；`latest.npz`：周期检查点。
- `DATA/fields_final.unsb`：原程序可读的场，03 直接读取；关闭 `write_fields` 后不产生该入口文件。
- `DATA/solution.pvd`：ParaView 入口，引用 `exports/` 中各时间点的数据。
- `DATA/report.json`：本次停止原因、实际时间/步数、计算/诊断/输出耗时、显存及 GMRES 统计。
- `DATA/steps.jsonl`、`diagnostics.jsonl`：逐步计时和周期诊断；续算追加记录，用 `run_id` 区分。
- `DATA/parameters_*.json` / `report_*.json`：每次调用的有效参数、来源和结果。
- `DATA/mercury.bundle`、`case.json`：已解析的网格/参数与重启校验信息，不要手动修改。
- 01/03 `geometry/preprocess.log`、`effective_parameters.json`：网格过程和实际参数。

`restart_step` 控制原生检查点和原格式场；`output_step` 单独控制中间 ParaView 输出。
GPU `load_profile.json` 是 GPU 性能报告，不是 CPU 分区成本模型；03 无需引用它。

## 容量与验证

236 万单元实测显存约 **8.82 GiB**。同类网格、GMRES restart=20 时：

`显存 GiB ≈ 0.485 + 3.534 ×（总单元数 / 1,000,000）`

约 500 万单元预计 18.16 GiB；当前 24 GB 卡常规建议控制在这个量级。加密参数参考 Mercury3 的既有 236 万网格，但重新生成的单元数取决于粗网格场，必须检查最终统计。

- [236 万单元容量、速度及短段稳定性记录](docs/MercurySingleGpuCapacityAndStability.md)
- [已有数值验证与底层 CLI](docs/GpuBackend.md)
- [四阶段流程验证](docs/WorkflowValidation.md)

236 万单元的长时间测试仍未启动，等待使用者决定。四阶段接口用小网格验证，不把短测视为长期稳定性证明。

## 代码与 Git

```text
mercury_case.py             安装/四阶段入口
mercury_workflow/           配置解析、安装、阶段串接、输出与续算
mercury_gpu.py              CUDA ctypes 驱动、状态和检查点接口
gpu/                       CUDA 内核、GMRES、原 C++ 格式适配器
case_template/Mercury/     安装模板与默认参数
reference/                 独立保留的 CPU 数值/预处理源码
tools/                     环境、构建、回归与性能记录工具
docs/                      使用说明和验证记录
```

Git 只记录源码、参数模板、文档和小型验证摘要。所有安装目录、构建、运行、缓存和数据都放在 `/workspace/case/Mercury4/tmp`，不进入仓库。原 CPU 项目及 Mercury3 参考目录均不修改。
