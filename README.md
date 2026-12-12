# MPCNS_Uns_Gpu：水星、月球、火星单卡版本

月球与火星的安装、运行、验证和限制见 **[月球与火星 GPU 版本](docs/LunarMarsGpu.md)**：
`bash install.sh <目录> Lunar` 或 `Mars`。下文以水星为例。

在 Python 中驱动 CUDA float64 求解器。使用方式与 CPU 项目一致：安装生成 `CASE`，进入编号目录，修改 `config.yml` / `*.txt`，运行该目录中的程序。

目前支持水星 H⁺/Na⁺ 双离子、Hall/电阻半隐式感应、CT、GMRES 和一阶/二阶空间重构；单 GPU，`time_order=1`。网格生成、加密、插值和原格式导出仍使用 CPU 预处理器。已验证的数值内核保持不变。

## 安装

推荐方案：**独立 Conda 环境准备一次，源码构建一次，任意多个运行目录复用该环境。**
环境放在稳定目录，与源码、build 和具体算例分开。安装器不会调用 conda/pip 创建或升级环境。

首次准备环境（Linux / WSL2，只做一次）：

```bash
cd MPCNS_Uns_Gpu
conda env create -f environment.yml -p /path/to/envs/mpcns-gpu
conda activate /path/to/envs/mpcns-gpu
```

然后安装任意多个算例：

```bash
bash install.sh /path/to/run1
bash install.sh /path/to/run2
# 不指定目标时，默认是源码/run
bash install.sh

# 也可以不激活环境，而是明确指定已有环境
bash install.sh /path/to/run3 --env-path /path/to/envs/mpcns-gpu
```

**构建只放在源码目录的 build/，并由 Git 忽略。** 第一次安装缺少构建时自动编译；后续安装直接复用，不调用编译器。
修改 C++ / CUDA 源码后，执行 `bash tools/build.sh` 或 `bash install.sh /path/to/MercuryRun --rebuild` 更新构建。
`--skip-build` 则要求已有完整构建，否则报错。

安装目录包含：

```text
<安装目录>/
├── runtime/
│   ├── app/                    Python 驱动、配置解析和模型定义的副本
│   ├── bin/                    网格预处理器、格式转换程序、GPU 求解库
│   ├── lib/                    递归收集的动态库，包括 cuBLAS 与 MPI 依赖
│   ├── mpi/                    MPI 运行组件及数据文件
│   ├── cuda/                   CUDA runtime
│   └── dependencies.json       依赖来源记录
├── .runtime/                   运行临时文件与缓存
├── installation.json
└── CASE/
    ├── 01_Meshgen/              建立基础网格
    ├── 02_MercuryRun/           粗网格计算
    ├── 03_MercuryRefine/        加密、插值
    └── 04_MercuryRunFine/       细网格续算
```

安装会复制原生程序、运行库和 Python 驱动。运行目录只通过环境的绝对路径找到 Python，
不依赖源码/build 中的程序或 Python 文件。源码与编译缓存可单独管理；所选环境目录必须保留。
启动器会自动配置环境路径，**运行时无需手动 conda activate**。
重复安装保留已有参数、结果和环境选择；安装结束不会自动开始模拟。

## Python 环境与新机器

`environment.yml` 声明推荐的 Conda 环境，`requirements-runtime.txt` 声明 Python/patchelf 包依赖。
推荐独立 Conda 环境；已有兼容 venv 也可以直接复用。

- 新安装默认采用启动安装器的 Python 所属环境（通常是已激活的 Conda 环境）。
- `--env-path` 指定环境目录，要求其中有 bin/python、Python >= 3.10、NumPy >= 1.24 且 < 3；安装时环境或 PATH 中还需 patchelf。
- 安装器只检查并记录环境，不下载、安装、升级或删除其中的包。不兼容时会报错，交由使用者按依赖清单准备。
- 重装默认沿用 installation.json 记录的环境；用 --env-path 可显式切换。旧安装遗留的 .env 会保留，不自动删除。
- 多个算例可以指向同一个环境；环境路径必须保留，包升级会共同影响这些算例。
- 源码和运行目录都不应承担环境生命周期。新部署推荐 /path/to/envs/mpcns-gpu 这样的稳定位置；已满足依赖的环境无需重建。

可通过 `MERCURY_PYTHON=/path/to/python` 指定运行安装器的解释器；否则使用已激活 Conda 的 Python，或 PATH 中的 python3/python。
运行目录只记录所选环境的绝对路径，不写死任何集群的 Conda 名称或安装路径。

Conda 在同一文件系统上可能通过硬链接共享包缓存，因此多个环境单独 du 的数值不能直接相加；
直接复用同一环境还能避免重复创建和解析。MPI/CUDA 原生运行库仍复制到每个运行目录，以减少运行目录对源码的依赖。

[Python 官方说明](https://docs.python.org/3/library/venv.html)指出 venv 依赖基础 Python，不能作为可随意复制到另一台机器的环境。
迁移机器时，应按清单在新机器准备一次环境，然后为多个运行目录指定该环境。
跨机器复用原生构建还要求 Linux ABI、CPU 架构、GPU 架构和驱动兼容。当前支持 Linux 和 WSL2。

编译机器需要 CMake、C++ 编译器、MPI 开发工具、CUDA Toolkit 和 Python；这些属于构建依赖，environment.yml 不安装驱动或 CUDA 编译工具链。
运行机器需要兼容的 NVIDIA 驱动和系统 glibc。详见[环境参数](docs/Parameters.md#环境与路径)。

## 编译过程

1. CMake 配置源码 build/，再由 `cmake --build` 增量编译 C++ 网格工具、格式适配器和 CPU 参考程序。
2. 脚本调用 nvcc 编译 GPU 库；源码、编译参数及编译器版本未变时复用已有库。
3. 安装器验证已有 Python 环境，复制程序、Python 文件、MPI/CUDA 动态库与运行组件，并检查动态依赖。
4. 生成四阶段启动器，并执行参数解析检查；不运行时间积分。

CMake 组织 C++ 构建，nvcc 编译 CUDA；Python 文件由记录的共享环境直接解释执行。

## 四阶段运行

以下以默认的源码 run/ 安装为例；自定义安装时，把路径前缀换成所选安装目录。每条命令由使用者手动执行，安装器不自动串行运行：

```bash
cd /workspace/case/Mercury4/MPCNS_Uns_Gpu/run/CASE/01_Meshgen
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
mercury_workflow/           安装路径、配置解析、阶段串接、输出与续算
mercury_gpu.py              CUDA ctypes 驱动、状态和检查点接口
gpu/                       CUDA 内核、GMRES、原 C++ 格式适配器
case_template/Mercury/     安装模板与默认参数
reference/                 独立保留的 CPU 数值/预处理源码
tools/                     环境、构建、回归与性能记录工具
docs/                      使用说明和验证记录
```

Git 只记录源码、参数模板、文档和小型验证摘要。默认 `build/` 和 `run/` 已加入 .gitignore；构建位于源码 build/，环境由使用者按依赖清单单独管理，算例及运行缓存位于所选安装目录。原 CPU 项目及 Mercury3 参考目录均不修改。
