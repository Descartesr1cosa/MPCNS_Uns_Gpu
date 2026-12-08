# 四阶段安装与使用流程验证

## 一次准备环境、多算例复用验证

2026-12-08（Asia/Singapore）：环境由 environment.yml 单独准备，install.sh 不再创建或修改环境。
两个运行目录分别通过 --env-path 与安装器当前 Python 选择，同指向一个已有 Conda 环境，均未生成新 .env。
环境内 9,400 个文件的大小和修改时间在安装、运行前后保持一致。
在清理的 shell 环境下，无需激活 Conda 即完成 1,152 单元、2 步 GPU 测试，场量有限。
不完整或不存在的环境会报错，不自动创建；重装保留之前记录的环境。
完整记录：[EnvironmentReuse.json](../validation/EnvironmentReuse.json)。
以下独立环境创建记录对应旧版安装器，作为历史验证保留。

## 独立运行安装验证（历史记录）

日期：2026-12-08（Asia/Singapore），lab。

| 检查 | 结果 |
|---|---|
| 源码 build/ 构建 | CMake/C++ 与 nvcc 成功，build/ 和 run/ 被 Git 忽略 |
| 多目标安装与增量构建 | 66 个本地产物时间戳不变；后续安装不调用编译器，显式构建也复用未改变的结果 |
| 默认路径与带空格路径 | 均成功；默认安装位于源码 run/ |
| 独立 Conda 环境 | 在目标 .env/ 创建 Python、NumPy、patchelf，完整四阶段回归通过 |
| 独立 venv 环境 | 在目标 .env/ 创建 NumPy、patchelf；外部 Python/MPI/CUDA/构建变量故意设错时，仍完成 1,152 单元、2 步计算 |
| 运行库隔离 | 动态加载日志确认使用目标目录的 MPI/cuBLAS/CUDA runtime；系统 NVIDIA 驱动正常外部加载 |
| 必要依赖 | 安装器递归收集动态库与可用 MPI/UCX 插件，清除构建机器 RPATH，并校验非系统依赖均解析到目标目录 |
| 重启与输出 | 4+2 与连续 6 步、6+1 与连续 7 步逐位相同；PVD/PVTU/VTU 引用有效 |
| 重新安装 | 原有参数修改保留；程序和启动器更新 |
| 数值源码 | 130 个参考文件 SHA-256 保持不变；本次没有修改 CUDA 数值内核 |

完整摘要：[PortableInstallation.json](../validation/PortableInstallation.json)。
没有启动 236 万单元长时间测试。以下早期路径验证中的“安装目录/build”是旧布局；当前构建固定在源码 build/，安装后使用 runtime/ 副本。

## 自定义安装路径验证（历史记录）

日期：2026-12-08（Asia/Singapore）；lab，Conda Mercury Python，物理 GPU 1，CUDA float64。

| 检查 | 结果 |
|---|---|
| 无路径参数 | 从其他工作目录执行，安装到源码目录的 run/，完整 C++ / CUDA 构建成功 |
| 相对路径与空格 | 安装到 Mercury4/Mercury GPU install check，完整构建成功；不在旧 tmp 目录内 |
| 绝对路径重装 | 成功，用户修改过的参数文件 SHA-256 不变 |
| 构建与临时文件位置 | 分别为所选安装目录的 build/、.runtime/ |
| 旧安装兼容 | 读取 installation.json，继续使用旧 tmp/build；算例 dry-run 成功 |
| 小网格四阶段流程 | 1,152 → 2,391 单元，建网格、粗网格计算、加密插值、续算成功 |
| 原生重启与换目录重启 | 4+2 步等于连续 6 步；6+1 步等于连续 7 步，均逐位一致 |
| 长路径 ParaView 输出 | PVD → PVTU → VTU 引用均有效，VTU 网格单元数正确 |
| 输出保护 | 拒绝安装目录外输出、意外覆盖、不兼容重启和不支持的并行模式 |
| 源码及语法 | 130 个参考源码 SHA-256 未改变；22 个 Python 文件与 4 个 shell 脚本语法检查通过 |

长路径测试发现原 CPU VTK 写出器使用固定长度文件名缓冲区。GPU 格式适配器现在进入目标输出目录，以短的相对文件名调用写出器；参考源码和 CUDA 数值内核保持不变。

机器摘要：[InstallationPaths.json](../validation/InstallationPaths.json)。
完整测试日志：`/workspace/case/Mercury4/tmp/install_path_workflow_pass.log`。
小网格测试均已结束；本次没有启动 236 万单元长时间测试。

## 初次四阶段及旧接口验证

以下是路径改造前的验证记录：2026-12-08（Asia/Singapore）；lab，Conda Mercury Python，GPU 0。

| 检查 | 结果 |
|---|---|
| 完整安装、构建与四阶段目录 | 成功；安装不自动运行 |
| 默认基础网格 | 实际 27,648 单元（流体 22,464，固体 5,184）；拓扑/几何检查通过 |
| 01 → 02 → 03 → 04 小网格流程 | 1,152 → 2,391 单元；加密、场插值、细网格续算成功 |
| 原生重启 | 4+2 步与连续 6 步，时间、U_H、U_Na、Phi、correction 逐位一致 |
| 换输出目录原生重启 | 6+1 步与连续 7 步逐位一致 |
| 细网格续算时间 | 初始 t=0.14637826265261378，3 步后 t=0.17390999459465017 |
| ParaView 输出频率 | 检查点不额外触发 VTK；时间序列为全局步 0、3、4、6 |
| write_vtk=0 / write_fields=0 | 分别关闭对应的 ParaView / 原格式入口文件 |
| 重复安装 | 用户参数修改的 SHA-256 保持不变 |
| 已有输出保护 | 不指定 restart_checkpoint 时拒绝覆盖已有 DATA |
| 不兼容原生重启 | 修改 CFL 后拒绝恢复原 bundle |
| 模式约束 | nproc=2、time_order=2 明确拒绝 |
| 错误检查点 | 0 步失败退出，保留原始错误与 summary.json |
| 旧 prepare/run/convert CLI | 成功；CPU/GPU 3 步时间一致，最大相对 L2 差 1.92e-16 |
| CPU 参考源码 | SOURCE_MANIFEST.json 中 130 个文件 SHA-256 未改变 |

历史机器记录：[Workflow.json](../validation/Workflow.json)、[LegacyCompatibility.json](../validation/LegacyCompatibility.json)。
历史小网格目录：`/workspace/case/Mercury4/tmp/workflow_test_1796663447970233609`。其中的旧 tmp 路径是当时的测试位置，不是当前安装限制。

## 重复验证

在已具备依赖的 lab 上：

```bash
cd /workspace/case/Mercury4/MPCNS_Uns_Gpu
bash install.sh
CUDA_VISIBLE_DEVICES=1 /workspace/software/miniconda3/envs/Mercury/bin/python -B tools/test_workflow.py
```

运行前将 CUDA_VISIBLE_DEVICES 改为要使用的空闲物理 GPU 编号。
测试默认在源码 run/workflow_test_* 中生成独立的小算例，并复用 run/build；
自定义安装可通过 MERCURY_WORK_ROOT 指定已有安装目录，再执行同一测试命令。
这里只做小网格短步验证。
