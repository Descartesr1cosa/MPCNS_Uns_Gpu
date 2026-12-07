# Windows 原生运行验证与修改清单

2026-12-06 目录整理：当前源码目录只保留 Git 文件及未跟踪的 `build/`；算例、输出和历史验证记录统一放在仓库外 `../Run/`。以下历史 `TEMP/earth_*`、`TEMP/mpcns_check` 路径已迁移为同名 `Run/` 路径；旧 build 随记录归档，当前程序重新构建于仓库 `build/`。最新运行入口见根 README。

2026-12-06 补充：已将云端验证过的内部非共形 CT 修复回收至本地主仓库，用现有 MinGW/MS-MPI 重新构建 Windows 程序，11/11 Earth、重启和加密回归通过（顺序执行，38.85 s）。包含新增低 beta 非共形 Alfvén 波的单/双进程测试。日志位于工作区 `TEMP/earth_cloud_sync_20261206/local_build.log` 与 `local_ctest.log`，实现和云端 180 s 证据见 [EarthNonconformalCT.md](EarthNonconformalCT.md)。以下关于其他模型的 Windows 启动/打包问题仍是历史记录，不因本次同步自动解决。

记录日期：2026-12-05。环境：Windows x64、MinGW-w64 13.1.0（UCRT/POSIX/SEH）、CMake 3.27.0-rc4、Ninja 1.11.1、MS-MPI 运行库和 SDK。`msmpi.dll` 文件版本为 `10.1.12498.52`。工作目录为 `E:/2_ClassFiles/x2026/2026Autumn/Dev`。

**结论：当前非结构代码无需修改即可完整编译，三个模型均能运行小算例；自动启动 MPI、CTest 参数、分区参数别名和运行库打包存在问题。** 本文记录现状和建议修改，不表示这些修改已经实施。MSVC、WSL 和其他 Windows 工具链不在本次验证范围内。

## 1. 已验证的范围

下述 `TEMP/...` 日志与计算输出属于仓库外的本地留档，不随 Git 提交；本页保留可独立阅读的结论、参数和复现命令。

| 检查 | 结果 | 证据 |
|---|---|---|
| Release 配置和完整构建 | 105/105 构建步骤成功；生成 `mpcns_pre`、`MercuryUns`、`MarsUns`、`LunarUns` 及测试程序 | configure.log（本地 `TEMP/mpcns_check/logs/configure.log`）、build.log（本地 `TEMP/mpcns_check/logs/build.log`） |
| Mercury CASE 安装 | `cmake --install` 成功，模板与程序齐全 | install.log（本地 `TEMP/mpcns_check/logs/install.log`） |
| 非 MPI CTest | 7/7 通过 | ctest_serial.log（本地 `TEMP/mpcns_check/logs/ctest_serial.log`） |
| MPI 测试程序 | 8 个程序分别运行 1、2 ranks，共 16 次通过 | `TEMP/mpcns_check/logs/test_*_np*.log` |
| 真实短算例 | Mercury、Mars、Lunar 单 rank 各 3 步；Mercury 另验证双 rank 3 步 | `TEMP/mpcns_check/logs/*_run*.log` |
| 输出 | PVD/PVTU 引用、10 个 VTU 的数据块和数组长度正确，浮点值无 NaN/Inf；重启文件非空 | validate_outputs.json（本地 `TEMP/mpcns_check/logs/validate_outputs.json`） |

8 个 MPI 测试程序为 `test_comm_mpi`、`test_implicit_induction`、`test_ideal_emf`、`test_solver`、`test_multigrid`、`test_pseudo_time`、`test_mars`、`test_lunar`。这里的 23 次通过不等于原始 CTest 全量通过：原始 MPI 注册命令在 MS-MPI 下失败，而且没有运行 4、6、7 ranks 的配置。

| 模型 | 缩小后的网格 | 计算步数 | 最终日志中的 divB |
|---|---|---:|---:|
| Mercury，1 rank | 768 cells，`cs_ncube=4, cs_nr=8, cs_nsolid=2` | 3 | 2.05e-17 |
| Mercury，2 ranks | 同一全局网格，重新分区 | 3 | 3.79e-17 |
| Mars，1 rank | 768 cells，`cs_ncube=4, cs_nr=8, cs_nsolid=0` | 3 | 1.87e-18 |
| Lunar，1 rank | 832 cells，`cs_ncube=4, cs_nr=8, cs_nsolid=3`，含核心立方块 | 3 | 1.05e-16 |

这证明低规模构建、启动、推进、通信和输出链路可用；不构成生产网格、长时间稳定性、重启恢复或物理收敛的验证。模板中的物理参数保持原样，Mars 的地壳偶极场开关本来就是关闭的。

## 2. 问题和修改位置

### W1 自动启动 MPI 的 Windows 参数引号错误

**已复现，优先修复。** [Common/app/App.cpp](../Common/app/App.cpp) 的 `maybe_relaunch()` 在约 189–193 行把字符串直接组成 `cargv`，传给 `_spawnv(_P_WAIT, ...)`。本机启动器路径为 `C:\Program Files\Microsoft MPI\Bin\mpiexec.exe`，包含空格。

在单 rank 的 Mercury 算例目录执行：

```powershell
.\MercuryUns.exe nproc=1 mpi_launcher=mpiexec
```

错误中出现 `failed to launch 'Files\Microsoft MPI\Bin\mpiexec.exe ...'`，表明启动器路径被拆分。失败日志（本地 `TEMP/mpcns_check/logs/Mercury_selflaunch_np1.log`）。Windows CRT 的 spawn 参数经过命令行重新解析，不能假定其数组语义等同 POSIX `execv`。[Microsoft spawn 说明](https://learn.microsoft.com/en-us/cpp/c-runtime-library/spawn-wspawn-functions?view=msvc-170)。

**建议修改：** 将平台启动封装独立出来。Windows 使用 `CreateProcessW` 并显式传入程序路径，同时按 Windows CRT 规则序列化 argv；或者保留 `_wspawnv`，但统一处理每个参数的引号、反斜杠和空字符串。不能只对整条命令加引号，也不能只处理启动器而遗漏求解器路径和配置参数。保留退出码、工作目录和防递归启动标记。Unicode 路径尚未实测，采用宽字符接口后也应补验。

**验收：** 启动器和算例目录分别包含空格；参数含空字符串、尾部反斜杠；启动失败正确返回非零；进入 MPI 后不重复启动。先用 1 rank 完成这些检查。

**当前绕过方式：** 单 rank 且不指定 `mpi_launcher` 时可以直接运行；需要启动器时显式调用：

```powershell
& 'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe' -n 1 .\MercuryUns.exe
```

### W2 CTest 写死 OpenMPI 专用参数

**已复现。** [tests/CMakeLists.txt](../tests/CMakeLists.txt)、[MarsUns/CMakeLists.txt](../MarsUns/CMakeLists.txt)、[LunarUns/CMakeLists.txt](../LunarUns/CMakeLists.txt) 的 MPI 测试都附加了 `--allow-run-as-root --oversubscribe`。MS-MPI 立即报 `Unknown option: --allow-run-as-root`，测试程序尚未执行。失败日志（本地 `TEMP/mpcns_check/logs/ctest_original_msmpi.log`）。

**建议修改：** 新增统一的 `uns_add_mpi_test()` CMake helper，采用 `MPIEXEC_EXECUTABLE`、`MPIEXEC_NUMPROC_FLAG`、`MPIEXEC_PREFLAGS`、`MPIEXEC_POSTFLAGS`。OpenMPI 特有设置由对应环境明确传入，不把它们作为通用 MPI 默认值。[CMake FindMPI 说明](https://cmake.org/cmake/help/latest/module/FindMPI.html)。

同时新增可配置的测试 rank 上限，例如 `UNS_TEST_MAX_RANKS=2`，在注册测试时过滤超过上限的测试；给测试设置 `PROCESSORS` 和 `TIMEOUT`。本机仍使用 `ctest -j1`。CTest 的 `PROCESSORS` 是调度信息，不能替代实际 rank 上限，也不包含 MPI 辅助进程。

**验收：** MS-MPI 下单 rank 和双 rank 测试通过；OpenMPI 下保留原有能力；小资源配置的 `ctest -N` 不再列出 4、6、7 ranks 的测试。

### W3 命令行 nproc 没有同步预处理器的 proc_num

**已复现，是通用参数问题，不限于 Windows。** [src/uns/core/Params.cpp](../src/uns/core/Params.cpp) 的 `load_yaml()` 在约 91 行把 `nproc` 映射为 `proc_num`；`set_override()` 在约 128 行只写入字面键名。[Preprocess/Pipeline.cpp](../Preprocess/Pipeline.cpp) 的生成和细化流程实际读取 `proc_num`。

因此，配置文件含 `nproc: 1` 时，`mpcns_pre nproc=2` 仍只生成一个分区；随后用 2 ranks 求解会因分区数量不匹配而失败。用 `proc_num=2` 则正常。相关日志：失败分区尝试（本地 `TEMP/mpcns_check/logs/Mercury_mesh_np2.log`）、成功分区（本地 `TEMP/mpcns_check/logs/Mercury_mesh_np2_procnum.log`）、双 rank 求解成功（本地 `TEMP/mpcns_check/logs/Mercury_run_np2_explicit.log`）。

**建议修改：** 统一键名规范化入口，由 YAML、txt 和命令行共同调用；最终内部保留一个规范键。明确 `nproc=auto` 只适用于求解器自动识别，不能被预处理器当整数读取。别名同时出现时按明确的覆盖顺序处理，不能留两个互相矛盾的值。

**验收：** 分别验证 YAML 值、命令行覆盖、旧 `proc_num` 写法、`auto` 和非法值；检查实际生成的 `part_*.unsb` 数量。旧目录存在更多分区文件时应拒绝混用或写入新的目录，不能仅根据文件数量推断新分区。

**当前绕过方式：** 修改副本 `config.yml` 中的 `nproc`，或者使用 `proc_num=1/2`；改变分区数量时使用新的 `output_dir`。

### W4 安装产物仍依赖 MinGW pthread DLL

**已用 objdump 确认。** [CMakeLists.txt](../CMakeLists.txt) 仅设置 `-static-libgcc -static-libstdc++`。本机 POSIX 线程版本的 MinGW 仍引入 `libwinpthread-1.dll`。Mercury 依赖列表为 `msmpi.dll`、`KERNEL32.dll`、`ucrtbase.dll`、`libwinpthread-1.dll`，预处理器也依赖后者。

**建议修改：** 在 CMake 和 [cmake/InstallCase.cmake](../cmake/InstallCase.cmake) 中明确发布策略：针对这套工具链验证静态 winpthread 链接，或把匹配的 DLL 安装到每个需要它的程序旁。不能只复制一个运行目录，也不应从其他 MinGW 版本随意取 DLL。同步修正 README 和安装后的 CASE README 中“只需 MS-MPI”的描述。

**验收：** 在 PATH 中去掉 MinGW 后，从安装目录启动预处理器和三个求解器；重新列出 DLL 依赖。当前环境因为 `D:\mingw64\bin` 在 PATH 中，尚不受此问题阻断。

### W5 默认脚本和模板不符合本机资源约束

**由静态检查确认，未按这些默认值运行。** [install.cmd](../install.cmd) 使用无数量的 `-j`；[install.sh](../install.sh) 默认 `JOBS=16`。前者构建目录固定在源码树，后者默认也如此。Mercury 原始网格模板使用 `nproc: 12`，求解器默认 `auto` 会据分区文件数启动，原始测试还注册了 6、7 ranks。

**建议修改：** 两个安装入口都允许显式指定构建目录和并行数，并给本机提供 `TEMP` 下、`JOBS=1` 的预设；为测试 rank 上限及自动启动 rank 上限提供统一配置。默认 CASE 应清楚显示分区数和预计启动的 ranks，超出配置上限时拒绝启动。

本机约束是单个程序最多约 3–4 个进程、任务总进程不超过 5；MPI 启动器、管理进程和等待中的父求解器也占用预算。因此本次实际计算只用了 1、2 ranks，未把“4 ranks”直接当作安全值。普通 PowerShell 复现优先用 1 rank，避免另叠加 CTest、脚本解释器或多个后台算例。编译 `-j1` 是保守设置，但它限制的是并行构建任务数，不是系统层面的进程计数器。

## 3. 当前环境下的保守复现方式

下列命令用于已有的检测目录，所有构建、临时文件和算例输出都在工作目录的 `TEMP` 下；不调用尚未调整的安装脚本。

```powershell
$workRoot = 'E:\2_ClassFiles\x2026\2026Autumn\Dev'
$checkRoot = Join-Path $workRoot 'TEMP\mpcns_check'
$env:TEMP = Join-Path $checkRoot 'tmp'
$env:TMP = $env:TEMP
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:PATH = 'D:\mingw64\bin;C:\Program Files\Microsoft MPI\Bin;' + $env:PATH
New-Item -ItemType Directory -Force -Path $env:TEMP | Out-Null

cmake -S "$workRoot\MPCNS_Uns" -B "$checkRoot\build" -G Ninja `
  -DCMAKE_CXX_COMPILER=D:/mingw64/bin/g++.exe -DCMAKE_BUILD_TYPE=Release `
  -DUNS_BUILD_TESTS=ON -DUNS_ENABLE_PETSC=OFF -DUNS_ENABLE_METIS=OFF
if ($LASTEXITCODE -ne 0) { throw 'CMake configure failed' }
Push-Location "$checkRoot\build"
try {
  ninja -j1
  if ($LASTEXITCODE -ne 0) { throw 'Build failed' }
} finally { Pop-Location }

# 这里只运行不经过 MPI 启动器的七个 CTest 测试
ctest --test-dir "$checkRoot\build" -j1 --output-on-failure `
  --timeout 120 -E '_np[0-9]+$'
if ($LASTEXITCODE -ne 0) { throw 'Serial tests failed' }

# 直接启动一个 MPI 测试，绕过原始 CTest 中的 OpenMPI 参数
& 'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe' -n 1 `
  "$checkRoot\build\tests\test_comm_mpi.exe"
if ($LASTEXITCODE -ne 0) { throw 'MPI test failed' }
```

每一步非零退出都应停止后续操作。已有缩小算例在 `installed/CASE`、`cases/Mars/CASE`、`cases/Lunar/CASE`；它们的配置已设为 1 rank、3 步。`TEMP/mpcns_check/rerun_smoke.ps1` 是辅助复现脚本，已做语法检查；原始验证使用的是报告中记录的逐项命令。

临时日志可能随后清理，因此本文保留了现象、代码位置、版本、参数和通过范围。较完整的原始记录见 CHECK_RESULTS.txt（本地 `TEMP/mpcns_check/CHECK_RESULTS.txt`）。

## 4. Python 和 PETSc

`D:/Python/python.exe` 为可用的 Python 3.12.4 x64。本次输出验证只依赖标准库，不需要创建虚拟环境。今后若分析工具需要第三方包，可在工作目录 `TEMP` 下建专用 venv，并把 pip 缓存也指向 `TEMP`，避免改变全局 Python。

当前非结构求解器没有实际接入 PETSc；`UNS_ENABLE_PETSC` 只是预留选项，自写 GMRES/CG 承担现有隐式求解。`legacy/` 中的 PETSc 调用不属于本次构建。不能把配置成 `UNS_ENABLE_PETSC=ON` 当成已经启用 PETSc。

未在已检查的 `D:/SciComp`、MinGW、Conda Library 或环境变量中找到 PETSc，也未找到常用位置的完整 MSYS2/Cygwin。官方有 MSYS2/MinGW + MS-MPI 安装路线，需匹配的构建环境及 BLAS/LAPACK。[PETSc Windows 文档](https://petsc.org/release/install/windows/)。本轮未安装软件、未修改 `D:/SciComp`。若后续确实引入 PETSc，源码、依赖和安装前缀可统一规划在该目录，另做一个独立 MPI/KSP 样例验证 ABI 和运行库兼容性。

## 5. 修改顺序

当前用户要求仅保留此 MD 记录，不执行 Windows 兼容性修改，也不在工作路径外安装或改动数据。若以后另行开展，建议先处理 W5 的资源上限和 W2 的测试入口，再修 W1 的启动引用规则及 W3 的参数别名，最后完成 W4 的安装打包验证。Earth 新分支的开发和小测试另见 [EarthDevelopment.md](EarthDevelopment.md)。
