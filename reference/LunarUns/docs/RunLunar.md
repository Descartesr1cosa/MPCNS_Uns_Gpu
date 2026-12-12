# Lunar 算例运行指南

本指南给出一个可重复的本地流程：生成月球实心粗网格，用 6 个 MPI 进程计算太阳风 IMF 从 2 nT 跃变至 12 nT，输出月内磁场及尾迹截面。运行目录放在源码仓库旁的 `../Run/`，不把网格、场、图片和日志放进 Git。

## 1. 这个算例计算什么

| 项目 | 本指南使用的设置 |
|---|---|
| 太阳风 | n=5 cm⁻³，T=150000 K，u=(-400,0,0) km/s |
| 初始 IMF | (0,0,2) nT；初场均匀，月球无内禀偶极场 |
| 变来流 | `sw_wave=step`，目标 IMF=(0,0,12) nT；密度、温度、速度不变 |
| 事件时间 | `sw_wave_t0_s=60`，`sw_wave_x0=auto`；波前在模拟60秒到达最上游参考平面 |
| 月球 | 半径1737.4 km，吸收月面，月内静止电阻扩散 |
| 网格 | 实心立方球，`cs_ncube=6`、`cs_nsolid=12`、`cs_nr=40`，8,856单元；6分区 |
| 外边界 | 椭球，坐标范围 x∈[-10,4]，y,z∈[-6,6]，单位R_L |
| 数值 | 流体 `second_order=1`，隐式 Hall/电阻，GMRES容差1e-4、上限1000 |
| 输出 | 模拟60、68、90、180、300秒；以实际模拟时间标注，不做时间平移 |

`second_order=1` 提高流体重构阶数，当前理想磁场输运仍有明显数值扩散。60秒前是初始均匀来流向月球环境的松弛过程，不能仅凭到达60秒就宣称达到稳态；需要更长预运行时见续算一节。

**电导率限制必须随算例说明一起保留：** 模板目前在0.02–0.85R采用给定有限σ节点及对数插值，在0.85–0.97R线性降到σ=0，之后保持0。这是历史绝缘外层基线。原表0.97R的 `inf` 后来被明确为电导率无穷大，因而本地外层不是原表的等价实现。当前参数解析要求σ有限且非负，不能直接把最后一个数改成 `inf`，也不能将“静止闭合无限导电外壳”当作已经验证的替代。此处保持旧基线便于重复已有计算，未通过调参追图。

尚未复现的目标包括原PDF中的小屏蔽核及其快速收缩、清晰V形增强带和尾迹增强环。单核/6核一致、GMRES收敛或divB小，都不等于这些物理结构已经复现。

## 2. 文件和参数放在哪里

| 文件 | 用途 |
|---|---|
| `01_Meshgen/config.yml` | 生成任务、输出目录、分区数 |
| `01_Meshgen/mesh.txt` | 网格大小和外域形状 |
| `01_Meshgen/partition.txt` | 分区方法和权重 |
| `02_LunarRun/config.yml` | 网格目录、输出目录、续算输入、MPI分区数 |
| `02_LunarRun/physics.txt` | 太阳风、波形、电导率、Hall、月面设置 |
| `02_LunarRun/numerics.txt` | CFL、流体重构、GMRES参数 |
| `02_LunarRun/run.txt` | 终止时间、定时输出、日志和检查点 |

txt格式为 `type key value // comment`。`config.yml` 的 `settings` 依次读取txt，后读覆盖先读，YAML再覆盖txt，命令行 `key=value` 最后覆盖。路径相对于**启动程序时的工作目录**。

时间单位为 `L_ref/U_ref=4.3435 s`。`max_Time` 是无量纲绝对终止时刻；`max_Time_s` 是秒并优先于前者。`output_times_s`、`sw_wave_t0_s` 和持续时间均用秒。建议统一使用带 `_s` 的输入。

## 3. 本机编译

以下代码块在同一个 PowerShell 窗口依次执行。当前机器使用 MinGW-w64、MS-MPI、CMake；Python绘图依赖numpy、scipy、matplotlib。本机路径如下，移机时调整。

```powershell
Set-Location 'E:\2_ClassFiles\x2026\2026Autumn\Dev\MPCNS_Uns'
$repo = (Get-Location).Path
$mpi = 'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe'
$python = 'D:\Python\python.exe'
$env:PATH = 'D:\mingw64\bin;C:\Program Files\Microsoft MPI\Bin;' + $env:PATH
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'

# 当前仓库已有可用build；通常只需这一条。
cmake --build "$repo\build" --target mpcns_pre LunarUns --parallel 6
if ($LASTEXITCODE -ne 0) { throw '编译失败' }
```

新检出且还没有build时，先配置，再执行上面的构建命令：

```powershell
cmake -S $repo -B "$repo\build" -G Ninja `
  '-DCMAKE_CXX_COMPILER=D:/mingw64/bin/g++.exe' `
  '-DCMAKE_MAKE_PROGRAM=D:/mingw64/bin/ninja.exe' `
  -DCMAKE_BUILD_TYPE=Release -DUNS_BUILD_TESTS=ON `
  -DUNS_ENABLE_METIS=OFF -DUNS_ENABLE_PETSC=OFF
if ($LASTEXITCODE -ne 0) { throw 'CMake配置失败，请检查MS-MPI SDK和工具链' }
```

Windows请显式调用 `$mpi -n 6`，避免求解器自启动MPI时带空格路径的已知问题。`D:\mingw64\bin` 也提供本构建需要的 `libwinpthread-1.dll`。这套步骤只构建和运行Lunar所需目标，保留本地Earth/Mars源码。

## 4. 从模板创建新算例

以下命令拒绝覆盖同名目录。重跑时换一个 `$case` 名称；不要在历史输出目录反复覆盖运行。

```powershell
$case = Join-Path (Split-Path $repo -Parent) 'Run\lunar_my_case'
if (Test-Path -LiteralPath $case) { throw "目录已存在，请换名：$case" }
New-Item -ItemType Directory -Path "$case\01_Meshgen", "$case\02_LunarRun" | Out-Null
Copy-Item "$repo\case_template\Lunar\01_Meshgen\*" "$case\01_Meshgen"
Copy-Item "$repo\case_template\common\partition.txt" "$case\01_Meshgen\partition.txt"
Copy-Item "$repo\case_template\Lunar\02_LunarRun\*" "$case\02_LunarRun"

# UTF-8无BOM，兼容Windows PowerShell 5.1及PowerShell 7。
$utf8 = New-Object System.Text.UTF8Encoding($false)
[IO.File]::WriteAllText("$case\01_Meshgen\config.yml", @'
task: generate
output_dir: geometry
nproc: 6
write_vtk: false
settings: [mesh.txt, partition.txt]
'@, $utf8)
$meshText = [IO.File]::ReadAllText("$case\01_Meshgen\mesh.txt")
$meshText = $meshText -replace '(?m)^(int\s+cs_ncube\s+)12', '${1}6'
[IO.File]::WriteAllText("$case\01_Meshgen\mesh.txt", $meshText, $utf8)

# 在算例副本中保存关键覆盖量；启动时不再依赖一串临时参数。
[IO.File]::WriteAllText("$case\02_LunarRun\config.yml", @'
task: run
geometry_dir: ../01_Meshgen/geometry
output_dir: DATA
init_fields: ""
nproc: 6
settings: [physics.txt, numerics.txt, run.txt]
second_order: 1
sw_wave: step
sw_wave_t0_s: 60
sw_wave_x0: auto
sw2_B_nT: 0,0,12
max_Time_s: 300
output_times_s: 60,68,90,180,300
induction_max_it: 1000
lunar_surface_eta_scale: 1
'@, $utf8)
```

本例刻意在YAML集中列出覆盖量；例如模板 `physics.txt` 仍写 `sw_wave none`，实际采用YAML的 `step`。以后编辑参数时先检查YAML是否覆盖了txt。`lunar_surface_eta_scale=1` 为正常基线；其他值仅用于月面电阻敏感性诊断，不是新的物理标定。

## 5. 生成网格并用6核计算

```powershell
Set-Location "$case\01_Meshgen"
& "$repo\build\Preprocess\mpcns_pre.exe" config.yml > mesh.log 2>&1
if ($LASTEXITCODE -ne 0) { throw '网格生成失败，查看mesh.log' }
$parts = @(Get-ChildItem geometry -Filter 'part_*.unsb')
if ($parts.Count -ne 6) { throw "应有6个分区，实际$($parts.Count)个" }

Set-Location "$case\02_LunarRun"
& $mpi -n 6 "$repo\build\LunarUns\LunarUns.exe" config.yml > run.log 2>&1
if ($LASTEXITCODE -ne 0) { throw '求解失败，查看run.log' }
Get-Content run.log -Tail 8
```

网格生成器自身顺序运行即可，配置中的 `nproc: 6` 是它要写出的分区数量。命令行覆盖分区数要用 `proc_num=6`，不要依赖旧的 `nproc=6` 别名覆盖。求解器的MPI进程数必须与网格分区数一致；同一套6分区网格不能直接用 `-n 1` 运行。

已有相同8,856单元基线的完整320秒试验在本机约需5分钟，可作为量级参考；本例使用不同的事件相位，不能保证完全相同的步数或耗时。可在另一个PowerShell窗口用 `Get-Content <算例目录>\02_LunarRun\run.log -Tail 15 -Wait` 查看进度。

正常结束应看到 `LunarUns finished normally`，同时核对最后时刻是300秒（日志也打印无量纲时间约69.0687），并确认五个定时场文件齐全。日志重点看 `gmres_res` 是否满足指定容差、是否反复达到 `induction_max_it`、`divB`、密度/压力下限及 `floored` 数；返回码0和正常结束文字本身不保证所有线性步收敛或结果网格收敛。

## 6. 出图和看结果

```powershell
Set-Location "$case\02_LunarRun"
$snapshots = @(60,68,90,180,300 | ForEach-Object {
    Join-Path $PWD.Path ('DATA/fields_t{0:00000.000}s.unsb' -f [double]$_)
})
& $python -B "$repo\LunarUns\tools\lunar_slices.py" `
  "$case\01_Meshgen\geometry" "$case\lunar_step.png" @snapshots
if ($LASTEXITCODE -ne 0) { throw '作图失败，请检查场文件和Python依赖' }
```

`lunar_step.png` 的三行依次为XY平面磁场强度与电流箭头、x=-2R尾迹磁场强度、同截面数密度。五列是输入的五个时刻。图中箭头单位为nA/m²，不能在未确认参考图单位时直接按箭长比较。

也可以用ParaView打开 `02_LunarRun/DATA/solution.pvd`。建议选择 `B_nT`、`n_cc`、`u_kms`、`J_nA_m2` 等物理量字段，`material` 用于区分月内与流体。ParaView时间轴使用求解器无量纲时间，乘4.3435得到秒。

`fields_t00060.000s.unsb` 等是全局定时场，`fields_final.unsb` 是最后检查点；两者都可作为同网格续算输入。`lunar_slices.py` 内置的是本模板的参考单位；修改 `L_ref/U_ref`、`B_ref` 或 `n_ref` 后，要同步修改绘图换算，不能只改物理输入后沿用图上单位。

## 7. 续算、先稳态后跃变

同一网格续算到400秒（新终止时间是绝对时刻，不是再算400秒）：

```powershell
Set-Location "$case\02_LunarRun"
if (Test-Path DATA_continue) { throw 'DATA_continue已存在，请换输出目录' }
& $mpi -n 6 "$repo\build\LunarUns\LunarUns.exe" config.yml `
  init_fields=DATA/fields_final.unsb output_dir=DATA_continue `
  max_Time_s=400 output_times_s=320,400 > continue.log 2>&1
if ($LASTEXITCODE -ne 0) { throw '续算失败，查看continue.log' }
```

检查点保存了 `_time`，重新启动会恢复绝对时间。保留初始背景 `sw_B_nT=0,0,2` 及原来的波形参数；改变背景场会改变保存的感应通量所对应的总场。不要把 `sw_B_nT` 改成12来代替来流跃变。

若希望先单独算到60秒再启动跃变，可以在新输出目录分两段运行：

```powershell
& $mpi -n 6 "$repo\build\LunarUns\LunarUns.exe" config.yml `
  sw_wave=none max_Time_s=60 output_times_s=60 output_dir=DATA_pre > pre.log 2>&1
if ($LASTEXITCODE -ne 0) { throw '预运行失败' }
& $mpi -n 6 "$repo\build\LunarUns\LunarUns.exe" config.yml `
  init_fields=DATA_pre/fields_final.unsb output_dir=DATA_step > step.log 2>&1
if ($LASTEXITCODE -ne 0) { throw '阶跃续算失败' }
```

这段也须使用未存在的 `DATA_pre`、`DATA_step`。第二段从60秒开始，不会再次生成60秒的定时文件；作图第一列使用 `DATA_pre/fields_t00060.000s.unsb`，其余使用 `DATA_step`。预运行若延长到600秒，应把阶跃绝对时刻也改为600秒、终止时刻改为840秒、输出改为600/608/630/720/840秒。可以为展示减去540秒，但必须保留真实时间与相位说明。

改变分区数时需要重新分区并保持全局网格编号对应；改变拓扑或加密网格时必须用预处理器转移场，不能把旧场直接塞进新网格。`03_LunarRefine`、`04_LunarRunFine` 模板提供这条流程，但默认48分区不适合这里直接照跑；先改为6分区、检查加密规模，使用生成的 `fine_fields.unsb`。本指南首先验收粗网格流程。

## 8. 时间相位与历史算例的区别

`sw_wave_t0_s` 是波前到达参考平面的时间，不是月球表面立即接收到新IMF的时间。对当前 u_x=-400 km/s，平面x处的相位到达时间为：

`t_arrive(x) = t0 + (x0-x) * 4.3435 s`。

本指南 `x0=auto` 约为4R，故向阳月面x=1R的对流到达时间约73.03秒。外边界是椭球，不是所有入流面在60秒同时切换；各处按同一平面波相位改变。完整MHD波也会产生反馈和展宽，公式只描述所指定的来流相位。

之前的历史对照使用 `t0=80 s, x0=1.25R`，输出80/88/110/200/320秒，绘图 `shift=-20`。它用于固定输入下比较代码修复，不等同于“域最上游边界60秒跃变”。若专门重跑该历史对照，需要同时覆盖这两个相位参数、终止时间和全部输出时刻，绘图时再加 `shift=-20`；不能只改图片标题来声称输入相同。

## 9. 可选回归与本指南验证范围

本机MS-MPI直接执行测试，绕过旧CTest条目中的OpenMPI专用参数：

```powershell
cmake --build "$repo\build" --target test_lunar --parallel 6
if ($LASTEXITCODE -ne 0) { throw '测试程序编译失败' }
& $mpi -n 1 "$repo\build\LunarUns\test_lunar.exe"
if ($LASTEXITCODE -ne 0) { throw '单核回归失败' }
& $mpi -n 6 "$repo\build\LunarUns\test_lunar.exe"
if ($LASTEXITCODE -ne 0) { throw '6核回归失败' }
```

测试程序自行生成其测试网格，与算例的6分区目录无关。这些回归覆盖离散和波形等有限范围，不是原PDF的验收。

本指南整理时仅核查构建，并用新生成的粗网格做短时6核启动、定时输出、同网格续算和作图验证；不再启动新一轮物理对照。验证记录及准备好的本机算例放在仓库外 `../Run/lunar_manual_20261206/`，正式300秒计算留给用户自行执行。长期算例和解析/单核/6核证据见 [Lunar.md](Lunar.md)，最新屏蔽核分析保存在本地 `../Run/lunar_core_audit_20261206/` 和 `../Run/lunar_green_profile_20261206/`，不随Git发布。

本机准备好的目录还含有 `run.ps1`：在PowerShell中执行 `& '<工作区>\Run\lunar_manual_20261206\run.ps1'` 会使用已生成的6分区网格运行正式300秒基线并自动出图；加 `-PlotOnly` 只对已有正式结果作图。它是本机便利入口，完整可移植步骤仍以上文为准。
