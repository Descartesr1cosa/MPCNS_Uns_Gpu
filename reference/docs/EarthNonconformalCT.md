# Earth 内部非共形 CT 修复与版本维护

2026-12-06。本地仓库是源码、测试和说明的维护及提交来源；云端 `/workspace/case/Mercury3/Earth` 是调试部署副本。云端定位出的修复经差异核对后回收到本地，再从本地构建、验证和部署。版本库仅保存源码、测试、输入模板、说明与精简验证摘要；构建产物放在忽略的 `build/` 中，运行临时文件、日志、检查点和计算场数据放在仓库外 `Run/`。

## 1. 已合入的修复

旧版三层加密算例有 59,007 个单元，在 `98.728689320425062 s`、第 1166 步发生负压。故障单元 `gid=21577` 位于约 `(12.2231,-4.52961,4.52961) R_E`，是 2:1 粗细交界上的九面单元。中途重启和连续推进在相同位置失败，最终检查点完全一致，排除了读盘操作引入该问题。

原 contact CT 的 `2 × 面平均电场 − 单元平均电场` 构造假设四个方向扇区。直接用于内部 T 形边时，其几何权重和横向耗散不再满足这一假设。流体降阶到 LLF 仍沿用原 CT 构造，因而不能消除压力耗尽。

现在在固定网格初始化时检查内部边的面星和单元星：

- 两者均为四价的内部边继续使用 contact CT。
- 其他内部边使用几何加权电场和横向 LLF 补偿，系数为 `0.5`。
- 物理边界边保留原 contact/边界处理；缺少外部单元不等于存在挂节点。
- `weighted` 模式仍使用用户配置的 `earth_uct`。`contact` 的内部非四价边处理自动启用，无需修改旧算例参数。

该规则也覆盖 cubed-sphere 基础网格中三块相交的内部三价边。实际网格有 19,160 条内部边采用此处理。owned edge 的完整星形邻域与全局网格逐条核对，192,160 条边没有拓扑或边界分类差异。

共享边仍只有一个 owner 计算 EMF，然后通信并取离散 curl；共享面的 CT Poynting 能流及边界收支保持原结构。没有修改压力/密度下限、CFL 或太阳风参数，也没有开启非守恒能量同步。`run_status.txt` 的 `ct_nonconformal_policy` 标明实际策略。

源码为 [EarthSolver.cpp](../EarthUns/driver/EarthSolver.cpp)、[EarthSolver.h](../EarthUns/driver/EarthSolver.h)；回归为 [test_earth_nonconformal_positivity.cpp](../EarthUns/tests/test_earth_nonconformal_positivity.cpp)。

## 2. 云端最终验证

GCC 13.3.0、OpenMPI 5.0.11、2 MPI ranks；基础网格 3,000 单元，局部三层网格 59,007 单元。北向 IMF、径向 q=6 初态、hybrid/MUSCL/contact CT、守恒 CT 能量通量，`earth_ct_energy_sync=false`。

| 路径 | 最终累计步数 | 最终最小密度（无量纲） | 最终最小压力（无量纲） | 拒绝步 |
|---|---:|---:|---:|---:|
| 旧版 90 s 检查点 → 180 s | 2540 | 0.1049170465 | 0.0026113026 | 0 |
| 加密后的 60 s 状态 → 180 s | 2522 | 0.1045585169 | 0.0025709999 | 0 |
| 60 → 120 → 180 s 中途重启 | 2522 | 0.1045585169 | 0.0025709999 | 0 |

全路径最大相对 divB 为 `5.26695e-14`，最大质量收支误差为 `1.30566e-14`，最大 E1 收支误差为 `1.04458e-14`，非守恒同步量为零。连续推进和在 120 s 中途重启的最终检查点逐字节一致，SHA-256 为：

```text
6f2756978e849ad44b87fa741ea953e3b2593e1391176b0a9166e939d0f929fd
```

11/11 回归通过。新增测试采用 71 单元的 2:1 网格、低 beta 圆偏振 Alfvén 波：旧版单/双 MPI 均在第 7 步、无量纲时间 `0.0303466796875` 失败；修复版均推进 50 步至时间 1，零拒绝，最终最小压力约 `5.84e-4`。逐单元守恒量和逐面磁通与独立串行参考相差约 `9e-16`。普通未加密网格上的原版可以通过该测试，故该回归能直接检出加密界面的缺陷。

可提交的精简证据与来源哈希见 [EarthNonconformalCT_20261206.json](validation/EarthNonconformalCT_20261206.json)。本地完整下载快照在工作区 `TEMP/earth_cloud_sync_20261206/`，包含原始报告、失败对照、日志、调试脚本、源码快照和 Linux 可执行文件；该目录不属于仓库提交内容。

## 3. 本地构建与复查

当前构建目录为仓库内未跟踪的 `build/`，实际算例及结果放在仓库外的工作区 `Run/`。2026-12-06 整理时，文中的历史 `TEMP/earth_*` 和 `TEMP/mpcns_check` 已整体移至同名 `Run/` 子目录，历史日志中的路径仍按运行时原样保留。旧构建仅归档，不能直接作为搬迁后的可用构建。Windows 使用现有 MinGW/MS-MPI，详见 [WindowsRun.md](WindowsRun.md)。限制为串行构建、顺序测试、每个 MPI 测试至多两个 ranks：

本地同步后已重新构建并实测：11/11 回归通过，耗时 38.85 s。新的 `--slices-only` 入口也已用本地已有 2,100 单元快照验证，XY/XZ 各得到 280 个有效多边形，压缩包校验通过。该切面冒烟测试不替代上节的云端 180 s 物理算例验证。

兼容性复查：MercuryUns、MarsUns、LunarUns、Common 和底层网格/通信库相对原 Git HEAD `c1c70c4` 无修改。三个旧模型的单/双 rank 回归共 6/6 通过；以同一编译器和共享库重新构建该 HEAD 的预处理器，与当前版本比较三个模型的网格生成、无场加密、常数/线性插值，共 12 组、90 个输出文件逐字节一致。新增 Earth 插值只由 `_earth_model` 或 `U_Earth` 字段触发；非 Earth 路径的行为变化是重复字段名改为报错。验证使用缩小网格和一层局部加密，未重跑旧模型的生产规模长时间模拟；原始日志保留在工作区 `TEMP/earth_compatibility_20261206/`，不随代码提交。

```powershell
cmake --build build --parallel 1 --target EarthUns mpcns_pre test_earth test_earth_restart test_earth_nonconformal_positivity test_io test_refine_spec test_refine_mesh
ctest --test-dir build -j1 --output-on-failure -R '^(test_earth.*|test_io|test_refine_spec|test_refine_mesh)$'
```

先用 [verify_restart.py](../EarthUns/tools/verify_restart.py) 在新的工作目录生成粗网格检查点并验证两层/三层加密。该脚本默认验证 **60→90 s**；它不会自动执行本页的 180 s 长程测试。

长程复查时，以生成的 `level3/run.yml` 为物理参数基线，在新目录中设置：

```yaml
nproc: 2
geometry_dir: ../level3/geometry
init_fields: ../level3/geometry/fine_fields.unsb
output_dir: solution
earth_end_time_s: 180
earth_wall_limit_s: 480
max_Nstep: 10000
write_fields: true
restart_step: 500
```

`fine_fields.unsb` 是 60 s 的加密插值结果；若使用 `../level3/solution/fields_final.unsb`，则从已完成短程运行的检查点继续。比较连续/分段运行时，两条路径必须使用相同起点、物理和数值参数；先到 120 s 的分段路径再读取自身检查点到 180 s。所有输出使用新目录，保留失败对照。

## 4. XY/XZ 后处理

云端已验证的几何切面脚本现归入 [earth_postprocess.py](../EarthUns/tools/earth_postprocess.py)。它依赖 NumPy、SciPy、Matplotlib、VTK；云端既有 `ML` conda 环境具备这些包。程序用平面/多面体相交保留原单元物理量，删除平面经过挂节点边产生的零面积交点，不对有效数据平滑。

算例目录应包含 `run.yml` 及 `solution/run_status.txt`、最终 `earth_XXXXXXX.pvtu` 和其各 rank 的 VTU。仅导出切面：

```bash
python EarthUns/tools/earth_postprocess.py --run /path/to/case --repo . --slices-only
```

输出为 `postprocess/xy_xz_results.zip`，包含 PNG、VTP、Tecplot 和压缩 CSV。省略 `--slices-only` 时还分析现有历史 CSV；历史不足会报告未满足稳态验收。若原运行只输出检查点，可在新输出目录读取该检查点，将终止时间设为检查点时间、打开 `write_vtk`，进行零步导出后再切割。

## 5. 已知限制

- 180 s 的通过只覆盖本页算例和回归，不等于长期稳态、磁层顶位置或网格收敛验证。
- 空间变化偶极背景下，更极端低压力的自由流诊断在原版和修复版中仍会失败；离散自由流平衡和一般正性仍需改进。
- 物理边界上的真正挂节点保留原处理，不属于本次内部边修复的验证范围。
- 对早期 648 单元极粗网格的失败不能自动宣称已修复；需用当前版本另行复验。
- 离线加密器从原始六面体网格生成多级网格，不支持对已含挂节点的输出反复动态 AMR。旧版仅有单元 VTK/CSV 的结果也不能无损还原 CT 面磁通检查点。
