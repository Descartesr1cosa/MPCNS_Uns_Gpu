# Earth 检查点、局部加密插值与续算

2026-12-05：Earth 已接入与 Mercury 相同的操作链路：`fields_final.unsb` → `mpcns_pre task=refine` → `fine_fields.unsb` → `EarthUns init_fields=...`。字段语义和验证为 Earth 专用；不能读取 Mercury/Mars/Lunar 的检查点。此功能为离线网格加密续算，不是运行中的动态 AMR。

## 1. 保存与同网格重启

Earth 默认 `write_fields: true`，在正常结束、步数/墙钟上限及求解器可捕获的数值失败时保存最后有效状态到 `output_dir/fields_final.unsb`。`restart_step: 10000` 可每隔 10000 个累计步数额外保存，默认 0 只在结束时保存。进程被调度器强制杀死时只能使用最近已写完的检查点。

文件先写入同目录临时文件并读回检查，再原子替换原检查点。I/O 错误会在 MPI ranks 间同步。检查点按全局实体编号保存，可用不同分区数读取；目标几何必须与文件匹配。验证包含节点坐标、带方向的拓扑、全局编号、边界名称、材料、模型版本、参考单位、gamma、偶极强度和倾角。

同网格续算：保留原运行物理参数，使用新的输出目录，并添加：

```yaml
init_fields: ../previous/solution/fields_final.unsb
geometry_dir: ../previous/geometry
output_dir: solution
earth_end_time_s: 7200
max_Nstep: 800000
write_fields: true
restart_step: 10000
```

`earth_end_time_s` 是**绝对物理终止时间**；若检查点为 3600 s，上例继续到 7200 s。`max_Nstep` 是本次调用允许的**新增步数**，日志及 VTK 文件名继续累计步数。`earth_wall_limit_s` 仍是本次调用的墙钟上限。时间采样从检查点之后的下一个绝对采样时刻开始，避免把初始采样时间错误重置为 0。

重启保留局部一阶回退的剩余步数，以恢复相同推进状态。守恒收支、拒绝步计数和时间变化历史从新分段重新建立；`run_status.txt` 记录 `segment_start_time_s`、`segment_steps`、`restart_source` 和 `budget_scope=current_segment`。加密造成的场转移收支单独记录，不混入时间推进的守恒误差。不要把不同分段的累计通量直接拼接。

## 2. 加密插值续算

先用新版 EarthUns 生成粗网格检查点。在新的细网格工作目录中准备 `refine.yml`，可参考 [模板](../EarthUns/cases/refine_restart.yml)。示例：

```yaml
task: refine
coarse_dir: ../coarse/geometry
coarse_fields: ../coarse/solution/fields_final.unsb
output_dir: geometry
proc_num: 28
partition_method: rcb
write_vtk: true
refine_max_level: 3
refine_balance_2to1: true
refine_spherical_snap: false
refine_prolong_linear: false
refine_region_1: box 7 -12 -12 18 12 12 2
refine_region_2: box -30 -10 -3 -6 10 3 2
# 可选，位置应结合粗网格的结构诊断调整
refine_region_3: box 9 -4 -4 16 4 4 3
```

```bash
/path/to/build/Preprocess/mpcns_pre refine.yml
```

生成的 `geometry/fine_fields.unsb` 携带粗解物理时间和累计步数。在复制的粗网格物理配置中修改：

```yaml
nproc: 28
geometry_dir: geometry
init_fields: geometry/fine_fields.unsb
output_dir: solution
earth_end_time_s: 7200
max_Nstep: 800000
```

随后在集群分配的 28 核作业内，用原有 MPI 启动命令运行 `EarthUns run.yml`。可以改变输出频率、CFL、空间重构和太阳风边界参数；单位、gamma 和固定偶极必须与检查点一致。

现有八叉树加密器以原始六面体网格为输入，一次可生成多级非共形网格。不要把已经含挂节点多面体的输出再次作为八叉树输入；它不是通用的重复动态重加密接口。`refine_budget_cells` 只会放松指标阈值，不会缩小手动区域，资源预算应另行检查实际单元数。

## 3. 场语义与守恒、正性

关键字段如下，数值均使用检查点所记录的 Earth 无量纲单位：

| 字段 | 内容 |
|---|---|
| `U_Earth` | 单元守恒量 `[rho, rho*ux, rho*uy, rho*uz, E1]` |
| `B` | 面上的**扰动磁通**，不含固定偶极背景 |
| `_time` | 无量纲物理时间，乘 `L/V` 得到秒 |
| `_earth_step` | 累计已接受步数 |
| `_earth_model` | 版本、L、V、n、gamma、偶极参数、正性阈值 |
| `_earth_mesh` | 分区无关的网格身份信息 |
| `earth_first_order_age` | 局部回退剩余步数 |
| `rho, p, B_cell, J_cell` | 无量纲加密指标；磁场为总场，电流取扰动场的旋度 |

磁通采用现有 `transfer_B`：保持粗面子面磁通之和，并对内部面投影，保持子单元无散。固定偶极背景由新网格重新计算，不当作演化场插值。

默认对守恒量作分片常数插值；`refine_prolong_linear: true` 启用受限线性插值。如果球面投影改变子单元总体积，会按体积比例修正，保持每个父单元的质量、三分量动量和 E1 **积分**。这比直接复制单元平均值多了一项几何修正。

CT 插值后的扰动磁能可能使直接复制的 E1 对部分子单元产生负热压。此时只在该父单元内部重新分配已有的 E1：先扣除各子单元动能和扰动磁能，再按体积分享可用热能；不增加父单元总能量或质量。调整过的子单元启用 8 步局部一阶回退。受限线性插值不能满足正性时先回退到常数插值。若现有 E1 连满足磁能、动能和正压下界都不够，则明确报错并拒绝输出可续算场；不会通过补能或补密度掩盖问题。

预处理日志输出五个守恒积分误差、无散误差、粗面磁通差、最小密度/压力、最大父子总体积变化、能量重新分配及线性回退的父单元数。`_earth_transfer` 元数据依次保存：版本、五个积分误差、最大体积变化、无散误差、最小密度、最小压力、能量调整父单元数、线性回退父单元数。

## 4. 验证与适用限制

2026-12-06 更新：三层网格的 98.73 s 负压缺陷已通过内部非四价边的 CT 处理修复，59,007 单元算例的 90→180、60→180、60→120→180 s 三条路径均通过，零拒绝、零非守恒补能；连续与分段运行的最终检查点逐字节一致。最新结果、11 项回归及适用限制见 [EarthNonconformalCT.md](EarthNonconformalCT.md)。本地仓库是维护与提交来源，云端为调试副本。下文 60→90 s 数值记录属于修复前的短程验证，保留用于对照。

`test_earth_restart_np1/np2` 覆盖：检查点精确恢复、重启后与连续推进的一致性、1 rank 写入后更换 MPI 分区、绝对采样时间、分段步数上限、原子覆盖、2/3 层非共形加密、常数/线性插值、五个守恒积分、正性、无散、热能重新分配、无法满足能量预算时的拒绝，以及错误单位、错误网格、缺失/截断字段、单 rank I/O 失败的同步退出。

完整命令行验证：

```powershell
python EarthUns/tools/verify_restart.py --work ../TEMP/earth_restart_verify_new `
  --mpiexec 'C:/Program Files/Microsoft MPI/Bin/mpiexec.exe'
```

默认用 3000 单元、北向 IMF、径向 q=6 初态、hybrid/MUSCL/contact CT，先由 1 rank 运行到 60 s，再分别加密 2 层/局部 3 层，由 2 ranks 续算到 90 s。每阶段墙钟上限 90 秒，子进程超时 120 秒。`--panel 3/5/7` 可选择基础网格，`--spherical-snap` 可额外测试会移动节点的球面投影；不是所有组合都已通过长期推进。

本次实测默认组合通过：2 层为 39,939 单元，局部 3 层为 59,007 单元，两者都从 60 s/第 491 步续算到 90 s。3 层运行最终第 1002 步，新增 511 步，没有拒绝步，最小无量纲压力约 0.001635；最终相对 divB 为 6.32e-14，质量/E1 分段收支误差分别约 −5.76e-15、7.08e-15。证据在 `TEMP/earth_restart_medium/verification.json`。单/双进程检查点测试、原有 Earth 回归、I/O 和网格加密测试通过。Mercury 的 Windows CTest 命令仍含 OpenMPI 专用选项，按已有平台说明去除这两个选项后，原 `test_solver` 单进程回归通过。

修复前保留的失败：648 单元极粗网格运行到 60 s 后，较大范围加密的试验在约 66–70 s 触发负压拒绝；相同细网格直接冷启动也在约 6.82 s 失败，而原粗网格同网格重启能正常到 90 s。该组合尚未用最新内部边 CT 修复重新验收，不能自动归入已解决范围，也不能用“插值瞬间正压且守恒”证明后续演化稳定。失败时保留最后有效检查点并非零退出；相关数据在 `TEMP/earth_restart_extended*` 和 `TEMP/earth_restart_preserve_geometry`。没有修改求解器的压力/密度来强行通过。

新功能不使已有的全球稳态、边界位置或网格收敛自动成立。2026-12-05 集群旧版产生的 VTK/CSV 只含单元场，没有完整 CT 面磁通；它们不能无损还原本检查点。需要用新版重新生成一次粗网格检查点，之后才能可靠地加密续算。
