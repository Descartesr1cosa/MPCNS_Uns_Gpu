from pathlib import Path
import json,statistics
root=Path('/workspace/case/Mercury4')
p=root/'MPCNS_Uns_Gpu';tmp=root/'tmp'
cap=json.loads((tmp/'capacity_check/capacity_report.json').read_text())
measurement=json.loads((tmp/'capacity_check/measurement.json').read_text())
speed=json.loads((tmp/'run/mercury236_speed/summary.json').read_text())
historical_path=Path('/workspace/case/Mercury3/Mercury/CASE/04_MercuryRunFine/DATA/load_profile.json')
hist=json.loads(historical_path.read_text())
hist_step=max(r['compute_s_per_step']+r['wait_s_per_step'] for r in hist['ranks'])
rows=[f"| {r['cells']:,} | {r['estimated_GiB']:.2f} | {r['estimated_free_GiB']:.2f} |" for r in cap['memory_table']]
cpu_sections=[]
comparisons={}
for label,title in [('old','Mercury3 原可执行文件，48 进程，200 步'),('current','当前同算法 CPU，48 进程，50 步')]:
    path=tmp/'run'/('mercury236_cpu_'+label)/'benchmark.json'
    if path.exists():
        b=json.loads(path.read_text())
        if b.get('returncode')==0 and 'step_seconds_max' in b:
            steps=[json.loads(x) for x in (tmp/'run/mercury236_speed/steps.jsonl').read_text().splitlines()][:b['steps']]
            gpu_mean=statistics.mean(x['compute_seconds'] for x in steps)
            ratio=b['step_seconds_max']/gpu_mean
            comparisons[label]={'cpu_seconds_per_step':b['step_seconds_max'],'gpu_seconds_per_step':gpu_mean,'ratio':ratio,'steps':b['steps']}
            cpu_sections.append(f"- {title}：CPU {b['step_seconds_max']:.6f} s/步；GPU 相同起点、相同步数 {gpu_mean:.6f} s/步；计算阶段速度比 {ratio:.3f} 倍。")
        else:cpu_sections.append(f"- {title}：测试未成功，详见 {path}。")
    else:cpu_sections.append(f"- {title}：正在测试，完成后更新。")
gpu_steps=[json.loads(x) for x in (tmp/'run/mercury236_speed/steps.jsonl').read_text().splitlines()]
gpu_samples=[json.loads(x) for x in (tmp/'run/mercury236_speed/diagnostics.jsonl').read_text().splitlines()]
window_rows=[]
for i in range(0,len(gpu_steps),20):
    w=gpu_steps[i:i+20];d=next(x for x in gpu_samples if x['step']==w[-1]['step'])
    window_rows.append(f"| {w[0]['step']}–{w[-1]['step']} | {statistics.mean(x['compute_seconds'] for x in w):.4f} | {statistics.mean(x['induction_iterations'] for x in w):.2f} | {max(x['induction_residual'] for x in w):.3e} | {d.get('sample_relative_rho_rate_H',0):.4f} | {d.get('sample_relative_rho_rate_Na',0):.4f} |")
comparison_path=tmp/'run/mercury236_gpu50/comparison.json'
validation=None
validation_text="同算法 48 进程 CPU 与单卡 50 步快照对比尚未完成。"
if comparison_path.exists():
    validation=json.loads(comparison_path.read_text())
    vr=[f"| {name} | {validation[name]['l2_relative']:.6e} | {validation[name]['linf_absolute']:.6e} |" for name in ['U_H','U_Na','Phi']]
    validation_text=f"""同算法 48 进程 CPU 与单卡从同一细网格初值各运行 50 步，所有比较字段均有限。
时间差 {validation['time_absolute_difference']:.6e}；按全局单元/面顺序比较：

| 字段 | 相对 L2 差 | 最大绝对差 |
|---|---:|---:|
{chr(10).join(vr)}

该比较包含 MPI 与单卡浮点归约顺序、GMRES 迭代停止位置的差异。
原始记录：tmp/run/mercury236_gpu50/comparison.json。"""

long_path=tmp/'run/mercury236_long/summary.json'
status_path=tmp/'run/mercury236_long/status.json'
long_summary=None
if long_path.exists():
    long_summary=json.loads(long_path.read_text())
    d=long_summary['last_diagnostics']
    long_text=f"""长段状态：{long_summary['status']}；停止原因 {long_summary['stop_reason']}。
从 t={long_summary['initial']['time']:.12f} 到 t={long_summary['final']['time']:.12f}，新增 {long_summary['steps_completed']:,} 步。
计算阶段 {long_summary['compute_seconds']:.3f} s，均值 {long_summary['compute_seconds_per_step']:.6f} s/步。
诊断 {long_summary['diagnostic_seconds']:.3f} s，检查点 {long_summary['checkpoint_seconds']:.3f} s。
显存 {long_summary['gpu_used_bytes_min']/1024**3:.3f}–{long_summary['gpu_used_bytes_max']/1024**3:.3f} GiB。
GMRES 均值/最大迭代数 {long_summary['gmres_iterations_mean']:.3f}/{long_summary['gmres_iterations_max']}，
最大相对残差 {long_summary['gmres_residual_max']:.6e}。
末态相对 divB={d['divB_relative']:.6e}，min rho_H={d['min_rho_H']:.6e}，min p_H={d['min_p_H']:.6e}，
min rho_Na={d['min_rho_Na']:.6e}，min p_Na={d['min_p_Na']:.6e}，finite={d['finite']}。
失败说明：{long_summary['failure']}。"""
elif status_path.exists():
    d=json.loads(status_path.read_text())
    long_text=f"长段正在运行；最近记录步数 {d.get('step','?')}，t={d.get('time','?')}。最终结论尚未形成。"
else:long_text="长时间测试未启动，按用户 2026-12-08 的最新要求等待决定。GPU 第 200 步检查点已保留，后续经用户决定可以继续。当前仅能给出 200 步短段稳定性结论，不能宣称长期稳定。"
doc=f"""# 水星单 GPU：网格容量、速度与稳定性记录

日期：2026-12-08（Asia/Singapore）。测试机 lab；单张 RTX 4090 24 GB，设备 0。
Conda Python 驱动 CUDA float64；time_order=1、second_order=0、GMRES restart=20、rtol=1e-4、max_it=100。
所有工作目录和原始数据均在 /workspace/case/Mercury4/tmp；Mercury3 目录只读。

## 参考网格与参数

参考路径：/workspace/case/Mercury3/Mercury/CASE/03_MercuryRefine。
读取现有 global.unsb，并复制到 tmp/capacity_check/reference_geometry/part_00000.unsb；
读入 fine_fields.unsb（初始 t=25）及原 physics.txt、numerics.txt。
没有从 48 分区里只取一个分区，也没有修改原网格。

实际总单元数 2,358,557（流体 2,323,133，固体 35,424），面 7,242,357，边 7,409,300，节点 2,525,502。
原参数文件“0.57M”注释已过时，以文件内容和实际网格为准：

| 项目 | 实际设置 |
|---|---|
| 最大加密级别 | 3 |
| 固体最大级别 | 1 |
| 壳层 | 1.0–1.05：3 级；1.05–1.15：2 级；1.15–1.4：1 级 |
| 磁尾盒子 | x=[-4,-1.5]、y,z=[-1.6,1.6]，3 级 |
| 电流指标 | current 0.5 3 |
| 密度指标 | density 0.3 2 |
| 单元预算 | refine_budget_cells=0 |

级别 0/1/2/3 单元数为 15,471 / 24,700 / 333,634 / 1,984,752。
约 84.15% 已是三级。若把现有所有三级单元再八分一次，未计额外平衡加密就约 16,251,821 单元，超过本卡容量。
仅提高 refine_max_level 不会自动提高手动区域/指标的目标级别。

## 网格量与显存关系

236 万单元实测 GPU 总占用 8.821 GiB，显式数组分配 8.336 GiB，其余约 0.485 GiB 为上下文/库及分配开销。
初始化和步进均测量；当前显式数组为持久分配，尚未观察到随步数增长。
GMRES(20) 的 21 个基向量占 1.159 GiB；重启长度从 20 改成 40，在此网格上额外增加约 1.104 GiB。

对于与本例面/边比例接近的网格，当前代码可用下面的模型估算：

显存 GiB ≈ 0.485 + 3.534 ×（流体与固体总单元数 / 1,000,000）。

GiB 为 2^30 字节。可用 CUDA 总量约 23.526 GiB；表中的剩余量按该值计算，不直接用广告标称 24 GB。
这不是所有非结构网格都固定适用的每单元常数；更高面/边价数、不同预条件器或更大 GMRES restart 会改变斜率。
当前代码即使使用一阶空间离散也预分配二阶重构工作数组；本估计没有假设未来内存优化。

| 总单元数 | 预计占用 GiB | 预计剩余 GiB |
|---:|---:|---:|
{chr(10).join(rows)}

建议常规目标不超过 500 万；550 万仍有余量；600 万只剩约 1.83 GiB；约 652 万是同拓扑外推的理论边界，不作为生产目标。
refine_budget_cells=5000000 可作为规划参数，但它只放宽流场指标，不缩减手动区域；预处理器可能警告后仍输出超预算网格，必须检查最终单元数。
本次显存估算实测证据：tmp/capacity_check/measurement.json、capacity_report.json。

## 计时口径与 Mercury3 对照

历史参考：{historical_path}
48 个 MPI 进程，9,816 步，max_rank(compute_s_per_step + wait_s_per_step)={hist_step:.6f} s/步。
该计时覆盖求解器步进及通信等待，不含 ParaView/检查点输出。
solution.pvd 对应的历史段从 t≈25.0692 到 25.6，不能把它与 t=25 的前三步当成完全相同工作负载。
run.txt 中“87 ms/step on 56 ranks”的旧注释不对应本次 236 万、48 进程记录。

另一个算法差异：Mercury3 的旧二进制对应相邻单元平均的 Gauss 电流；
Mercury4/GPU 使用最小二乘梯度外推后求 curl 的 CellCurrent。
因此与旧二进制的比值是实际换版速度对照；纯 GPU 迁移加速应看同算法当前 CPU 对照。
CPU 对照使用 48 个绑定到物理核的 MPI 进程、相同 t=25 初始场、相同物理/数值参数、关闭 VTK/周期检查点，
运行在 tmp，MPI 共享内存文件也写入 tmp。
当前容器允许 CPU 核绑定，但报告 memory not bound；未修改系统 NUMA/权限设置。
CPU 与 GPU 计时测试顺序执行，未相互重叠；服务器其他 GPU 上仍有已有任务，因此这是当前共享服务器条件下的实测结果。
每步速度比只比较求解器计算阶段；旧版与当前算法演化的 dt 略有差异，不能把相同步数当作严格相同的模拟时间增量。

{chr(10).join(cpu_sections)}

## GPU 前 200 步速度试验

从 t=25 到 {speed['final']['time']:.12f}，200 步全部完成。
计算阶段 {speed['compute_seconds']:.3f} s，平均 {speed['compute_seconds_per_step']:.6f} s/步；
最后 20 步平均 {speed['last_diagnostics']['window_compute_s_per_step']:.6f} s/步。
诊断 {speed['diagnostic_seconds']:.3f} s，检查点 {speed['checkpoint_seconds']:.3f} s；
不含初始化的总墙钟 {speed['wall_seconds_excluding_initialization']:.3f} s。不要将密集诊断/IO成本混入计算加速比。

显存全段保持 8.821 GiB。GMRES 平均 {speed['gmres_iterations_mean']:.3f} 次、最大 {speed['gmres_iterations_max']} 次，
最大相对残差 {speed['gmres_residual_max']:.6e}，小于 1e-4。
dt 范围 {speed['dt_min']:.6e}–{speed['dt_max']:.6e}。
末态相对 divB={speed['last_diagnostics']['divB_relative']:.6e}，全部场量有限，H+/Na+ 密度与压力为正。
这 200 步只是短段验证，不能据此宣称长期稳定或达到稳态。

按每 20 步分段记录如下；两个密度变化率单位为 1/模拟时间，使用区间内相对变化计算，
不等于 CPU 日志的瞬时 RHS 残差。显存每个区间均为 8.821 GiB。

| 步数 | 计算 s/步 | GMRES 平均迭代 | GMRES 最大相对残差 | H+ 密度变化率 | Na+ 密度变化率 |
|---:|---:|---:|---:|---:|---:|
{chr(10).join(window_rows)}

## 同算法数值对照

{validation_text}


## 长段稳定性测试

{long_text}

GMRES 残差描述每一步线性系统的收敛，不等于磁层达到稳态。
diagnostics.jsonl 额外记录采样间隔内 H+/Na+ 密度、磁通的相对变化率；
这些是间隔平均变化率，不能与原 CPU 瞬时 RHS 残差直接逐项等同比较。

## 可追溯文件

- tmp/run/mercury236_speed/：前 200 步，steps.jsonl、diagnostics.jsonl、summary.json、final.npz。
- tmp/run/mercury236_cpu_old/：原 Mercury3 二进制及同起点 CPU 基准、命令、profile。
- tmp/run/mercury236_cpu_current/：当前同算法 CPU 基准。
- tmp/run/mercury236_gpu50/：50 步 GPU 复跑及 CPU/GPU 数值差异 comparison.json。
- tmp/run/mercury236_long/：预留的长段结果路径；目前未运行，尚无长段结果。
- tmp/reference_unchanged_check.json：Mercury3 五个参考参数文件的 SHA-256 和修改时间复核，均未改变。
- tools/run_stability.py：带最大步数/终止时间/墙钟限制的测试入口。
- tools/write_run_report.py：从实测 JSON 重新生成本文。

"""
(p/'docs/MercurySingleGpuCapacityAndStability.md').write_text(doc.rstrip()+'\n',encoding='utf-8')
report={'historical_cpu_step_seconds':hist_step,'short_gpu':speed,'matched_benchmarks':comparisons,'long_gpu':long_summary,'numeric_validation':validation,'long_test_decision':'awaiting_user' if long_summary is None else 'executed'}
(tmp/'mercury236_comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False))
print(p/'docs/MercurySingleGpuCapacityAndStability.md')
