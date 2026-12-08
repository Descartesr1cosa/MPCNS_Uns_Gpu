# Mercury GPU CASE

安装器支持 `bash install.sh [安装目录]`：省略路径时为源码目录/run，也可指定其他目录。
CASE、runtime 和 .runtime 位于安装目录；build 固定在源码目录。Python 环境独立准备，由多个算例复用。重复安装保留已有 config.yml / txt，安装本身不运行模拟。
在每个目录内编辑参数，然后运行程序；每阶段也可以运行 ./run.sh。

| 阶段 | 命令 | 输入 → 输出 |
|---|---|---|
| 01_Meshgen | ./mpcns_pre | mesh.txt → geometry/ 基础网格 |
| 02_MercuryRun | ./MercuryUns | 01 网格 → DATA/fields_final.unsb，默认 t=25 |
| 03_MercuryRefine | ./mpcns_pre | 01 网格 + 02 场 → 细网格及 fine_fields.unsb |
| 04_MercuryRunFine | ./MercuryUns | 03 插值场 → GPU 续算，默认目标 t=25.6 |

02/04 的 MercuryUns 是单 GPU 启动器，显示 CUDA float64；不要用 mpirun 启动它。
nproc=1 表示完整单分区，device=0 选择 GPU 0。
物理/数值参数在 02，04 共享它们；两个求解阶段分别拥有 run.txt。

```bash
# 首次细网格运行，先测 200 步：
cd 04_MercuryRunFine
./MercuryUns max_Nstep=200 write_vtk=0
# 决定继续后：
./MercuryUns restart_checkpoint=DATA/final.npz
# 查看有效参数，不运行：
./MercuryUns --dry-run
```

max_Time 是绝对无量纲时间，max_Nstep 是本次最多新增步数。
重复运行需要明确指定 restart_checkpoint 或新 output_dir，程序不静默覆盖已有结果。
DATA/report.json 记录实际终止时间、停止原因、速度、显存和 GMRES；DATA/solution.pvd 是 ParaView 入口。
DATA/latest.npz / final.npz 为原生重启文件；fields_final.unsb 为原程序和加密器可读的场。
使用原生重启时保留 DATA/mercury.bundle 和 case.json。

默认基础网格为 27,648 单元；加密设置参考已有 236 万网格，但新网格数量随粗网格解变化。
236 万单元实测约 8.82 GiB；同类 500 万约 18.16 GiB。
详细参数解释、支持范围及验证记录见源码项目 README.md 和 docs/Parameters.md。

安装程序和原生依赖位于安装目录 runtime/。安装器默认复用当前 Python 环境，也可用 --env-path 指定已有 Conda/venv。
环境只按 environment.yml 准备一次，安装算例不创建环境。启动器记录环境的绝对路径；运行无需手动激活 Conda。
所选环境目录需要保留，建议与源码、build 和临时算例分开。
