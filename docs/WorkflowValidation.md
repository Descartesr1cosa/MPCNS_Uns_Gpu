# 四阶段安装与使用流程验证

日期：2026-12-08（Asia/Singapore）；lab，Conda Mercury Python，GPU 0，CUDA float64。

## 已通过

| 检查 | 结果 |
|---|---|
| 完整安装、构建与四阶段目录 | 成功；安装不自动运行 |
| 默认基础网格 | 实际 27,648 单元（流体 22,464，固体 5,184）；拓扑/几何检查通过 |
| 01 → 02 → 03 → 04 小网格流程 | 1,152 → 2,391 单元；加密、场插值、细网格续算成功 |
| 原生重启 | 4+2 步与连续 6 步，时间、U_H、U_Na、Phi、correction 逐位一致 |
| 换输出目录原生重启 | 6+1 步与连续 7 步逐位一致 |
| 细网格续算时间 | 初始 t=0.14637826265261378，3 步后 t=0.17390999459465017 |
| ParaView 输出频率 | 检查点不额外触发 VTK；时间序列为全局步 0、3、4、6，引用文件均存在 |
| write_vtk=0 / write_fields=0 | 分别关闭对应的 ParaView / 原格式入口文件 |
| 重复安装 | 用户参数修改的 SHA-256 保持不变 |
| 已有输出保护 | 不指定 restart_checkpoint 时拒绝覆盖已有 DATA |
| 不兼容原生重启 | 修改 CFL 后拒绝恢复原 bundle |
| 路径与模式约束 | tmp 外输出、nproc=2、time_order=2 明确拒绝 |
| 错误检查点 | 0 步失败退出，保留原始错误与 summary.json |
| 旧 prepare/run/convert CLI | 成功；CPU/GPU 3 步时间一致，最大相对 L2 差 1.92e-16 |
| CPU 参考源码 | SOURCE_MANIFEST.json 中 130 个文件 SHA-256 未改变 |

完整机器记录：[Workflow.json](../validation/Workflow.json)、[LegacyCompatibility.json](../validation/LegacyCompatibility.json)。
小网格原始目录：`/workspace/case/Mercury4/tmp/workflow_test_1796663447970233609`。其他兼容测试与默认网格日志在 `tmp/workflow_compatibility.json` 和 `tmp/workflow_smoke`。

## 重复验证

```bash
cd /workspace/case/Mercury4/tmp
bash ../MPCNS_Uns_Gpu/install.sh --skip-build
/workspace/software/miniconda3/envs/Mercury/bin/python -B ../MPCNS_Uns_Gpu/tools/test_workflow.py
```

每次测试生成新的 tmp/workflow_test_* 目录，不改已安装算例。
只使用小网格短步验证接口；236 万单元的长时间测试没有启动。
已验证的 CUDA 数值内核没有因本次整理而改变；格式适配器增加 write_vtk 控制，旧 convert 入口仍默认导出 ParaView。
