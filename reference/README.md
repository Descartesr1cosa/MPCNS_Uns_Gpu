# reference：CPU 数值与网格预处理源码

`MPCNS_Uns`（CPU 项目）的源码副本，GPU 程序用它生成网格（`mpcns_pre`）、导出 GPU 数据包和做原格式输出（`*_export`）。
这里不保存 CPU 项目的文档、算例模板和 Earth 求解器；Earth 目录只保留网格预处理器需要的检查点转换（`EarthUns/io`、`EarthUns/physics/MHD.h`）。
模型说明见 `MPCNS_Uns` 的 `LunarUns/docs`、`MarsUns/docs`、`docs`；本项目的使用说明在上一级 `docs/` 和 `README.md`。
