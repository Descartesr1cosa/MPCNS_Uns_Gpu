# LunarUns

月球单流体 Hall-MHD：外部太阳风、吸收月面、月内径向电导率与电阻感应，支持变来流和同网格续算。

- **自己跑算例**：[运行指南](docs/RunLunar.md)。以 Windows 本地 6 核、8,856 单元、IMF 2→12 nT 为例，包含编译、生成网格、计算、续算、作图和结果检查。
- **模型与修复历史**：[Lunar.md](docs/Lunar.md)。电流/隐式 Hall 面重构和月内电阻几何修复已保留；历史试验的时间和参考图不能混用。
- **参数模板**：[`case_template/Lunar`](../case_template/Lunar)，分区参数在 [`case_template/common/partition.txt`](../case_template/common/partition.txt)。复制到仓库外 `../Run/` 后运行。

当前可重复运行的是本地模型基线，尚未完整复现 Yi Siqi 参考 PDF 的屏蔽核收缩、V 形增强带和尾迹环。模板的 `sigma(0.97R)=0` 是历史绝缘外层假设，与后来确认的原表 `Conductivity=inf` 含义不一致；原外层的实际插值和介质处理仍未确定。运行指南明确保留这个模型差异，没有把基线称为参考模型的最终复现。
