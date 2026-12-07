# 地球全球磁层与电离层耦合调研及发展路线

日期：2026-12-05。目标已确定为**全球磁层结构与磁层—电离层耦合**。本文保留初次调研时的架构分析与长期建议。后续已新增 `EarthUns` 单流体 MHD 基线并完成小测试和两种 IMF 的短启动，详见 [开发记录](EarthDevelopment.md)；电离层模块及完整全球验证仍未实现。下面关于旧分支的缺口分析不应读作 Earth 新实现的状态。

**建议保留 MPCNS_Uns 的非结构复形、CT、局部加密和 MPI 基础，建立经过验证的单流体地球 MHD 分支，再增加薄壳电离层双向耦合。** 第一阶段把研究问题放在太阳风驱动、电离层电导和磁层对流的相互作用上。多离子外流、环电流动力学和局部动理学可在这个基线上逐项扩展。

## 1. 目前主流模型怎样处理地球磁层

### 1.1 全球流体模型通常是耦合系统

SWMF/Geospace 的基本组合是 BATS-R-US 全球磁层、RIM 电离层电动力学和 RCM 内磁层；不同区域采用不同模型并交换边界和状态信息。其关键架构经验是把全球流体响应、电流闭合和热粒子压力分工处理，而不是让一个全球 MHD 求解器承担所有尺度的物理。[Gombosi et al., 2021](https://arxiv.org/html/2105.13227v1)。

| 路线或模型 | 主要方法与耦合 | 对当前程序的启示 |
|---|---|---|
| SWMF / BATS-R-US | AMR 的扩展 MHD，配合电离层和内磁层模块；可选多流体、Hall 等方程组 | 借鉴模块接口和验证层次；不把所有扩展物理设为首版必需功能。[Gombosi et al., 2021](https://arxiv.org/html/2105.13227v1) |
| LFM → GAMERA / MAGE | 非正交曲线网格有限体积、高阶重构、CT；MAGE 中结合 REMIX、电导模型和 RCM 等组件 | 与本项目“面磁通、边电场”的离散位置最接近，值得重点比较 EMF、几何一致性及内边界处理。[Zhang et al., 2019](https://arxiv.org/abs/1810.10861)、[NASA MAGE 说明](https://ccmc.gsfc.nasa.gov/models/MAGE~1.0/) |
| OpenGGCM | 全球电阻 MHD，与电离层电势及热层—电离层模型耦合 | 电离层反馈是全球对流的组成部分，不是输出后的附加诊断。[NASA OpenGGCM 说明](https://ccmc.gsfc.nasa.gov/models/OpenGGCM~5.0/) |
| GUMICS | 全球 MHD—电离层耦合；GUMICS-5 已开展跨多太阳活动年的长时间统计模拟 | 稳健的输入、批量运行、诊断和数据管理同样决定模型能研究什么。[Honkonen et al., 2022](https://arxiv.org/abs/2112.01864) |
| PPMLR-MHD | 分片抛物重构与 Lagrangian-remap，内磁层与薄壳电离层双向映射 | 国内相关研究可作为电导敏感性和磁层对流的对照。[Zhu et al., 2024](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2024JA032607) |
| MagPIE | 在 PLUTO 的全球电阻 MHD 上增加电离层模块，研究 FTE 的电离层响应 | “已有 MHD 程序 → 独立电势求解器 → 双向耦合”的路径最接近本项目下一步。[Paul et al., 2023](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JA031718) |

MAGE 是系统名称，GAMERA 是其中的 MHD 求解器，不能把两者等同；也不能假定每篇 MAGE 论文都启用了完全相同的 RCM、TIE-GCM 或电导配置。CCMC 当前页面介绍的模型组件及其适用限制，和具体论文的运行配置应分别核对。[NASA MAGE 1.0](https://ccmc.gsfc.nasa.gov/models/MAGE~1.0/)。

MagPIE 适合借鉴耦合步骤，但该论文的磁场散度处理采用 GLM，不能把它的边界实现直接视为与本程序 CT 兼容。需要按本项目的面磁通和边 EMF 重新设计接口。[Paul et al., 2023](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JA031718)。

### 1.2 近年的重点不只是提高全球网格分辨率

电离层反馈、介观结构、粒子沉降与电导、跨数据集验证是重要方向。Yin 等对一个 Carrington 周期进行 MAGE 统计验证，同时比较 FAC、极冠电势、焦耳加热和 Poynting 通量；这比仅展示某时刻的磁力线更能检验耦合模型。[Yin et al., 2024](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2023SW003749)。

动理学方面，一条路线是 Vlasiator 的全球 hybrid-Vlasov：离子分布函数与流体电子共同演化，其 2025 年论文加入了高度积分电离层。另一条路线是 MHD-AEPIC：大部分区域用流体模型，必要区域使用可变化的 PIC 子域。这些都比当前程序增加一个 Hall 项复杂得多。[Ganse et al., 2025](https://gmd.copernicus.org/articles/18/511/2025/)、[Shou et al., 2021](https://arxiv.org/abs/2108.05425)。

2026 年的 GAMERA-OP 工作继续强调 CT、几何一致的高阶重构、背景场分裂和可选半相对论修正。这里引用已核验的作者预印本，不把它等同于已经验证的地球 M-I 完整系统。[Luo et al., 2026](https://arxiv.org/abs/2602.12307)。

对本项目的判断是：**先把全球 MHD 与电离层电流闭合做准确，科学收益和实现跨度更匹配当前基础。** 全局 hybrid-Vlasov/PIC 需要新的相空间或粒子系统、电子闭合、噪声与尺度控制以及不同的并行设计，不适合作为当前低进程预算下的首项扩展。

## 2. 当前代码的可复用能力和实质缺口

下面的判断来自源码；仓库文档中较大算例的历史结果，不等于本机已重新验证。Windows 本轮只验证了小网格短算例，详见 [WindowsRun.md](WindowsRun.md)。

| 方面 | 当前实现 | 发展为地球模型时的处理 |
|---|---|---|
| 拓扑与磁通 | `src/uns/complex`、`Common/induction/Faraday.*`，通过面—边关联更新磁通 | 保留。新的内边界和耦合电场也必须以边 EMF 进入 CT |
| 网格 | 立方球壳、偏心椭球、非共形局部加密 | 可用于挖去近地内部区域的地球网格；弓激波、磁层顶、尖点和磁尾需针对性加密 |
| 加密流程 | `src/uns/refine` 有粗细转移，当前主要为离线加密后续算 | 首版足够；不能称为已具备演化过程中的动态 AMR |
| MPI | `src/uns/comm/Exchanger.*` 有实体通信与边装配 | 保留，新增边界 EMF 也按 owner 规则装配 |
| 背景场 | `MercuryUns/initial/Initial.cpp::set_background` 用离散矢势生成偶极面磁通，并加入静态 IMF | 可抽取偶极场部分；时变太阳风不能照搬“IMF 属于静态背景”的假设 |
| 流体通量 | `Common/physics/Euler.h`、`Common/fluid/FluxRHS.cpp` 是每组分 Euler/Rusanov 通量 | 需要审查与磁力源项、CT 的一致性和总能量收支，或为 Earth 单独实现标准保守 MHD 通量 |
| 组分 | Mercury 固定 `U[2]`，公共 `Scales/Config` 含 H/Na 专用字段；Mars、Lunar 有各自驱动 | 不能简单重命名 Na 为 O 就获得地球多离子模型；首版用清楚定义的单流体状态 |
| 电磁边界 | `BoundaryInfo` 中主要是壁面零 EMF、太阳风 EMF、自由边 | 需要新的电离层电势驱动边界；壁面零 EMF 不是地球电离层闭合 |
| 隐式感应 | 线性化 Hall/电阻 GMRES，真实 Hall 路径在 `ImplicitInduction` | 可保留为后续选项；首版可关闭磁层 Hall 项，但电离层 Hall 电导是另一物理量 |
| 时间推进 | 实时间推进与局部伪时间稳态模式并存 | 时变太阳风和耦合延迟必须使用实时间；不能把伪时间步当作实际传播时间 |
| 输入输出 | 常量太阳风配置、VTK、全局重启场 gather 到 rank 0 | 增加时间序列驱动和虚拟观测；大规模时再处理 root 内存与输出瓶颈 |
| 电离层系统 | 尚无电导、电势 PDE、场线映射和耦合调度 | 这是首阶段主要新增工作 |

### 2.1 数值基础先于复杂物理

`Euler.h::to_cons()` 的第五个量是热能加动能，`rusanov()` 的耗散速度使用声速；`MercurySources.cpp` 另加入洛伦兹力和做功，感应方程独立更新。这是一种流体—电磁分开处理的实现，**不能仅凭它通过了现有波动与 CT 测试，就认定已经满足标准总能量保守 MHD 在强激波下的所有要求**。这也不是已经证明现有方案错误，而是 Earth 分支需要明确核算的缺口。

首版建议增加独立的单流体 `IdealMHDState/MHDFlux` 路径，状态和通量明确包含磁应力及磁能；从 fast-magnetosonic 波速的稳健通量开始，通过验证后再评估 HLLD 等低耗散选项。若继续使用现有源项分裂，也应推导离散能量交换并证明它在弓激波、低 β 和强背景场下的收敛性。不能只把 Euler 的声速替换成快波速度，就宣称完成了保守 MHD 通量。

保留 CT 是合理的：它控制离散散度，但并不自动保证能量守恒、压力正性或真实重联率。GAMERA 所采用的高阶重构、几何度量和 CT 共同构成方法，不能把其中的高阶公式直接移植到任意多面体上。[Zhang et al., 2019](https://arxiv.org/abs/1810.10861)。

### 2.2 地球参数不能沿用水星表面的物理解释

建议第一版在地心数个地球半径处设置人工内边界，挖去内部，不保留水星固体壳电阻、Na 外逸层，也不照搬月球吸收表面。该内边界代表与未解析近地空间及电离层的连接，并不代表真实地表。全球模型常把 MHD 内边界和电离层薄壳分开放置，再沿场线交换电流和电势。[Merkin & Lyon, 2010](https://agupubs.onlinelibrary.wiley.com/doi/abs/10.1029/2010ja015461)。

建议从固定倾角偶极开始，令固定背景为偶极场，太阳风 IMF 作为外边界驱动和演化场处理。若允许背景场随时间变动，必须在分裂方程中计入对应时间导数，避免人为改写整个计算域磁场。偶极区电流计算还要检查离散背景场的残余旋度，防止它污染 FAC。

内磁层强场导致快波速度大、时间步小。先通过内边界位置、合理分辨率和正确时间步控制处理；需要进一步加速时，再研究有完整方程依据的 Boris/半相对论修正。不能仅调高 CFL 或抬高波速计算中的密度下限来宣称解决了稳定性问题。后者必须单独检查质量、压力及传播速度的影响。[Luo et al., 2026](https://arxiv.org/abs/2602.12307)。

### 2.3 重联闭合会影响全球耦合结果

首版即使以宏观结构为目标，也必须记录开放磁通从何而来。理想 MHD 计算中的磁层顶/尾部重联可能由数值耗散产生；一个具体例子是使用 PPMLR 的 FTE 研究明确采用这种处理。[2019 年 PPMLR FTE 研究](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JA026395)。

建议 Earth 基线明确选择并记录“无显式电阻、由离散耗散控制”还是“给定电阻闭合”的实验配置，再同时扫描网格和耗散设置。若使用电阻，区分电阻率与磁扩散率的单位，按 `eta_m=eta_Ohm/mu0` 转换；对应的磁能耗散和热能去向必须一致。不能为了对齐一个极冠电势观测而任意调电阻，也不能把磁层 Hall 项打开后就声称解析了电子扩散区。数值重联的不确定性会传入开放磁通、FAC 和电离层电势，应纳入模型误差。

## 3. 拟建立的磁层—电离层闭环

建议的最小系统如下。箭头表示要传递的物理量，不表示现有代码已经具备接口。

```mermaid
flowchart LR
    SW[太阳风与 IMF 时间序列] --> GM[EarthUns 全球 MHD 和 CT]
    GM -->|沿场电流及映射位置| MAP[偶极场线映射]
    MAP --> IE[薄壳电离层电势求解器]
    SIG[Pedersen 与 Hall 电导] --> IE
    IE -->|电势映射到边界节点| BC[内边界边 EMF 与等离子体漂移]
    BC --> GM
    GM --> OBS[磁层结构与能量诊断]
    IE --> OBS
```

### 3.1 从 FAC 到电离层电势

磁层侧从扰动磁场求电流，并投影到当地磁场方向：

\[
\mathbf J_m=\mu_0^{-1}\nabla\times\mathbf B,
\qquad j_{\parallel,m}=\mathbf J_m\cdot\mathbf b.
\]

固定背景偶极在连续外部区域无电流，但离散实现是否也如此需要检查。FAC 提取面可与强制施加内边界条件的面分开，以降低边界操作直接污染电流的风险；位置选择需要收敛检查。

第一版在 MHD 内边界与电离层之间假定偶极场线、近似等势。忽略这段磁通管内的横向电流源时，有 `j_parallel/B` 沿管守恒。实际映射应守恒电流通量 `J·n dA`，并正确处理面积 Jacobian、磁倾角和南北半球符号，不能只插值 FAC 数值。[Paul et al., 2023，附录 A](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JA031718)。

为避免符号混乱，拟在程序接口中定义 `j_down` 为**流入薄壳的法向电流密度**，单位 A/m²。高度积分水平电流 `K` 的单位是 A/m，电导 `Sigma_P/Sigma_H` 的单位是 S，不能与三维电导率 S/m 混用。

采用中性风为零的初始近似，令有效切平面电导张量为 `Sigma_s`：

\[
\mathbf K=\boldsymbol\Sigma_s(-\nabla_s\varphi),\qquad
\nabla_s\cdot\mathbf K=j_{\rm down},\qquad
-\nabla_s\cdot(\boldsymbol\Sigma_s\nabla_s\varphi)=j_{\rm down}.
\]

这里 `Sigma_s` 必须由所选的磁倾角、切平面和南北半球约定导出。初步验证可以用径向场近似下的 `K=Sigma_P E_s+Sigma_H(n×E_s)`；真实偶极映射不能不加说明地把 `b` 当成球面法向。现代电离层模型仍需仔细选择这种张量投影和低纬处理。[Ganse et al., 2025](https://gmd.copernicus.org/articles/18/511/2025/)。

**建议的求解顺序：** 常数正 Pedersen 电导、零 Hall 电导 → 空间变化 Pedersen → 加入 Hall 电导 → EUV 日照和沉降参数化。磁层 Hall-MHD 与这里的电离层 Hall 电导不同，可以独立启用。

电势有加常数自由度。闭合球面/纯 Neumann 问题需要零均值等规范约束，并检查全局电流兼容性；若采用两极帽加低纬 Dirichlet 边界，则以该边界定义参考电势，低纬边界通量进入电流平衡。不能未经记录就把映射误差产生的净 FAC 减掉。低纬边界本身能改变全球对流，是模型选择而非纯数值细节。[Merkin & Lyon, 2010](https://agupubs.onlinelibrary.wiley.com/doi/abs/10.1029/2010ja015461)。

最小实现建议先解南北两个高纬极帽：电离层参考高度可取 110 km，低纬范围由内边界的偶极映射确定，初始边界电势取零并单独做敏感性实验。低纬电动力学、共转和中性风在后续扩展；因此首版的“全球”指三维磁层，不表示已自洽描述赤道电离层或 TEC。独立二维求解器仍应保留闭合球面制造解测试能力。

离散选择上，常数 Pedersen、零 Hall 的合适离散在处理规范后可为 SPD；可采用 CG。加入空间变化的 Hall 项和一般边界后应检查实际矩阵性质，必要时用 GMRES 等非对称求解器。PETSc 的 KSP/PC 可以作为未来后端，但不负责替我们确定电导、边界或零空间。[PETSc KSP 文档](https://petsc.org/release/manual/ksp/)。

### 3.2 电势如何反馈给现有 CT

把电离层电势映射到 MHD 内边界节点 `a`、`b`，对规范方向 `a→b` 的边设置切向电场线积分：

\[
\mathcal E_e=\int_a^b\mathbf E\cdot d\mathbf l
=-(\varphi_b-\varphi_a).
\]

这是本项目值得保留的离散优势：同一个节点电势给出的边梯度满足 `d1*d0=0`。对于纯静电切向边界，边界面上的闭合电势差相消；整个感应更新仍走原有 `Phi_B -= dt*d1(E)`。这里仅施加**内边界切向** EMF，不能用静电梯度替代整个磁层中的感应电场。

同时计算与该电场一致的 `u_E=E×B/B²`，为流体 ghost state 提供垂直漂移；法向流、沿场流、密度和压力另按选定的内边界物理闭合。不能在不同模块分别强加互相矛盾的速度和电场。

实现时要改 `BoundaryInfo` 的边界类型，增加显式边 EMF 数据入口，并让显式 CT、隐式感应的 Dirichlet 处理及 MPI 边 owner 使用同一份边界值。不可让旧的 wall 分支在后面又把电离层 EMF 清成零。

### 3.3 电流和能量的验收比单独检查电势更重要

拟同时输出映射前后的总电流、正负 FAC 积分、极冠电势差和焦耳功率。中性风为零时：

\[
P_J=\int\Sigma_P|\mathbf E_s|^2\,dA\ge0.
\]

Hall 反对称部分不直接贡献 `E·K`。闭合表面且满足兼容条件时，上述符号约定下应有 `integral(phi*j_down)=P_J`；开放极帽需要加入低纬边界项。磁层内边界 Poynting 功率与电离层能量输入还需考虑几何、耦合时间和模型假设，不能强行逐时刻设成同一个数。已有研究专门构造了保持低频 Poynting 通量的内边界条件，说明硬壁替代会影响能量传递。[Xi et al., 2015](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2014JA020470)。

第一版每个实时间步更新或按明确物理时间间隔更新电离层；先使用固定电导，再考察更新间隔、显式滞后和松弛带来的变化。以后加沉降反馈时，必须重新检查耦合稳定性，不能默认“电势线性求解收敛”就等于闭环时间推进稳定。

## 4. 建议的代码落点

以下均为待新增或待修改的位置，避免与已实现能力混淆。现有 Mercury/Mars/Lunar 分支应保留原有回归行为。

| 工作项 | 现有落点 | 建议新增或改动 |
|---|---|---|
| Earth 应用 | 根 CMake、各模型 `main.cpp`、`Common/app/App.*` | 新 `EarthUns/main.cpp`、`EarthUns/driver/EarthSolver.*`、`EarthConfig`；配置单位和组分独立定义 |
| 单流体 MHD 基线 | `Common/physics/Euler.h`、`Common/fluid/FluxRHS.*` | 新的 MHD 状态和通量路径；不直接改变其他模型的 Euler 组分通量 |
| 地球背景场 | `MercuryUns/initial/Initial.*` | 抽取通用离散偶极构造；Earth 只使用其物理适用部分 |
| 太阳风驱动 | `Common/config/Config.*` 的常量太阳风字段 | `EarthUns/driver/SolarWindSeries.*`，保存时间、坐标系、单位、缺测标记及传播约定 |
| 二维电离层 | 当前无独立模块 | `Ionosphere/SurfaceMesh.*`、`Conductance.*`、`PotentialSolver.*`；不要假定现有三维复形接口天然支持全部二维算子 |
| 磁力线映射 | 当前无 | `EarthUns/coupling/FieldLineMap.*`、`MICoupler.*`；先用偶极解析关系，后扩展数值场线追踪 |
| 内边界 | `Common/boundary/BoundaryInfo.*`、Earth 驱动、`ImplicitInduction.*` | 新边界类别和每边 Dirichlet EMF；同时处理流体状态、owner 装配和隐式约束 |
| 诊断 | `Common/diagnostics/DivB.*`、模型输出函数 | `EarthDiagnostics`：磁层顶、弓激波、开放磁通、FAC、电势、能量与粒子收支、虚拟卫星 |
| 算例与安装 | `case_template`、`cmake/InstallCase.cmake` | 新 `case_template/Earth`，显式区分基线、固定电导与事件驱动；保留低资源预设 |
| 求解器后端 | 自写 GMRES/CG | 先定义窄的线性系统接口；需要时再接 PETSc，不在物理模块散布 PETSc 调用 |

网格初期复用立方球壳和离线局部加密，不急于动态重分区。非结构索引和粗细转移的优势已经存在，但全局几何/分区、每边 ILU 和 rank-0 重启 gather 的大规模成本尚需专门测量，不能从小规模 Windows 测试推断可扩展性。

## 5. 开发阶段和通过条件

阶段按依赖排序，不在尚无实现和性能测量时承诺工期。每阶段先跑小规模验证；任何大算例另行规划资源，继续遵守当前每任务总进程不超过 5 的限制。

| 阶段 | 交付内容 | 进入下一阶段的条件 |
|---|---|---|
| E0 可复现基础 | 按当前用户要求只记录 Windows 问题，使用受限命令；明确单位、状态方程、能量定义和背景场约定 | 低 rank 测试及短算例保持通过；资源上限有明确入口 |
| E1 单流体 Earth 基线 | 固定偶极、恒定太阳风、无固体壳；MHD 通量/能量与 CT 一致；内边界闭合明确 | MHD 激波、低 β、背景场平衡和单/双 rank 一致性通过；至少三个网格等级下主要结构趋于稳定 |
| E2 独立电离层 | 二维网格、固定电导、电势求解、FAC 输入、焦耳加热 | 制造解收敛、规范不变性、电流平衡、Hall 不做功等检查通过 |
| E3 双向固定电导 | FAC 下映射、电势上映射、内边界反馈 | 静态与时变驱动下无耦合漂移；映射误差、时间间隔、内边界位置的影响可量化 |
| E4 现实驱动和验证 | 太阳风时序、倾角/坐标变换、日照电导；虚拟观测 | 在未用于调参的时段，对结构、电流和对流同时给出误差，而不只看形态 |
| E5 定向物理扩展 | 按科学问题加入沉降电导、H+/O+ 外流、RCM 类热粒子耦合或 Hall | 每次只增加可验证的闭合；与 E4 基线对照，说明新增物理改变了哪个观测量 |

E1 不能只做“真空偶极看起来正确”。建议至少包括带磁场的激波管、旋转不连续/Alfvén 波、低 β 激波、场回路输运和静态背景场平衡；分别检查收敛、压力正性、能量残差和散度。若某测试使用 density/pressure floor，输出其作用次数以及引入的质量、能量，不把 floor 后有限值视作自然稳定。

E2 可用球面调和函数制造解：常数 `Sigma_P`、零 Hall 时给定 `phi=Y_lm`，按所选球半径生成解析源项；这是检验几何度量、符号和收敛阶的数值设计。极帽边界则选择满足边界条件的制造解。另用成对、总电流可控的 FAC 分布检查零空间和电流收支。

E3 的固定电导基线必须允许电离层改变磁层，而不只是把磁层电流画在球面上。Zhu 等的 PPMLR 研究说明电导变化可以改变磁层对流和电流强度；具体响应幅度依赖模型和工况，不应直接作为本程序的固定验收数值。[Zhu et al., 2024](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2024JA032607)。

## 6. 适合当前资源的第一组实验

以下参数保留为后续实验建议，不是本轮实际运行参数，也不是已验证的物理分辨率。已执行的试运行更小：2100 单元、1/2 rank、60 秒，见 [开发记录](EarthDevelopment.md)。

- **几何与状态：** 零倾角偶极、单流体、`gamma=5/3`；MHD 内边界可从 `r_in=2.5 R_E` 起步，再比较其他半径。全域无固体材料，关闭水星和月球源项。
- **网格预算：** 从 `cs_ncube=8, cs_nr=24, cs_nsolid=0` 的约 9216 个球壳单元做程序验证，之后只在关心区域离线加密。椭球外边界先选能包住弓激波和近尾的范围，物理结论前必须扩大外边界并加密；近尾小域不能验证远尾重联位置。
- **驱动：** 恒定、纯 X 向太阳风与零 IMF `B_x`，先分别建立北向和南向 IMF 基线；再加入缓慢转南或动压变化。时变均匀入流的横向 IMF 也必须通过边界 EMF/面磁通的相容离散施加，避免直接覆盖单元 B。
- **电离层：** 第一组取常数 Pedersen 电导，例如 5 S，Hall 电导设为 0，随后才扫描电导与加入 Hall。5 S 是便于比较的建模起点，不是地球任意时刻的真实电导。
- **运行：** 先 1 rank，再验证 2 ranks；一次仅运行一个任务，线程设为 1。运行时间以穿越时间、能量变化率和全局量是否达到适当状态来判断，不套用水星的无量纲 `t=25`。

这些起点的价值在于控制变量。当前 3 步短算例不能预测地球基线将耗时多久；在 E1 测出每步时间、最小 dt 和内存后，再估算完整实验预算。

## 7. 验证什么，怎样与文献和观测对照

| 层次 | 必须保留的量 | 判读方式 |
|---|---|---|
| 数值正确性 | 拓扑恒等式、归一化磁通散度、正性、质量/总能量误差、线性残差 | 看网格/时间步/容差收敛；不要把单一 divB 小当作全部通过 |
| 全球结构 | 日下点弓激波和磁层顶位置、尾瓣磁场、等离子体片压力 | 同一驱动下与基准模型/经验关系比较；记录边界识别方法 |
| M-I 电动力学 | 南北 FAC 图与积分、跨极冠电势、对流、开放磁通、焦耳功率 | 比较幅值、形态、时序与功率收支；检查内边界/电导/映射敏感性 |
| 事件验证 | 虚拟卫星磁场/等离子体、FAC 与雷达对流 | 用相同采样位置、时刻、坐标系和时间平均，报告偏差、RMSE/相关性及时间延迟 |

Yin 等的统计研究可用于设计多量联合验证，尤其是 FAC、电势、焦耳加热与 Poynting 通量同时检查，而不是照搬某个模型的数值结果。[Yin et al., 2024](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2023SW003749)。FAC 可对照 AMPERE/Iridium 类产品，对流可对照 SuperDARN；正式事件选定后，还需核对具体产品的覆盖、分辨率和反演假设。不同观测本身也不一定严格同时、同尺度。

太阳风事件驱动建议从 NASA 高分辨率 OMNI 入手。其时间已经移到弓激波鼻端，不能再按 L1 到地球距离重复平移；要明确转换到本模型上游边界的时间约定、缺测处理及 GSE/GSM 变换。[NASA OMNI 数据说明](https://omniweb.gsfc.nasa.gov/html/HROdocum.html)。先选数据连续、响应相对简单的区间，稳定后再研究强磁暴。

Dst/SYM-H、Region-2 电流、环电流能量及辐射带不作为首版全面准确性的承诺。能产生类似磁层形态，不代表能描述这些量所需的热粒子分布和损失过程；若后续目标转向磁暴内磁层，再把 RCM/RAM 类耦合提升优先级。

## 8. 可以形成怎样的研究贡献

仅把水星参数替换为地球参数，通常不足以形成方法上的贡献。当前程序更值得探索的是以下可检验问题：

1. **非共形 CT 网格上的 M-I 耦合一致性。** 比较点插值与守恒电流映射、节点电势边差分与独立电场插值，量化 FAC、磁通和功率误差；检验误差是否随粗细界面和分区位置变化。
2. **电离层电导与全球结构的反馈。** 固定太阳风和偶极，扫描电导及低纬边界，研究磁层对流、开放磁通和 FAC 的变化，并先排除数值耗散造成的响应。
3. **面向 M-I 观测量的局部加密。** 将加密预算集中于尖点、内边界 FAC 通道、磁层顶和近尾，比较同等单元预算下的误差。需要实际实验支持，不能预先声称比成熟结构网格模型更快或更准确。

其中第一项最贴合已有离散结构，第二项最适合作为首个科学应用，第三项可在基线稳定后开展。研究新颖性还需在具体实验设计确定后进一步检索，本文不声称这些主题此前无人研究。

## 9. 建议优先阅读的来源

以下以模型作者论文和官方技术文档为主；正文已在相关判断旁附链接。按对当前目标的帮助程度排序。

1. **Merkin & Lyon (2010)**，*Effects of the low-latitude ionospheric boundary condition on the global magnetosphere*。先理解电势方程、低纬边界及其对全球解的影响。[DOI](https://doi.org/10.1029/2010JA015461)
2. **Paul, Strugarek & Vaidya (2023)**，*Global-MHD Simulations Using MagPIE: Impact of Flux Transfer Events on the Ionosphere*。重点读附录 A 的新增电离层模块与双向映射。[DOI](https://doi.org/10.1029/2023JA031718)
3. **Zhang et al. (2019)**，*GAMERA: A Three-dimensional Finite-volume MHD Solver for Non-orthogonal Curvilinear Geometries*。比较几何、重构、CT 和并行布局。[DOI](https://doi.org/10.3847/1538-4365/ab3a4c)
4. **Xi et al. (2015)**，*Poynting flux-conserving low-altitude boundary conditions for global magnetospheric models*。关注内边界能量传递，避免把零 EMF 硬壁当作电离层。[DOI](https://doi.org/10.1002/2014JA020470)
5. **Gombosi et al. (2021)**，*What sustained multi-disciplinary research can achieve: The space weather modeling framework*。读 Geospace 配置及组件耦合部分。[DOI](https://doi.org/10.1051/swsc/2021020)
6. **Yin et al. (2024)**，*Validation of Simulated Statistical Characteristics of Magnetosphere-Ionosphere Coupling in Global Geospace Simulations Over an Entire Carrington Rotation*。用来设计多量联合验证。[DOI](https://doi.org/10.1029/2023SW003749)
7. **Zhu et al. (2024)**，*The Influence of Ionospheric Conductance on Magnetospheric Convection During the Southward IMF*。与首个电导扫描应用直接相关。[DOI](https://doi.org/10.1029/2024JA032607)
8. **Ganse et al. (2025)**，*The Vlasiator 5.2 ionosphere – coupling a magnetospheric hybrid-Vlasov simulation with a height-integrated ionosphere model*。参考二维电离层、张量投影与跨模型耦合经验。[DOI](https://doi.org/10.5194/gmd-18-511-2025)
9. **Honkonen et al. (2022)**，*Over 20-Year Global Magnetohydrodynamic Simulation of Earth's Magnetosphere*。参考长期统计与运行数据流程。[DOI](https://doi.org/10.1029/2022SW003196)
10. **Shou et al. (2021)**，*Magnetohydrodynamic with Adaptively Embedded Particle-in-Cell model: MHD-AEPIC*。作为未来局部动理学耦合的参照，非近期必做项。[DOI](https://doi.org/10.1016/j.jcp.2021.110656)
11. **Luo et al. (2026)**，*GAMERA-OP: A three-dimensional finite-volume MHD solver for orthogonal curvilinear geometries*。关注几何一致性、背景场分裂与可选半相对论处理；本记录按作者预印本引用。[arXiv](https://arxiv.org/abs/2602.12307)
12. **NASA CCMC**，[MAGE 1.0](https://ccmc.gsfc.nasa.gov/models/MAGE~1.0/)、[OpenGGCM 5.0](https://ccmc.gsfc.nasa.gov/models/OpenGGCM~5.0/)。用于核对组件和适用范围，不能代替具体运行配置。
13. **NASA OMNI**，[高分辨率数据说明](https://omniweb.gsfc.nasa.gov/html/HROdocum.html)。用于事件输入时间、位置和传播约定。
14. **PETSc**，[KSP 说明](https://petsc.org/release/manual/ksp/)。用于未来线性代数后端选择，不是当前地球分支的物理前提。

补充对照：[Large-Scale Characteristics of Flux Transfer Events on the Dayside Magnetopause (2019)](https://doi.org/10.1029/2018JA026395)，用于核对 PPMLR 的数值重联处理及电离层简化假设。
