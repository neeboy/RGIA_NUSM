# RGIA_NUSM 科学计算语言选型与迁移方案

**当前建议：保留 MATLAB 实现，先用 GNU Octave 检查现有脚本的兼容性，再用同一份数据评估 Julia 或 Python。** 如果主要目标是直接编写矩阵递推和灵敏度计算，优先试验 Julia。如果主要目标是自动化实验、数据分析和软件分发，优先试验 Python。

本文以 [f0eb674](https://github.com/neeboy/RGIA_NUSM/tree/f0eb674) 为讨论基准。尚未实施迁移，也没有跨语言性能测试结果。代码现状与待修复项见[代码审查与修改清单](code-review.md)。

## 1. 本项目需要替代哪些能力

当前实验使用连续时间状态空间模型、快网格输入、部分观测、参数灵敏度和可选 Kalman 滤波。默认系统有 3 个状态和 18 个待估参数，灵敏度辅助模型有 108 个状态。选型应覆盖以下工作。

- 从命令行读配置、运行四组实验、保存日志和结果，支持无图运行。
- 计算矩阵指数、特征值、伪逆和线性方程，按统一的输入保持方式模拟状态轨迹。
- 在观测时刻提取部分通道，按顺序递推参数和状态，保留可核对的中间量。
- 支持可重复实验、独立验证集、并行运行不同随机试验和导出科研图表。
- 保留 MATLAB 原始数据和论文复现路径。单独评估实时脚本和图形格式的迁移成本。

范围限于本仓库涉及的数值算法和实验脚本。Simulink 模型、硬件支持和其他专用工具箱需按实际需求另行评估。

## 2. 候选方案

| 方案 | 适合的工作 | 迁移成本与风险 | 首个验证任务 |
| --- | --- | --- | --- |
| MATLAB | 留存原实现、建立参考轨迹 | 需具备 MATLAB 和相应工具箱。原实现中有待核验的算法行为 | 保存仿真输入、掩码、每步参数及最终模型 |
| GNU Octave | 延用现有 .m 脚本，先跑通命令行 | 改写量预计较小。需验证 control 包、输入插值、绘图和文件格式 | 用固定数据执行一次无图预测和四组短实验 |
| Julia | 研究递推公式、数值计算和灵敏度 | 需移植函数并核对数据方向。分开测量首次编译和稳态耗时 | 移植一段预测和一次部分观测更新 |
| Python | 批处理、数据分析、测试、服务集成 | 需显式处理数组维度、索引和矩阵乘法。密集循环应先分析性能 | 用 NumPy 和 SciPy 复现同一单步结果 |
| Scilab | 已有 Scilab 环境时的备选 | 需另行核查函数覆盖和数据转换。本项目尚无兼容分支 | 先验证状态空间仿真和结果交换 |

建议先选择一个新实现做小规模试验，避免长期同步维护多套未经验证的算法。

## 3. 常用功能对照

| 功能 | MATLAB / Octave | Julia | Python |
| --- | --- | --- | --- |
| 矩阵乘法 | `A * B` | `A * B` | `A @ B` |
| 逐元素乘法 | `A .* B` | `A .* B` | `A * B` |
| 非共轭转置 | `A.'` | `transpose(A)` | `A.T`，需二维数组 |
| 矩阵指数 | `expm(A*dt)` | `exp(A*dt)`，使用 LinearAlgebra | `scipy.linalg.expm(A*dt)` |
| 特征值 | `eig(A)` | `eigvals(A)` | `numpy.linalg.eigvals(A)` |
| 状态空间与仿真 | `ss`、`lsim` | ControlSystems.jl | scipy.signal、python-control |
| 系统辨识扩展 | MATLAB 专用工具箱或自定义实现 | ControlSystemIdentification.jl | 按模型选用专用库或自定义实现 |
| 绘图与交互研究 | MATLAB 绘图、Live Script，Octave 可用普通脚本 | Makie.jl、Pluto.jl | Matplotlib、Jupyter |
| 数据交换 | MAT 文件 | MAT.jl | scipy.io，按文件版本选择读取方式 |
| 自动测试 | MATLAB 单元测试、Octave 断言 | Test | pytest |

### 示例：同一组实矩阵的参数更新

以下示例只展示一次更新的表达方式。设 H 为 18 × r 的观测灵敏度矩阵，r 是当前有效观测数，e 为长度 r 的新息，S 可逆。原实现使用 pinv，病态或奇异输入需要另外验证，不能直接据此更换求解器。

**MATLAB / Octave**

```matlab
S = H' * P * H + mu * R;
K = (P * H) / S;
theta = theta + K * e;
```

**Julia**

```julia
S = H' * P * H + μ * R
K = (P * H) / S
θ = θ + K * e
```

**Python**

```python
import numpy as np

S = H.T @ P @ H + mu * R
K = np.linalg.solve(S.T, (P @ H).T).T
theta = theta + K @ e
```

Python 中应始终让 theta 和 e 同为一维向量，或同为二维列向量，避免相加时广播出多列结果。

## 4. 跨语言验证中最容易出错的地方

1. **时间轴。** [序列构造函数](../src_matlab/make_NUSM_sequence.m)返回完整输入和非均匀观测时间。仿真仍沿等间隔快网格进行。每次取相邻观测点间的全部输入，转换为相对时间，最后提取观测点。不要直接把不等间隔的 t_y_seq 传给要求等间隔的仿真器。
2. **输入保持。** 明确零阶保持和一阶保持的选择。先用常值输入、斜坡输入分别比对生成模型、预测模型和辅助模型。记录基准环境实际采用的插值行为。
3. **矩阵与索引。** 交换文件统一用“时间 × 通道”。若工具要求“通道 × 时间”，只在适配层转置。MATLAB、Julia 索引从 1 开始，Python 从 0 开始。应保留首个初始化点，避免在两段仿真边界重复更新。
4. **参数布局。** A 和 B 各自按行展开后连接。MATLAB 和 Julia 默认按列重排，需显式转置。用非对称矩阵做来回转换测试。
5. **缺失值。** 以 output_downsample 判断通道是否可见，禁止按测量值是否为零推断缺测。只有一路观测时也应保留 H 的第二个维度。
6. **滤波与反馈。** 分别保存预测值、校正值、协方差和参数回退记录。对照时定位首次出现偏差的迭代，避免只看最后一组参数。
7. **数据与图形。** 不同语言的相同随机种子未必产生相同数据。分发实际输入、输出、初值和掩码。保留原始 .mlx 和 .fig，另导出数值表与可移植图形。

## 5. 分阶段试验

### 阶段 A · 建立参考数据

- [ ] 记录提交号、软件与依赖版本、系统矩阵、初始状态、采样配置、算法参数和种子。
- [ ] 准备两个算例。一个采用非零初值、无噪声、全观测，另一个采用固定噪声和随机掩码，覆盖单通道、多通道及连续缺测。
- [ ] 导出 time、fastInput、fastOutput、X、掩码、索引和四组结果。保存旧实现与修正实现的独立基准，避免把两者混作同一目标。

### 阶段 B · 验证 Octave

[主脚本](../src_matlab/script_RGIA_NUSM.m) 已有 OCTAVE 分支，默认关闭，且依赖预生成 MAT 文件。先按 [README](../README.md#首次运行) 准备匹配数据。在安装 control 包的环境中先检查依赖。

```sh
octave --no-gui --quiet --eval "pkg load control; which ss; which lsim"
```

- [ ] 核对 ss、lsim、expm、pinv 和保存格式。将图形工具包与数值计算分开验证。
- [ ] 比对每步预测和目标函数，记录差异。没有 MATLAB 参考轨迹时，明确标记只能进行自洽性测试。

### 阶段 C · 选做 Julia 或 Python 原型

- [ ] 先移植模型转换、单段仿真和一次参数更新。通过后再移植灵敏度、KF 和四组实验。
- [ ] 验收掩码与索引完全对应。对数值数组报告最大绝对误差、相对误差及首个超出容差的位置。根据量纲和条件数确定容差。
- [ ] 依次运行完整观测、固定非均匀观测、KF 开关及稳定性回退测试。复用[代码审查测试表](code-review.md#3-回归测试与实施顺序)。

### 阶段 D · 决定是否迁移

固定硬件、数值精度、线程数和数据，关闭绘图。分别测量首次启动、预热后多次运行的中位耗时、峰值内存和整组实验时间。保留失败次数及异常原因。

| 待填项目 | MATLAB | Octave | 新语言原型 |
| --- | --- | --- | --- |
| 环境与版本 | 待记录 | 待记录 | 待记录 |
| 四组实验通过数 | 待测 | 待测 | 待测 |
| 最大误差与首次偏差位置 | 基准 | 待测 | 待测 |
| 启动耗时 / 稳态耗时 / 峰值内存 | 待测 | 待测 | 待测 |
| 仍需维护的兼容代码 | 待评估 | 待评估 | 待评估 |

若 Octave 已满足复现和自动化需求，可先停在阶段 B。若主要成本集中在灵敏度辅助系统，先比较数学实现与数据结构的优化收益，再决定是否迁移语言。

## 6. 参考入口

- [GNU Octave control 包的 lsim](https://gnu-octave.github.io/pkg-control/lsim.html)
- [Julia ControlSystems.jl](https://juliacontrol.github.io/ControlSystems.jl/stable/) 与 [ControlSystemIdentification.jl](https://github.com/JuliaControl/ControlSystemIdentification.jl)
- [SciPy 连续系统仿真 lsim](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.lsim.html)
- [python-control 的 MATLAB 兼容模块与维护说明](https://python-control.readthedocs.io/en/latest/matlab.html)
