# RGIA_NUSM：A Recursive Identification Method for Non-uniformly Sampled Systems （非均匀采样系统的一种递推辨识方法）

**简体中文** · [English](README.en.md)

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](LICENSE)

非均匀采样多速率系统（NUSM）的随机递推辨识项目。在输入按固定快周期采集、输出仅部分通道可观测的条件下，递推估计连续时间状态空间模型的状态矩阵 `A` 和输入矩阵 `B`。

仓库包含两套实现：原 MATLAB 实现（`src_matlab/`，默认三阶 3 输入 × 3 输出示例，`C = eye(3)`、`D = zeros(3)`，共 18 个待估参数）和模块化 Julia 实现（`src/`，支持任意状态阶数及非方阵输入/输出维度，见下方说明）。

每次实验对同一份数据运行四组配置，用于比较两种处理缺失观测的方式（`partial` 仅观测通道更新、`full` 缺失新息置零的全通道更新），以及启用卡尔曼滤波（KF）状态校正的影响。

如果您在研究中使用本项目的代码、算法实现或实验结果，请引用[下方论文](#论文引用)。

[代码逻辑与递推辨识原理](docs/algorithm.md)介绍了 MATLAB 实现的采样时刻对齐、参数更新和卡尔曼滤波计算过程。

## Julia 实现（推荐快速上手）

Julia 版要求 Julia ≥ 1.10，数值核心、绘图和测试仅使用标准库，无需 MATLAB 工具箱或第三方包，也无需手工建立 `.mat` 缓存或操作工作区：

```sh
# 运行全部自动化测试（158 项，含 MITNC-1.0 许可证头检查）
julia --project=. -e 'using Pkg; Pkg.test()'

# 3×3 基准系统：快速检查（Tend = 100 s）与完整规模实验（Tend = 2000 s，20 张 SVG）
julia --project=. scripts/run_experiment.jl --quick --figures --output results/quick
julia --project=. scripts/run_experiment.jl --seed 0 --figures --output results/full

# 随机 MIMO 实验：默认 4 输入 × 5 输出、4 阶状态（--inputs/--outputs/--order/--tend/--seed 可调）
julia --project=. scripts/run_random_mimo.jl --inputs 4 --outputs 5 --order 4 --tend 100 --seed 123
julia --project=. scripts/run_random_mimo.jl --inputs 4 --outputs 5 --order 4 --tend 2000 --seed 123 --output results/random_mimo_4x5_long
```

主要特性：

- **通用维度参数化**：参数长度推广为 `n0 × (n0 + q)`（A、B 按行展开）；`C`、`D` 作为已知矩阵固定，支持非单位 `C` 和非零 `D`。
- **结果完整保留且不覆盖**：每次实验输出四组参数轨迹、实际接受参数、指标 `metrics.csv`、运行清单和 `experiment.jls` 快照；`run_random_mimo.jl` 额外保存 `A.csv`～`D.csv`、特征值 CSV 和真实响应图。四组共 20 张辨识 SVG 图按组别命名，不会像 MATLAB `.fig` 那样互相覆盖。
- **自适应图形布局**：只有 1 个 subplot 的图自动使用 1100×680 画布撑满绘图区；多子图按通道数堆叠。可选用 `--input ms|sin|pr|st|rp|rd` 和 `--downsampling random|async|sync` 更换激励与采样模式。
- **标准指标口径**：统一使用标准 RMSE（只在有效观测处统计输出误差）并保证返回模型与实际接受参数一致。

详细文档：

- [Julia 重构说明](docs/julia-migration.md)：函数与原 MATLAB 文件的对应关系、数值约定与复现方式。
- [Julia 测试报告](docs/julia-test-report.md)：158 项自动化测试、灵敏度对中心差分验证与代码级验收。
- [递推辨识实验报告](docs/experiment-report.md)：3×3 基准、4×5 随机 MIMO 短时长时对照的完整指标、配图与结论（配图已入库，GitHub 可直接查看）。

### 关键实验结论速览

- **3×3 基准（Tend = 2000 s）**：四组参数 MAE 为 0.0158～0.0276；开启 KF 可将递推状态 RMSE 从约 0.50～0.59 降至约 0.10，同时避免频繁稳定性回退。
- **4×5 随机 MIMO（32 个待估参数）**：短时 Tend = 100 s 时参数远未收敛（MAE 0.77～0.92）；延长到 Tend = 2000 s 后，`partial + KF` 的 MAE 降至 **0.0259**。
- **`full` 无 KF 存在隐蔽发散风险**：在长时 4×5 实验中，`full` 无 KF 的极点仍稳定、特征值偏差仅 0.167，但 A 矩阵元持续漂移使参数 MAE 高达 **6.12**。建议默认优先采用 **`partial + KF`**。

## 目录结构

- `src_matlab/`：原 MATLAB 实现（主脚本、递推、数据生成、绘图函数及 `identified_poles.mlx`）。
- `src/`：Julia 包 `RGIANUSM` 的模块源码（纯 Julia，不含 MATLAB 文件）。
- `scripts/`、`test/`：Julia 命令行实验脚本与自动化测试。
- `docs/`：算法原理、代码审查、Julia 迁移说明、测试报告、实验报告及入库配图（`docs/figures/`）。
- `results/`：Julia 实验输出（已加入 `.gitignore`，不入库）。

## 快速开始

使用 MATLAB 和 Control System Toolbox（`ss`、`pole`、`lsim`）。将 MATLAB 当前文件夹切换到 `src_matlab/`（例如在仓库根目录启动 MATLAB 后执行 `cd src_matlab`），并确保该目录可写。`.mat` 缓存和 `.fig` 图形文件都会写入 `src_matlab/`。运行前请保存工作区和图窗，主脚本开头会执行 `clear` 和 `close all`。

### 首次运行

[主脚本](src_matlab/script_RGIA_NUSM.m) 默认执行 `load(save_file)`。仓库忽略了 `*.mat`，首次运行需要生成 `data_NUSM_random.mat`。以下步骤无需改动源码。

1. 在 MATLAB 编辑器打开 `src_matlab/script_RGIA_NUSM.m`，在 `load(save_file)` 这一行设置断点，运行脚本。
2. 停在断点时，在命令窗口执行下列代码。此时模型参数和文件名已经初始化。

   ```matlab
   rng(0, 'twister')  % 可选，固定本次数据生成的随机种子
   [data_NUSM, IOdata] = gen_model_data_3I3O(sysparam, IST_factors, OST_factors);
   fastInput = IOdata.Input;
   fastOutput = IOdata.Output;
   X = IOdata.X;
   save(save_file, 'data_NUSM', 'fastInput', 'fastOutput', 'sysparam', 'X', 'IOdata')
   ```

3. 移除断点，点击“继续”。脚本将加载刚保存的数据，依次执行四组辨识并绘图。

也可以直接取消主脚本中 `load(save_file)` 上方五行数据生成与保存代码的注释。这样每次运行都会重新生成并覆盖同名数据。要复用数据，请在首次生成后重新注释这五行。

### 重复实验

已有匹配的缓存且 MATLAB 当前文件夹为 `src_matlab/` 时，在 MATLAB 命令窗口运行以下命令。

```matlab
script_RGIA_NUSM
```

**修改配置后请重新生成数据。** 文件名 `data_NUSM_<采样模式>.mat` 只区分采样模式。`load` 会覆盖当前的 `sysparam`，而 `theta0`、`eigA`、`fastTs`、`Tend` 已在加载前计算。复用旧文件可能导致时间维度不一致，或用错误的真值评估模型。

## 实验配置

在 [script_RGIA_NUSM.m](src_matlab/script_RGIA_NUSM.m) 中设置下列参数。表中的字段除单独列出的变量外均属于 `sysparam`。

| 参数 | 默认值 | 含义 |
| --- | --- | --- |
| `n0`、`p`、`q` | `3`、`3`、`3` | 状态数、输出数、输入数 |
| `A`、`B`、`C`、`D` | 脚本中给定 | 连续时间状态空间模型的真值 |
| `fastTs`、`Tend` | `0.1`、`2000` | 快采样周期和仿真终点，含起点共 20001 个时刻 |
| `type`、`PEV` | `'ms'`、`50` | 多正弦激励，每个参考极点对应 50 个正弦分量 |
| `process_noise`、`output_noise` | 均为 `0.05^2` | 分别为状态过程噪声和输出测量噪声的方差，以数据生成函数为准 |
| `downsampling_type` | `'random'` | 输出采样模式 |
| 独立变量 `IST_factors` | `[1 1 1]` | 三路输入保留完整快采样网格 |
| 独立变量 `OST_factors` | `[3 5 8]` | 随机模式下各输出的平均采样间隔相对快周期的倍数 |
| 独立变量 `DEBUG` | `false` | 设为 `true` 时缩短至 1000 个快采样间隔并打印调试信息 |

[输出降采样](src_matlab/downsample_RGIA_NUSM.m) 支持三种模式。

| 模式 | 三输出示例中的采样规则 |
| --- | --- |
| `random` | 每个时刻各通道分别以 1/3、1/5、1/8 的概率保留观测，可能同时采到多路，也可能全部缺失 |
| `async` | 三路按 1、2、3 的顺序轮流采样，每个快采样时刻采一路 |
| `sync` | 从第一个时刻开始，每隔三个快采样周期同时采集三路 |

`async` 和 `sync` 的周期由输出数 `p` 决定，忽略 `OST_factors`。建议保持 `IST_factors = [1 1 1]`，后续代码用第一路输入的时间轴索引所有输出，并按列拼接完整输入。

## 递推过程与数据结构

1. [gen_model_data_3I3O.m](src_matlab/gen_model_data_3I3O.m) 创建系统。[genIOforRGIA.m](src_matlab/genIOforRGIA.m) 逐步调用 `lsim` 并加入噪声，得到完整的输入、输出和状态轨迹，再按通道降采样。
2. [make_NUSM_sequence.m](src_matlab/make_NUSM_sequence.m) 合并所有有观测的时刻，额外保留第一个快采样点用于初始化。递推从序列第 2 行开始。
3. [initial_identmodel.m](src_matlab/initial_identmodel.m) 初始化模型。每次递推使用相邻观测时刻之间的完整输入预测状态，由 [calcPsi.m](src_matlab/calcPsi.m) 计算输出对参数的灵敏度，再用观测与预测的差更新参数。启用 KF 时，校正后的状态作为下一段预测的初值。
4. [plot_figures.m](src_matlab/plot_figures.m) 用辨识模型重新仿真，比较参数、输出、递推状态、重新仿真的状态及极点实部。

设 `N` 为快采样点数，`M = numel(t_y_seq)` 为含初始点的递推序列长度。

| 变量 | 形状或内容 |
| --- | --- |
| `fastInput`、`fastOutput`、`X` | 均为 `N × 3`，分别保存降采样前的输入、输出和仿真状态 |
| `data_NUSM.Input{i}`、`data_NUSM.Output{i}` | 第 i 路实际采样的 `time` 和 `value` |
| `data_NUSM.output_downsample` | `N × 3` 观测掩码，1 表示该通道有观测 |
| `idx_y_seq`、`t_y_seq` | 递推点在快网格上的索引及对应时间 |
| `useq`、`yseq` | 输入为 `N × 3`，输出为 `M × 3`。缺失输出填 0，必须用掩码区分真实零值 |

## 四组结果怎么读

| 工作区变量后缀 | 递推函数 | KF | 更新方式 |
| --- | --- | --- | --- |
| `1` | [iteration_RGIA_NUSM_p](src_matlab/iteration_RGIA_NUSM_p.m) | 开 | 仅用当前观测通道的灵敏度和协方差子矩阵 |
| `2` | 同上 | 关 | 同上 |
| `3` | [iteration_RGIA_NUSM](src_matlab/iteration_RGIA_NUSM.m) | 开 | 计算全部通道的灵敏度，未观测通道的新息置零 |
| `4` | 同上 | 关 | 同上 |

每组保留 `Theta_matrix`（参数轨迹，`M × 18`）、`identmodel`（返回的状态空间模型）、`x_preds`（状态预测）和 `x_hats`（KF 校正状态）四类带编号变量。关闭 KF 时请查看 `x_preds`。无编号变量在脚本结束时对应第 4 组。

例如，运行以下代码比较四组最终参数的平均绝对误差，并读取第 1 组的矩阵。

```matlab
lastTheta = [Theta_matrix1(end,:); Theta_matrix2(end,:); ...
             Theta_matrix3(end,:); Theta_matrix4(end,:)];
mae = mean(abs(lastTheta - repmat(theta0, 4, 1)), 2)
A1 = reshape(lastTheta(1,1:9), 3, 3).'
B1 = reshape(lastTheta(1,10:18), 3, 3).'
modelPoles = pole(identmodel1)
```

- 参数向量先按行存放 `A`，再按行存放 `B`。递推中若候选 `A` 存在实部大于 `-0.1` 的特征值，会回退到上一矩阵。循环结束时只从末行重建 `B`，因此 `A1` 可能与 `identmodel1.A` 不同。分析实际返回模型时以模型对象为准。
- `theta__error_norm_1` 是最终参数的平均绝对误差。`std_y`、`std_iter_x`、`std_x` 使用 `sqrt(norm(E,'fro') / 样本元素数)`，与常规定义的 RMSE 不同。
- 每组生成五张 `.fig` 图，文件名前缀为 `Theta`、`identmodel`、`iterated state_error`、`state_error` 和 `Result`。**文件名仅区分采样模式和 KF 开关**，第 3、4 组会分别覆盖第 1、2 组。要保存全部图，请在第 3 组开始前设置断点，将前两组图移到另一目录后继续。工作区结果可另用 `save('results.mat', 'Theta_matrix*', 'identmodel*', 'x_preds*', 'x_hats*', 'theta0', 't_y_seq')` 保存。

## 其他文件与适用范围

- [genInput.m](src_matlab/genInput.m) 选择激励类型，默认调用 [multisin.m](src_matlab/multisin.m)。[PRS.m](src_matlab/PRS.m) 和 [MakeM.m](src_matlab/MakeM.m) 用于伪随机序列。`sin` 分支使用尚未定义的符号变量 `t`，直接切换可能报错。
- [iteration_RGIA_NUSM_v1.m](src_matlab/iteration_RGIA_NUSM_v1.m) 是主脚本中已注释的另一版实现。[identified_poles.mlx](src_matlab/identified_poles.mlx) 使用手填矩阵比较极点，不会自动读取本次运行结果。
- 上述限制针对 `src_matlab/` 中的原 MATLAB 实现：递推结构固定每路结构指数 `ni = 1`，绘图代码写死三阶状态，更换维度需同步检查初始化、参数布局、灵敏度和绘图。Julia 版已放开维度和单位 `C` 的限制（支持任意状态阶数、非方阵输入/输出及已知非零 `D`）。
- 主脚本预留了 GNU Octave 分支，启用时会加载 `control` 包并选择 `gnuplot`。完整流程及图形保存的兼容性尚未验证。

## 论文引用

如果您在研究中使用了本项目的代码、算法实现或实验结果，请引用以下论文。

Ni, Boyi & Xiao, Deyun (2009). A recursive identification method for non-uniformly sampled systems. *Acta Automatica Sinica*, *35*(12), 1520–1527.

```bibtex
@article{NiXiao2009Recursive,
  author  = {Ni, Boyi and Xiao, Deyun},
  title   = {A recursive identification method for non-uniformly sampled systems},
  journal = {Acta Automatica Sinica},
  year    = {2009},
  volume  = {35},
  number  = {12},
  pages   = {1520--1527}
}
```

## 许可证

本项目采用 [MITNC-1.0 许可证](LICENSE)，包含适用对象限制和再分发条件，详见仓库内的许可证全文。`src_matlab/` 下的 MATLAB 文件与 `src/`、`scripts/`、`test/` 下的全部 Julia 文件均在文件头声明 `SPDX-License-Identifier: LicenseRef-MITNC-1.0`。
