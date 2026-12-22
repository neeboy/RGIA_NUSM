# Julia 重构测试报告

日期：2026-12-22

## 1. 结论

本次重构已覆盖原项目的输入生成、连续时间仿真、三种输出采样、观测时间轴合并、模型初始化、参数灵敏度、部分/全通道递推、KF 开关、四组实验调度、指标、绘图和结果保存。

- 自动化测试：**158 / 158 通过，0 失败，0 错误**（145 项数值/集成/布局测试 + 13 项 MITNC-1.0 许可证头检查）。
- 完整规模实验：**四组全部完成**，返回参数和状态均为有限值。
- 模型一致性：四组返回模型与实际接受的 A、B 完全一致，误差均为 `0`（4×5 随机 MIMO 实验同样为 `0`）。
- 结果交付：完整实验的 4 组参数轨迹、指标、运行清单、Julia 快照及 20 张 SVG 图均已生成；快照已实际重新加载验证。
- 图形修正：仅含 1 个 subplot 的图使用 1100×680 图幅并撑满绘图区，已用原生 SVG 渲染器转 PNG 逐张目视确认折线、坐标轴和图例正常；既有实验图已全部重画。
- 灵敏度验证：18 个参数 × 3 个输出的解析结果与中心差分相比，最大绝对误差为 `1.5895901348678132e-11`，低于测试阈值 `2e-6`。

## 2. 测试环境

| 项目 | 值 |
| --- | --- |
| MATLAB 基准源码 | 现位于 `src_matlab/`（基准 Git 提交 `20c23e6`） |
| 操作系统 | macOS 27.4，Apple Silicon arm64 |
| Julia | 1.13.5 |
| Julia 依赖 | 仅标准库；无 ControlSystems.jl 等第三方依赖 |
| 自动测试耗时 | 6.7 秒（不含包测试启动和预编译） |
| 完整命令总耗时 | 约 11.98 秒，含数据、四组递推、评价、保存和绘图 |
| 四组递推核心合计 | 6.558 秒 |

运行命令：

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. scripts/run_experiment.jl --seed 0 --figures --output results/full_validation
```

本机原始环境没有 Julia，测试使用项目 `.tools/` 下的独立 Julia 1.13.5，没有修改系统 Julia 配置。`.tools/` 和 `results/` 已加入 `.gitignore`。

## 3. 自动化测试范围

| 测试组 | 验证内容 | 结果 |
| --- | --- | --- |
| 参数布局与初始化 | 非对称 A/B 按行展开并无损重建；18 参数初值、C、D；非方阵 C、D 及 n≠p 通用维度参数化 | 通过 |
| FOH 离散化与仿真 | 手算线性输入积分、非零初值矩阵指数轨迹、非均匀时间输入诊断 | 通过 |
| 数据与输入 | 首行状态/输出约定、无噪声参考仿真、6 种输入、固定种子复现 | 通过 |
| 采样与对齐 | sync、async、random；随机采样率统计；真实零值；完整输入保留 | 通过 |
| 灵敏度 | 跨 3 个快区间、非零初值、全部 A/B 参数和全部输出的中心差分 | 通过 |
| 稳定回退 | 稳定候选接受 A/B；不稳定候选同时回退 A/B；返回模型一致 | 通过 |
| 两种更新方式 | 完整观测且参数相同时，partial/full 的 θ、状态、P 逐步一致 | 通过 |
| 四组集成 | partial/full × KF 开关；有限值、协方差对称、输出与参数指标 | 通过 |
| RMSE | `[3,4]` 得到 `sqrt(12.5)`；缺失位置任意填值不影响结果 | 通过 |
| 保存与图形 | CSV（含 MIMO 的 A/B/C/D 真值）、清单、快照重载、4 组各 5 张 SVG、无文件名覆盖、单子图 `height="680"` 与 `viewBox="0 0 1100 680"` 断言 | 通过 |
| 许可证声明 | `src/`、`scripts/`、`test/` 下全部 13 个 `.jl` 文件均含 `SPDX-License-Identifier: LicenseRef-MITNC-1.0` 三行头部；`Project.toml` 声明 `license = "LicenseRef-MITNC-1.0"` | 通过 |

回归过程中修正了 FOH 起点输入系数和测试初值设置。最终上述测试全部重新执行并通过。

## 4. 完整规模验收

配置与原主脚本一致：`fastTs = 0.1`、`Tend = 2000`、多正弦输入、随机输出采样、过程和输出噪声方差均为 `0.05^2`、Julia 随机种子为 `0`。

| 数据项 | 数量 |
| --- | ---: |
| 快网格点 | 20001 |
| 递推序列点（含初始化点） | 10556 |
| 有效输出观测值 | 13045 |
| 待估参数 / 组 | 18 |
| 图形 | 20 |

四组最终指标：

| 组别 | 更新方式 | KF | 参数 MAE | 输出 RMSE | 递推状态 RMSE | 最大极点实部 | 回退次数 | 耗时 / 秒 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | partial | 开 | 0.0176844 | 0.191022 | 0.0961982 | -0.302415 | 0 | 1.763 |
| 2 | partial | 关 | 0.0168778 | 0.198714 | 0.499379 | -0.299716 | 21 | 1.593 |
| 3 | full | 开 | 0.0158471 | 0.191668 | 0.106719 | -0.309571 | 0 | 1.608 |
| 4 | full | 关 | 0.0275677 | 0.205977 | 0.594314 | -0.298055 | 95 | 1.595 |

四组最大极点实部均小于 `-0.1`，P、Px 和 Sigma_y 的记录对称性误差均为 `0`。第 3 组在本次数据上取得最低参数 MAE；KF 开启的两组递推状态 RMSE 明显低于对应关闭组。该结果只是一次固定种子实验，不应直接解释为统计显著结论。

下图是第 1 组（partial + KF）最终模型的三通道输出拟合（红：含噪测量，蓝：模型仿真，黑：误差；原图见 `ults/full_validation/figures/1_partial_kf_output.svg`）：

![3×3 完整实验第 1 组最终模型输出](figures/exp1_3x3_output_fit.png)

## 5. 交付物

- 完整指标：`results/full_validation/metrics.csv`
- 运行配置：`results/full_validation/run_manifest.txt`
- 四组参数历史：`results/full_validation/<组名>_theta.csv`
- 四组实际接受参数：`results/full_validation/<组名>_accepted_theta.csv`
- 四组独立摘要：`results/full_validation/<组名>_summary.txt`
- 可重载快照：`results/full_validation/experiment.jls`
- 20 张图：`results/full_validation/figures/`
- 缩短规模复核结果：`results/validation/`
- 4×5 随机 MIMO 结果目录：`results/random_mimo_4x5_seed123/`
- 随机 MIMO 指标与真值：`metrics.csv`、`A.csv`、`B.csv`、`C.csv`、`D.csv`、`true_eigenvalues.csv`
- 随机 MIMO 图形：`true_mimo_response.svg` 与 `figures/` 下 20 张辨识图
- 预览 PNG：`single_layout_preview.png`（单子图布局示例）、`mimo_response_preview.png`（5 通道真实响应）

## 6. 验证边界

1. 当前机器没有 MATLAB 或 GNU Octave，且仓库未附原始 `.mat` 数据，因此本次没有执行 MATLAB ↔ Julia 的同数据数值对照。本报告证明的是 Julia 实现的解析/差分正确性、自洽性、复现性和完整流程可运行性，不宣称已与 MATLAB 逐点一致。
2. Julia 与 MATLAB 随机数生成器不同，相同种子不会生成相同随机数据。若需逐点对照，应从 MATLAB 导出实际输入、输出、状态、掩码和初值，再交给两边执行相同递推。
3. 当前 Julia 入口不读取旧 `.mat` 缓存；使用 Julia 重新生成数据。原首行输出和过程噪声时序予以保留，尚未根据论文假设另作修改。
4. `.jls` 是 Julia 原生序列化格式，适合本次环境重载；跨版本、跨语言长期保存优先使用已导出的 CSV。

## 7. 单子图图幅修正与视觉复核

- 原 `write_svg` 对所有图统一按子图个数累加高度，导致只有 1 个 subplot 的参数轨迹图和极点图只有约 270 像素高的绘图区、上方留白偏小。
- 修正后：单子图固定使用 `1100 × 680` 画布，绘图区约为 `x = 85..1075`、`y = 125..620`（宽 990 px、高 495 px），横向与纵向均充分撑满图幅；多子图仍按每幅 270 px 高度堆叠，图例位置与面板标题错开。
- 背景矩形改为显式 `width`/`height` 像素值，避免部分原生渲染器把百分比宽高误解析为固定小尺寸。
- 视觉复核中发现 ImageMagick 7.1.2（本机编译时 `--with-rsvg=no`）的内置渲染器无法绘制 `<path>` 折线，这是预览工具限制而非 SVG 数据缺失；改用 macOS 原生 `sips` 渲染并逐张读取 PNG 检查，确认折线、虚线真值、坐标轴刻度和图例均完整显示。
- 已用最终代码重新生成 `results/full_validation/figures`、`results/validation/figures` 和 `results/random_mimo_4x5_seed123/` 下的全部 SVG 图。

修正后单子图效果（3×3 完整实验第 1 组参数轨迹，1100×680 图幅，实线为估计参数，虚线为真值；原图见 `ults/full_validation/figures/1_partial_kf_theta.svg`）：

![单子图参数轨迹撑满图幅示例](figures/exp1_3x3_theta.png)

## 7.1 目录整理与许可证核对（补充）

- 原 MATLAB 的 `.m` 文件和 `identified_poles.mlx` 已统一归入 `src_matlab/`（其中 `identified_poles.mlx` 从 Julia 的 `src/` 移回 `src_matlab/`，使 `src/` 只包含 Julia 源码）；`README.md`、`README.en.md` 及 `docs/` 下相关文档的 MATLAB 链接和运行工作目录说明已同步更新（133 个相对链接经脚本校验全部有效）。
- 核对发现此前 Julia 文件缺少许可证头。现已为 `src/`（10 个）、`scripts/`（2 个）、`test/`（1 个）共 13 个 `.jl` 文件统一添加与 MATLAB 文件一致的头部声明（脚本保留 `#!/usr/bin/env julia` 在首行），并在 `Project.toml` 中加入 `license = "LicenseRef-MITNC-1.0"`。
- 新增许可证头自动化测试后，`Pkg.test()` 重新执行通过：**158 / 158**。

## 8. 4×5 随机 MIMO 仿真实验

“4×5”按 **4 个输入（q = 4）、5 个输出（p = 5）、4 阶状态（n0 = 4）** 解释。由于被估 A 为 4×4、B 为 4×4，每组参数长度为 `n0 × (n0 + q) = 32`（原 3×3 系统为 18）。

为此对代码做了通用化改造并保留原 3×3 默认行为：

- `validate_config` 检查 A、B、C、D 的实际尺寸一致性，不再限制 `n0 == p` 或 `C = I`、`D = 0`。
- `matrices_from_theta`、`initial_identification_model`、灵敏度离散化和候选模型接受逻辑均支持任意状态阶数 `n0`；C、D 作为已知矩阵固定，A、B 作为待估参数。
- 新增 `random_mimo_config` 与命令行脚本 `scripts/run_random_mimo.jl`。

实验设定与数据规模：

| 项目 | 值 |
| --- | --- |
| 输入 / 输出 / 状态阶数 | q = 4 / p = 5 / n0 = 4 |
| 随机种子 / 仿真时长 / 快步长 | 123 / 100 s / 0.1 s |
| 输入类型 / 输出采样 | 多正弦（`ms`） / 随机采样（`random`） |
| 过程噪声 / 输出噪声方差 | 0.05² / 0.05² |
| A 的生成方式 | 高斯随机矩阵平移为稳定矩阵（最大特征值实部平移到 -0.6） |
| 真 A 特征值 | -3.9147 ± 0.6231i，-0.6 ± 0.6525i |
| B / C / D | 1.2 倍高斯随机 / 逐行单位范数高斯随机 / 0.05 倍高斯随机 |
| 快网格点 / 递推序列点 | 1001 / 673 |
| 有效输出观测值 | 982 |

5 个输出通道的真实响应（蓝：无噪仿真，红虚线：含噪测量；原图见 `ults/random_mimo_4x5_seed123/true_mimo_response.svg`）：

![4×5 随机 MIMO 真实输出响应](figures/exp2_4x5_true_response.png)

四组辨识结果（来自 `results/random_mimo_4x5_seed123/metrics.csv`）：

| 组别 | 更新方式 | KF | 参数 MAE | 输出 RMSE | 递推状态 RMSE | 自由仿真状态 RMSE | 最大极点实部 | 回退次数 | 一致性误差 | 耗时 / 秒 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | partial | 开 | 0.899534 | 0.647115 | 1.063742 | 1.073680 | -0.199791 | 5 | 0.0 | 0.581 |
| 2 | partial | 关 | 0.767457 | 0.475820 | 1.335928 | 1.088637 | -0.588506 | 38 | 0.0 | 0.352 |
| 3 | full | 开 | 0.918643 | 0.687700 | 1.013773 | 1.036098 | -0.414681 | 54 | 0.0 | 0.410 |
| 4 | full | 关 | 0.874683 | 0.581061 | 1.132152 | 0.887700 | -0.480526 | 0 | 0.0 | 0.404 |

第 1 组（partial + KF）在 5 个输出通道上的观测拟合（注意各子图横轴为该通道实际观测时刻，因随机降采样而不同；原图见 `ults/random_mimo_4x5_seed123/figures/1_partial_kf_output.svg`）：

![4×5 随机 MIMO 第 1 组输出拟合](figures/exp2_4x5_short_output_fit.png)

结论与边界：

1. 四组递推均完整跑完 673 个序列点，协方差对称性误差与模型一致性误差均为 `0`，最终模型最大极点实部均小于 `-0.1`（全部稳定），按 `(real, imag)` 排序后的复特征值与真值特征值的最大绝对偏差（`max_pole_error`）为 1.19 ~ 3.60。
2. **本次 100 s 非均匀观测短实验的参数 MAE（0.77 ~ 0.92）仍然较大，参数并未收敛到真值附近**；输出 RMSE（0.48 ~ 0.69）和状态 RMSE（1.01 ~ 1.34）保持在有限水平，主要反映模型在观测区间上的拟合与外推行为，不能宣称参数辨识已成功收敛。32 个待估参数在 673 个递推点、部分通道随机观测下激励与可辨识性有限，且递推点数远少于原 2000 s 完整实验。
3. 若要评估参数收敛性，建议延长 `Tend`（例如 1000 ~ 2000 s）或改用多组独立验证数据检验最终模型输出误差。

复现命令（使用项目内 Julia）：

```sh
export JULIA_DEPOT_PATH="$PWD/.tools/julia-depot"
.tools/julia-1.13.5/bin/julia --project=. -e 'using Pkg; Pkg.test()'
.tools/julia-1.13.5/bin/julia --project=. scripts/run_random_mimo.jl --inputs 4 --outputs 5 --order 4 --tend 100 --seed 123
```
