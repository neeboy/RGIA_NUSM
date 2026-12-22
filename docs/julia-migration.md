# Julia 重构说明

测试结果及完整规模指标见 [Julia 测试报告](julia-test-report.md)；3×3 基准、4×5 随机 MIMO 短时与长时对照的完整实验分析见 [实验报告](experiment-report.md)。

## 运行

Julia 版本要求为 1.10 或更高。数值核心、测试和 SVG 绘图仅使用标准库，无需 MATLAB 工具箱或第三方 Julia 包。

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. scripts/run_experiment.jl --quick --figures --output results/quick
```

完整复现实验（20000 个快采样间隔）：

```sh
julia --project=. scripts/run_experiment.jl --seed 0 --figures --output results/full
```

可用 `--input ms|sin|pr|st|rp|rd` 选择输入，用 `--downsampling random|async|sync` 选择输出采样方式。每次默认写入新的 `results/run_<时间戳>` 目录，四组结果不会相互覆盖。

随机 MIMO 实验（默认 4 输入、5 输出、4 阶状态）：

```sh
julia --project=. scripts/run_random_mimo.jl --inputs 4 --outputs 5 --order 4 --tend 100 --seed 123
```

A、B、C、D 真值矩阵也会分别保存为 CSV。C 和 D 在递推中作为已知矩阵固定，A、B 作为辨识参数；参数长度推广为 `n0 × (n0 + q)`。只包含一个 subplot 的 SVG 图会自动使用 1100×680 画布和约 495 像素高的绘图区。

## 目录

- `src_matlab/`：原 MATLAB 实现（全部 `.m` 文件和 `identified_poles.mlx`）。
- `src/types.jl`：配置、状态空间模型、数据和结果类型。
- `src/simulation.jl`：一阶保持（FOH）精确离散化及快网格仿真。
- `src/inputs.jl`：多正弦、正弦、伪随机、阶跃、斜坡和随机输入。
- `src/sampling.jl`：三种输出采样模式、观测合并及时间轴对齐。
- `src/identification.jl`：初始化、共享状态灵敏度、两种参数更新和可选 KF。
- `src/metrics.jl`：参数、输出、状态、极点和数值一致性指标。
- `src/plotting.jl`：无第三方依赖的 SVG 图形输出（单子图自动撑满 1100×680 图幅）。
- `src/experiments.jl`：四组调度、随机 MIMO 配置、CSV 表格和 Julia 快照保存。
- `scripts/run_experiment.jl`：默认系统命令行入口。
- `scripts/run_random_mimo.jl`：随机 MIMO 实验入口（默认 4 输入、5 输出、4 阶状态），额外输出真实响应图、真值矩阵 CSV 和特征值 CSV。
- `test/runtests.jl`：自动化测试。

## 与原文件的对应关系

下表 MATLAB 列的文件名均位于 `src_matlab/` 目录下（运行 MATLAB 时需将当前文件夹切到 `src_matlab/`）：

| MATLAB（`src_matlab/`） | Julia |
| --- | --- |
| `script_RGIA_NUSM.m` | `run_experiment`、`scripts/run_experiment.jl` |
| `gen_model_data_3I3O.m`、`genIOforRGIA.m` | `generate_model_data`、`generate_io_data` |
| `genInput.m`、`multisin.m`、`PRS.m`、`MakeM.m` | `generate_input`、`make_m_sequence`、`pseudo_random_sequence` |
| `downsample_RGIA_NUSM.m`、`make_NUSM_sequence.m` | `downsample`、`make_nusm_sequence` |
| `initial_identmodel.m` | `initial_identification_model` |
| `calcPsi.m` | `sensitivity_discretization`、`propagate_sensitivities` |
| `iteration_RGIA_NUSM_p.m`、`iteration_RGIA_NUSM.m` | `identify(mode=:partial/:full, kalman=true/false)` |
| `plot_figures.m` 及各 `plot_*.m` | `evaluate`、`save_all_figures` |
| `assert_equal.m` | Julia `Test` 标准库 |

`src_matlab/iteration_RGIA_NUSM_v1.m` 是主脚本未调用的历史算法，不作为重复实现继续维护；当前四种正式实验组合全部覆盖。`src_matlab/identified_poles.mlx` 的手填矩阵分析由返回模型、极点指标和图形替代。

## 许可证

项目统一使用 `MITNC-1.0`（SPDX 标识 `LicenseRef-MITNC-1.0`，全文见根目录 `LICENSE`）。`src/`、`scripts/` 和 `test/` 下的所有 Julia 文件都带有与 MATLAB 文件一致的三行版权声明和 SPDX 头，`Project.toml` 中也声明了 `license = "LicenseRef-MITNC-1.0"`；自动化测试包含对应的文件头检查。

## 数值约定与有意修正

1. **输入插值。** MATLAB `lsim` 默认对连续系统使用线性输入插值。Julia 版用增广矩阵指数实现同样的 FOH 关系，不用零阶保持替代。
2. **灵敏度。** 原代码为 18 个参数各复制一份状态，形成 108 维辅助模型。Julia 版共享一份辅助状态并保存 18 列导数，数学关系相同；测试用所有参数、所有输出的中心差分逐列核验。
3. **模型一致性。** 候选 A 不稳定时同时沿用上一组已接受的 A、B。返回模型来自同一组实际接受的参数，不再把旧 A 与最后的候选 B 混合。
4. **RMSE。** 输出指标只在有效观测上计算，状态指标使用全部对应残差；均为 `sqrt(mean(residual.^2))`。缺失输出的占位值不会影响指标。
5. **复现。** Julia 随机数序列与 MATLAB 不同，相同种子不表示跨语言数据相同。同一 Julia 版本和种子可复现输入、噪声及掩码。
6. **保留的历史行为。** 首行输出仍为零初始化占位，递推从第二个序列点开始；过程噪声仍先进入状态、当步输出仍取自加噪前状态。这两点涉及论文假设，未在迁移中擅自改变。
7. **缓存。** Julia 入口直接生成数据，不读取原 `.mat` 工作区缓存。结果同时保存为 CSV 和 Julia 原生快照；`.jls` 适合在同版本 Julia 中重新加载，长期交换建议使用 CSV。
