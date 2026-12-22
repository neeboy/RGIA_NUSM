# RGIA_NUSM：A Recursive Identification Method for Non-uniformly Sampled Systems （非均匀采样系统的一种递推辨识方法）

[简体中文](README.md) · **English**

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](LICENSE)

This repository explores stochastic recursive identification for non-uniformly sampled multirate systems (NUSM). Given inputs sampled at a fixed fast rate and outputs observable on only a subset of channels at each time step, it recursively estimates the state matrix `A` and input matrix `B` of a continuous-time state-space model.

The repository provides two implementations: the original MATLAB implementation (`src_matlab/`, with a third-order 3-input × 3-output example fixing `C = eye(3)` and `D = zeros(3)`, leaving 18 parameters to estimate) and a modular Julia implementation (`src/`, supporting arbitrary state orders and non-square input/output dimensions with known `C` and `D`).

Each run executes four experiments on the same dataset. They compare two ways of handling missing observations (`partial`: observed channels only; `full`: full-channel update with zero-filled missing innovations), each with and without a Kalman filter (KF) for state correction.

If you use the code, algorithm implementation, or experimental results in your research, please [cite the paper](#citation).

The [code walkthrough](docs/algorithm.en.md) explains how the MATLAB algorithm aligns samples, updates parameters, and applies Kalman filtering.

## Julia implementation (quickest way to run)

The Julia package requires Julia ≥ 1.10. Its numerical core, plotting, and tests use only the standard library—no MATLAB toolboxes, third-party Julia packages, `.mat` caches, or workspace setup are needed:

```sh
# Run the full test suite (158 tests, including MITNC-1.0 license header checks)
julia --project=. -e 'using Pkg; Pkg.test()'

# 3×3 baseline system: quick check (Tend = 100 s) and full-scale run (Tend = 2000 s, 20 SVG figures)
julia --project=. scripts/run_experiment.jl --quick --figures --output results/quick
julia --project=. scripts/run_experiment.jl --seed 0 --figures --output results/full

# Random MIMO experiments: default 4 inputs × 5 outputs, order 4
julia --project=. scripts/run_random_mimo.jl --inputs 4 --outputs 5 --order 4 --tend 100 --seed 123
julia --project=. scripts/run_random_mimo.jl --inputs 4 --outputs 5 --order 4 --tend 2000 --seed 123 --output results/random_mimo_4x5_long
```

Key features:

- **General dimensions**: parameter length `n0 × (n0 + q)` (row-major `A` then `B`); `C` and `D` are held fixed as known matrices, including non-identity `C` and nonzero `D`.
- **Non-overwriting outputs**: each run saves per-group parameter histories, accepted parameters, `metrics.csv`, run manifest, and a reloadable `experiment.jls` snapshot, plus 20 group-specific SVG figures. `run_random_mimo.jl` additionally writes `A.csv`–`D.csv`, eigenvalues, and a true-response figure.
- **Adaptive figure layout**: figures with a single subplot fill a 1100×680 canvas; multi-channel figures stack one panel per channel. CLI flags `--input ms|sin|pr|st|rp|rd` and `--downsampling random|async|sync` select excitation and sampling modes.
- **Standard error metrics**: RMSE uses `sqrt(mean(e.^2))` (output residuals restricted to valid observations), and the returned model always matches the accepted parameters.

Documentation:

- [Julia migration notes](docs/julia-migration.md): MATLAB-to-Julia file/function mapping and numerical conventions.
- [Julia test report](docs/julia-test-report.md): 158 passing automated tests and sensitivity checks against finite differences.
- [Experiment report](docs/experiment-report.md) (in Chinese): full metrics, committed figures, and analysis for the 3×3 baseline and the 4×5 random MIMO short- and long-horizon runs.

### Key experimental findings

- **3×3 baseline (Tend = 2000 s)**: parameter MAE is 0.0158–0.0276 across the four runs. Enabling KF reduces recursive state RMSE from ~0.50–0.59 to ~0.10 and avoids frequent stability fallbacks.
- **4×5 random MIMO (32 parameters)**: at short horizon (Tend = 100 s) parameters are far from converged (MAE 0.77–0.92). At Tend = 2000 s, `partial` + KF reaches **0.0259**.
- **Hidden divergence in `full` without KF**: in the long-horizon 4×5 run, its poles remain stable (complex eigenvalue error 0.167), yet matrix entries of `A` drift badly, driving parameter MAE to **6.12**. `partial` + KF is the recommended default.

## Repository layout

- `src_matlab/`: original MATLAB sources (`.m` scripts/functions and `identified_poles.mlx`).
- `src/`: Julia package `RGIANUSM` source files (pure Julia).
- `scripts/` and `test/`: Julia CLI entry points and automated tests.
- `docs/`: algorithm walkthrough, code review, Julia migration/test reports, experiment report, and committed figures (`docs/figures/`).
- `results/`: local Julia experiment outputs (gitignored).

The sections below describe the original MATLAB implementation.

## Quick start

You need MATLAB and Control System Toolbox for `ss`, `pole`, and `lsim`. Set MATLAB’s current folder to `src_matlab/` (for example, run `cd src_matlab` after starting MATLAB at the repository root) and check that it is writable. Both `.mat` caches and `.fig` files are written to `src_matlab/`. Save any workspace variables and figures you want to keep. The script starts with `clear` and `close all`.

### First run

The [main script](src_matlab/script_RGIA_NUSM.m) calls `load(save_file)` by default. The repository excludes `*.mat` files, so you need to generate `data_NUSM_random.mat` before the first run. You can do this without editing the source.

1. Open `src_matlab/script_RGIA_NUSM.m` in the MATLAB Editor. Set a breakpoint on `load(save_file)` and run the script.
2. When MATLAB pauses, the model parameters and filename are ready. Run the following code in the Command Window.

   ```matlab
   rng(0, 'twister')  % Optional fixed seed for reproducible data generation
   [data_NUSM, IOdata] = gen_model_data_3I3O(sysparam, IST_factors, OST_factors);
   fastInput = IOdata.Input;
   fastOutput = IOdata.Output;
   X = IOdata.X;
   save(save_file, 'data_NUSM', 'fastInput', 'fastOutput', 'sysparam', 'X', 'IOdata')
   ```

3. Remove the breakpoint and click **Continue**. The script loads the saved data, runs all four experiments, and plots the results.

Alternatively, uncomment the five lines immediately above `load(save_file)` that generate and save the data. This regenerates and overwrites the file on every run. To reuse the dataset, comment out those lines again after the first run.

### Repeat an experiment

With a matching data file in `src_matlab/` and MATLAB’s current folder set to `src_matlab/`, run the following command.

```matlab
script_RGIA_NUSM
```

**Regenerate the data after changing the configuration.** The filename `data_NUSM_<sampling_mode>.mat` identifies only the sampling mode. Loading the file overwrites `sysparam` after the script has already computed `theta0`, `eigA`, `fastTs`, and `Tend`. An outdated file can cause mismatched time dimensions or comparisons against the wrong reference values.

## Experiment configuration

Edit [script_RGIA_NUSM.m](src_matlab/script_RGIA_NUSM.m) to change these settings. All parameters are fields of `sysparam` unless marked as standalone variables.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `n0`, `p`, `q` | `3`, `3`, `3` | Numbers of states, outputs, and inputs |
| `A`, `B`, `C`, `D` | Defined in the script | Reference matrices of the continuous-time state-space model |
| `fastTs`, `Tend` | `0.1`, `2000` | Fast sampling period and simulation end time, giving 20,001 points including time zero |
| `type`, `PEV` | `'ms'`, `50` | Multisine excitation with 50 sinusoidal components per reference pole |
| `process_noise`, `output_noise` | Both `0.05^2` | Process noise variance and output measurement noise variance, respectively, as used by the data generator |
| `downsampling_type` | `'random'` | Output sampling mode |
| `IST_factors` (standalone) | `[1 1 1]` | All three inputs retain the full fast sampling grid |
| `OST_factors` (standalone) | `[3 5 8]` | Mean interval between observations for each output in random mode, in multiples of the fast sampling period |
| `DEBUG` (standalone) | `false` | Set to `true` to shorten the simulation to 1,000 fast intervals and print diagnostics |

The [output downsampling function](src_matlab/downsample_RGIA_NUSM.m) supports three modes.

| Mode | Sampling rule for the three-output example |
| --- | --- |
| `random` | At each step, retain channels 1, 2, and 3 independently with probabilities 1/3, 1/5, and 1/8. Several channels or none may be observed. |
| `async` | Sample one channel per fast step, cycling through channels 1, 2, and 3. |
| `sync` | Sample all three channels together every three fast periods, starting at the first point. |

In `async` and `sync` modes, the output count `p` determines the period and the function ignores `OST_factors`. Keep `IST_factors = [1 1 1]` because later steps use the first input’s time axis to index all outputs and combine the full input sequences into columns.

## Recursive identification and data structures

1. [gen_model_data_3I3O.m](src_matlab/gen_model_data_3I3O.m) creates the system. [genIOforRGIA.m](src_matlab/genIOforRGIA.m) calls `lsim` at each step and adds noise. The generator retains the full input, output, and state trajectories before downsampling each channel.
2. [make_NUSM_sequence.m](src_matlab/make_NUSM_sequence.m) combines all times when at least one output is observed. It also retains the first fast sample for initialization. Updates start at row 2.
3. [initial_identmodel.m](src_matlab/initial_identmodel.m) initializes the model. Each update uses all input samples between consecutive observations to predict the state. [calcPsi.m](src_matlab/calcPsi.m) computes the sensitivity of the outputs to the parameters. The prediction error drives the parameter update. With KF enabled, the corrected state initializes the next prediction.
4. [plot_figures.m](src_matlab/plot_figures.m) simulates the identified model and compares parameter estimates, outputs, recursive state estimates, simulated states, and the real parts of the poles.

Let `N` be the number of fast samples and `M = numel(t_y_seq)` the number of points in the update sequence, including the initial point.

| Variable | Shape or contents |
| --- | --- |
| `fastInput`, `fastOutput`, `X` | Each is `N × 3`. They contain the inputs, outputs, and simulated states before downsampling. |
| `data_NUSM.Input{i}`, `data_NUSM.Output{i}` | Actual sample times and values for channel i in the fields `time` and `value` |
| `data_NUSM.output_downsample` | `N × 3` observation mask. A 1 marks an observed channel. |
| `idx_y_seq`, `t_y_seq` | Indices of the update points on the fast grid and their corresponding times |
| `useq`, `yseq` | Inputs are `N × 3` and outputs are `M × 3`. Missing outputs are filled with zeros. Use the mask to distinguish them from measured zeros. |

## Interpreting the four experiments

| Workspace suffix | Function | KF | Update rule |
| --- | --- | --- | --- |
| `1` | [iteration_RGIA_NUSM_p](src_matlab/iteration_RGIA_NUSM_p.m) | On | Use only the sensitivities and covariance submatrix for observed channels. |
| `2` | Same as 1 | Off | Same as 1 |
| `3` | [iteration_RGIA_NUSM](src_matlab/iteration_RGIA_NUSM.m) | On | Compute sensitivities for all channels and set innovations for missing channels to zero. |
| `4` | Same as 3 | Off | Same as 3 |

Each run stores four numbered variables. `Theta_matrix` holds the `M × 18` parameter history, `identmodel` is the returned state-space model, `x_preds` contains state predictions, and `x_hats` contains KF-corrected states. Use `x_preds` when KF is off. At the end of the script, the unnumbered variables refer to run 4.

Use this example to compare the mean absolute error of the final parameter estimates across all four runs and extract the matrices for run 1.

```matlab
lastTheta = [Theta_matrix1(end,:); Theta_matrix2(end,:); ...
             Theta_matrix3(end,:); Theta_matrix4(end,:)];
mae = mean(abs(lastTheta - repmat(theta0, 4, 1)), 2)
A1 = reshape(lastTheta(1,1:9), 3, 3).'
B1 = reshape(lastTheta(1,10:18), 3, 3).'
modelPoles = pole(identmodel1)
```

- The parameter vector stores the rows of `A` followed by the rows of `B`. If any eigenvalue of a candidate `A` has a real part greater than `-0.1`, the algorithm reverts to the previous matrix. After the loop, it rebuilds only `B` from the last parameter row. As a result, `A1` may differ from `identmodel1.A`. Use the model object when analyzing the returned system.
- `theta__error_norm_1` is the mean absolute error of the final parameters. The script computes `std_y`, `std_iter_x`, and `std_x` as `sqrt(norm(E,'fro') / sample_count)`, which differs from the standard RMSE formula.
- Each run writes five `.fig` files with the prefixes `Theta`, `identmodel`, `iterated state_error`, `state_error`, and `Result`. **Filenames distinguish only the sampling mode and KF setting.** Runs 3 and 4 overwrite the figures from runs 1 and 2, respectively. To keep all figures, set a breakpoint before run 3, move the first two sets to another folder, and continue. To save the workspace results separately, run `save('results.mat', 'Theta_matrix*', 'identmodel*', 'x_preds*', 'x_hats*', 'theta0', 't_y_seq')`.

## Other files and limitations

- [genInput.m](src_matlab/genInput.m) selects the excitation signal and calls [multisin.m](src_matlab/multisin.m) by default. [PRS.m](src_matlab/PRS.m) and [MakeM.m](src_matlab/MakeM.m) generate pseudorandom sequences. The `sin` branch references an undefined symbolic variable `t` and may fail.
- [iteration_RGIA_NUSM_v1.m](src_matlab/iteration_RGIA_NUSM_v1.m) is an alternative implementation. Its calls are commented out in the main script. [identified_poles.mlx](src_matlab/identified_poles.mlx) compares poles using manually entered matrices and does not load results from the current run.
- This limitation applies to the original MATLAB implementation in `src_matlab/`: it fixes the structure index at `ni = 1` and its plotting code assumes three states. The Julia implementation supports arbitrary state orders, non-square input/output dimensions, and known non-identity `C` / nonzero `D` matrices.
- The main script includes an optional GNU Octave branch that loads the `control` package and selects `gnuplot`. Compatibility with the full workflow and figure export remains unverified.

## Citation

If you use this code, its implementation of the algorithm, or the experimental results in your research, please cite the following paper.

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

## License

This project uses the [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE). See the full license for exclusions and redistribution conditions. MATLAB files in `src_matlab/` and Julia files in `src/`, `scripts/`, and `test/` all carry `SPDX-License-Identifier: LicenseRef-MITNC-1.0` in their headers.
