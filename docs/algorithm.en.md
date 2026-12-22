# RGIA_NUSM: Code Walkthrough and Recursive Identification

> [中文版](algorithm.md) · [Source revision bb7c0df](https://github.com/neeboy/RGIA_NUSM/tree/bb7c0df) · [Quick start](../README.en.md#quick-start) · [Code review in Chinese](code-review.md)

Suppose the system records inputs every 0.1 seconds. The last two output observations were 0.3 seconds apart, and only channel 2 was measured at the second observation. How does the algorithm use the intervening inputs? How many parameters can it update with just one measurement?

**Inputs drive predictions. Output observations trigger updates.** The algorithm first propagates the model over the entire 0.3-second interval using all input samples. It then computes how sensitive output 2 is to each of the 18 parameters. Multiplying a scalar prediction error by an 18-element gain vector gives a parameter correction. A single measurement informs only one direction in parameter space. Identifying all parameters depends on subsequent inputs and observations.

This guide follows that example through the MATLAB code. The equations describe the implementation so you can compare them with workspace variables at breakpoints. The final section lists assumptions that still need verification against the paper.

## 1. How the main script runs the experiments

[script_RGIA_NUSM.m](../src_matlab/script_RGIA_NUSM.m) defines the reference system, prepares the data, runs four experiments, and plots the results. The dashed arrow marks the optional data generation path. By default, the script loads an existing file. Follow the [first-run instructions](../README.en.md#first-run) to create it.

```mermaid
flowchart TD
    A["script_RGIA_NUSM.m<br/>Reference model, noise, and sampling"]
    A -.-> B["gen_model_data_3I3O.m<br/>Build the continuous-time system"]
    B --> C["genIOforRGIA.m + genInput.m<br/>Generate inputs, outputs, and states"]
    C --> D["downsample_RGIA_NUSM.m<br/>Select observations by channel"]
    D --> E[("MAT file")]
    A --> F["Load experiment data"]
    E --> F
    F --> G["make_NUSM_sequence.m<br/>Merge observation times and keep all inputs"]
    G --> H["iteration_RGIA_NUSM_p.m<br/>Observed channels only, KF on and off"]
    G --> I["iteration_RGIA_NUSM.m<br/>All channels, KF on and off"]
    H --> J["plot_figures.m<br/>Evaluate and plot each run"]
    I --> J
    J --> K["Parameters, outputs, recursive and simulated states,<br/>and real parts of poles"]
```

All four runs use the same data. Each call initializes a fresh model, so parameters never carry over between runs. The numeric suffix on a workspace variable identifies its run.

| Run | Handling missing channels | Kalman filter (KF) | Initial state for the next interval |
| --- | --- | --- | --- |
| 1 | Use observed channels only | On | Previous row of `x_hats1` |
| 2 | Use observed channels only | Off | Previous row of `x_preds2` |
| 3 | Keep all channels, set missing innovations to zero | On | Previous row of `x_hats3` |
| 4 | Keep all channels, set missing innovations to zero | Off | Previous row of `x_preds4` |

Compare runs 1 and 2 or runs 3 and 4 to isolate the effect of the KF within each update method. Comparisons across methods also reflect different tuning parameters, including the forgetting factor discussed in Section 6.

## 2. Aligning the two time scales

### 2.1 Simulation on the fast grid

The example has three states, three inputs, and three outputs. The noise-free continuous-time model is

$$
\dot x(t)=Ax(t)+Bu(t),\qquad y(t)=Cx(t)+Du(t),\qquad C=I_3,\quad D=0.
$$

[genIOforRGIA.m](../src_matlab/genIOforRGIA.m#L38) calls `lsim` between consecutive fast samples. Let $\bar x_i,\bar y_i$ denote the endpoint values before this step’s noise is added. The code stores

$$
X_i=\bar x_i+w_i,\qquad Y_i=\bar y_i+v_i,\qquad i=2,\ldots,N.
$$

The initial state $X_{i-1}$ for this interval already includes earlier process noise. The current disturbance $w_i$ enters the next interval through its initial state. The current output comes from the simulation before adding $w_i$. The first state is random. Output assignments begin at row 2, so MATLAB fills row 1 with zeros.

The [downsampling function](../src_matlab/downsample_RGIA_NUSM.m) keeps all inputs by default. In random mode, it retains the three outputs at each fast sample with probabilities $1/3$, $1/5$, and $1/8$, respectively. Synchronous mode samples all three channels every three fast periods. Asynchronous mode cycles through the channels one at a time.

### 2.2 Mapping fast samples to updates

Let $i$ index the fast grid and $k$ index the update sequence. The corresponding fast-grid row $i_k$ is `idx_y_seq(k)`. With $h$ equal to `fastTs`, the observation time and elapsed interval are

$$
t_k=(i_k-1)h,\qquad \Delta_k=(i_k-i_{k-1})h.
$$

[make_NUSM_sequence.m](../src_matlab/make_NUSM_sequence.m) takes the union of the observed row indices across channels and always includes row 1 for initialization. Simultaneous observations trigger a single update. The loop starts at $k=2$ even if the first row contains measurements.

In this illustrative sequence, the mask lists channels 1, 2, and 3 from left to right. A 1 marks an observation.

| Fast row i | Time (s) | Mask | Sequence row k | Action |
| ---: | ---: | :---: | :---: | --- |
| 1 | 0.0 | 000 | 1 | Initialize |
| 2 | 0.1 | 101 | 2 | Update using channels 1 and 3 |
| 3 | 0.2 | 000 | — | Retain input |
| 4 | 0.3 | 000 | — | Retain input |
| 5 | 0.4 | 010 | 3 | Update using channel 2 |

Here `idx_y_seq = [1; 2; 5]`. At $k=3$, the model advances from row 2 to row 5. The interval spans three fast periods, so `lsim` receives four input rows including both endpoints.

```matlab
% Input segment for k = 3 in the example above
k = 3;
rows = idx_y_seq(k-1):idx_y_seq(k);          % 2:5
Ut = useq(rows,:);                            % 4 × 3
time = data_NUSM.Input{1}.time;
Tu = time(rows) - time(rows(1));              % [0; 0.1; 0.2; 0.3]
obs = find(data_NUSM.output_downsample(rows(end),:));  % 2
```

`useq` retains all $N$ input rows, while `yseq` has only $M$ rows. Missing outputs in `yseq` are zero-filled. Check `output_downsample(i_k,2)` to distinguish a measured zero on channel 2 from a missing value.

## 3. Execution order within one update

Both the [observed-channel implementation](../src_matlab/iteration_RGIA_NUSM_p.m#L41) and the [all-channel implementation](../src_matlab/iteration_RGIA_NUSM.m#L41) follow this sequence. Each iteration selects the model for the interval, predicts the output, computes sensitivities, and updates the parameters. Turning off the KF skips state correction only.

```mermaid
flowchart TD
    A["Read prior parameters, states,<br/>covariances, and auxiliary states"] --> B["Select input segment and observed channels"]
    B --> C{"Do all eigenvalues of candidate A<br/>have real parts at most −0.1?"}
    C -->|Yes| D["Build A and B from candidate parameters"]
    C -->|No| E["Reuse the previous A and B"]
    D --> F["Fix the model and inputs for this interval"]
    E --> F
    F --> G["lsim: predict state and output"]
    F --> H["calcPsi: compute sensitivities<br/>and save auxiliary states"]
    G --> I["Innovation = measurement − prediction"]
    I --> J["Update innovation covariance"]
    J --> K["Compute parameter gain and update P and θ"]
    H --> K
    K --> L{"KF enabled?"}
    L -->|Yes| M["Correct the state using the same model and innovation"]
    L -->|No| N["Keep the predicted state"]
    M --> O["Advance to the next observation interval"]
    N --> O
```

Both paths use the same matrices and input segment. The two `lsim` calls execute sequentially with separate initial conditions. The KF still uses the matrices from this interval’s prediction. The new parameters enter model construction on the next iteration.

## 4. From the parameter vector to the prediction model

[initial_identmodel.m](../src_matlab/initial_identmodel.m) builds the model from each output’s structure index. With `ni = 1`, the initial $\hat A$ has −0.5 on the diagonal and 0.003 elsewhere. Every entry of $\hat B$ is 0.003. The identification function removes the nine trailing entries for $D$, leaving

$$
\theta=[a_{11},a_{12},a_{13},a_{21},\ldots,a_{33},
b_{11},b_{12},b_{13},b_{21},\ldots,b_{33}]^\mathsf{T}.
$$

The main script stores the true parameters in `theta0` and the initial estimate in `Theta_matrix(1,:)`. MATLAB reshapes arrays column by column, so transpose each result to recover the matrices stored row by row.

```matlab
theta = Theta_matrix1(k-1,:);
A_candidate = reshape(theta(1:9), 3, 3).';
B_candidate = reshape(theta(10:18), 3, 3).';
```

If $\max_j \operatorname{Re}\lambda_j(\hat A)\leq -0.1$, the algorithm accepts both candidate matrices. Otherwise, it restores the previous A and keeps the previous B. **This fallback affects the prediction model. The parameter vector continues to evolve from its current value.**

For the matrices $\hat A,\hat B$ actually used in the interval, the continuous-time state prediction is

$$
x_k^- = e^{\hat A\Delta_k}x_{k-1}^{\mathrm{start}}
+\int_0^{\Delta_k} e^{\hat A(\Delta_k-\tau)}\hat B\,u(t_{k-1}+\tau)\,d\tau.
$$

The code calls `lsim` on the full input segment and retains the final state and output. The initial condition $x_{k-1}^{\mathrm{start}}$ is the previous corrected or predicted state. Both modes start their first prediction from zero.

## 5. How calcPsi computes parameter sensitivities

The prediction error measures the discrepancy between model and observation. Sensitivities tell us how a small parameter change affects the predicted output. [calcPsi.m](../src_matlab/calcPsi.m) builds an auxiliary system for each parameter.

### 5.1 Six states per parameter

Treat the model parameters as constant over one interval. Define $s_j=\partial x/\partial\theta_j$, $A_j=\partial\hat A/\partial\theta_j$, and $B_j=\partial\hat B/\partial\theta_j$. Differentiating the state equation gives

$$
\dot s_j=\hat A s_j+A_jx+B_ju.
$$

Stacking the original state and its sensitivity gives the block matrices `pjA` and `pjB` used in the code.

$$
\frac{d}{dt}
\begin{bmatrix}x\\s_j\end{bmatrix}
=
\begin{bmatrix}\hat A&0\\A_j&\hat A\end{bmatrix}
\begin{bmatrix}x\\s_j\end{bmatrix}
+
\begin{bmatrix}\hat B\\B_j\end{bmatrix}u.
$$

For example, $\theta_2=a_{12}$ gives an $A_2$ with a single 1 in row 1, column 2 and $B_2=0$. The first sensitivity equation gains a forcing term $x_2$. For $\theta_{11}=b_{12}$, the corresponding forcing term is $u_2$.

### 5.2 Simulating all 18 auxiliary systems together

```mermaid
flowchart LR
    U["Shared input segment U"] --> A["Parameter 1<br/>3 states + 3 derivatives"]
    U --> B["Parameters 2 to 17<br/>6 states each"]
    U --> C["Parameter 18<br/>3 states + 3 derivatives"]
    A --> D["Multiply state derivatives by<br/>the selected rows of C"]
    B --> D
    C --> D
    D --> E["Reshape endpoint values<br/>One row per parameter, one column per output"]
```

The 18 blocks form a single 108-state auxiliary model. Each row of `Dtheta_X_matrix` holds all 108 values, including a copy of the state in each block. For the $\ell$-th selected channel $c_\ell$, the endpoint output is arranged as

$$
\Psi_k[j,\ell]=C_{c_\ell,:}\,s_j(t_k),\qquad
\Psi_k\in\mathbb R^{18\times d}.
$$

Here $d$ counts the output channels used in this update. In Section 2, the observed-channel method selects channel 2 alone, producing an $18\times1$ vector. The all-channel method produces an $18\times3$ matrix.

**The auxiliary system and KF carry their states forward separately.** The [main model](../src_matlab/iteration_RGIA_NUSM_p.m#L99) can start from a KF-corrected state. The [auxiliary model](../src_matlab/iteration_RGIA_NUSM_p.m#L124) starts from its own previous endpoint. Interpreting these block derivatives as the exact gradient of the entire closed-loop prediction requires accounting for parameter changes, state corrections, and model fallback across intervals.

## 6. How missing observations affect the parameter update

### 6.1 Quantities used by each method

Form $M_k$ by selecting the rows of the identity matrix that correspond to observed channels. When only channel 2 is observed, $M_k=[0\;1\;0]$. The difference $\delta=y_2-\hat y_2$ between its measurement and prediction is the innovation.

| Quantity | [Observed channels only](../src_matlab/iteration_RGIA_NUSM_p.m#L132) | [All channels](../src_matlab/iteration_RGIA_NUSM.m#L128) |
| --- | --- | --- |
| Innovation $e_k$ | Scalar $\delta$ | Column vector $[0,\delta,0]^\mathsf{T}$ |
| Observation matrix $H_k$ | $M_k C$ | $C$ |
| Sensitivity $\Psi_k$ | Column 2 only | All three columns |
| Covariance $R_k$ | Update and write back the second diagonal entry of `Sigma_y` | Update all of `Sigma_y` |
| Update rate $\rho$ | 0.0005 | 0.001 |
| Forgetting factor $\mu$ (`1 - rho_k`) | 0.998 | 0.995 |

For any observation set, the observed-channel method uses $R_{\mathrm{old}}=M_k\Sigma_y M_k^\mathsf{T}$, while the all-channel method uses $R_{\mathrm{old}}=\Sigma_y$. Both update the selected matrix using the current innovation.

$$
R_k=\operatorname{sym}\left((1-\rho)R_{\mathrm{old}}+\rho e_ke_k^\mathsf{T}\right).
$$

When only channel 2 is observed, the first method leaves the variances of channels 1 and 3 unchanged. The second method assigns zero innovations to those channels, multiplying their variances by $1-\rho$. Even with identical errors on the observed channel, subsequent gains can differ.

### 6.2 From innovation to parameter correction

The parameter covariance $P$ starts at $0.01I_{18}$ and `Sigma_y` starts at $0.01I_3$. The symbol $^\dagger$ denotes `pinv`. The [symmetrization function](../src_matlab/assure_symmetry.m) computes $\operatorname{sym}(Z)=(Z+Z^\mathsf{T})/2$.

$$
\begin{aligned}
S_k &= \Psi_k^\mathsf{T}P_{k-1}\Psi_k+\mu R_k,\\
K_k &= P_{k-1}\Psi_k\operatorname{sym}(S_k^\dagger),\\
P_k &= \mu^{-1}\operatorname{sym}\left(P_{k-1}-K_k S_k K_k^\mathsf{T}\right),\\
\theta_k &= \theta_{k-1}+K_k e_k.
\end{aligned}
$$

For one observed channel in the first method, let $\psi$ be the sensitivity column for channel 2 and $r$ the updated scalar variance. When the denominator is nonzero, the parameter increment reduces to

$$
\Delta\theta_k=
\underbrace{\frac{P_{k-1}\psi}{\psi^\mathsf{T}P_{k-1}\psi+\mu r}}_{18\times1}
\,\delta .
$$

This answers the opening question. Each gain component sets the direction and size of one parameter adjustment. If $\delta=0$, the parameters stay fixed but $P_k$ can still change. This explains why assigning a zero innovation to a missing channel can yield a different result from omitting it.

## 7. How the KF affects the next prediction

The parameter gain $K_k$ updates 18 parameters. The state gain $G_k$ updates three states. Both use the same innovation and updated $R_k$, with separate covariances `P` and `Px`.

The [state correction step](../src_matlab/iteration_RGIA_NUSM_p.m#L205) computes the transition matrix using the actual observation interval. The state covariance $P^x$ starts at $0.01I_3$. The algorithm adds a fixed $Q=0.05I_3$ once per observation interval.

$$
\begin{aligned}
\Phi_k &= \exp(\hat A\Delta_k),\\
P_k^{x,-} &= \operatorname{sym}(\Phi_k P_{k-1}^{x,+}\Phi_k^\mathsf{T}+Q),\\
S_k^x &= \operatorname{sym}(H_kP_k^{x,-}H_k^\mathsf{T}+R_k),\\
G_k &= P_k^{x,-}H_k^\mathsf{T}(S_k^x)^\dagger,\\
P_k^{x,+} &= \operatorname{sym}(P_k^{x,-}-G_kS_k^xG_k^\mathsf{T}),\\
x_k^+ &= x_k^-+G_ke_k.
\end{aligned}
$$

In the single-channel example, $G_k$ has dimensions $3\times1$ for the observed-channel method. Correlations between states can allow a measurement of channel 2 to correct states 1 and 3 as well. The next interval starts from $x_k^+$. With KF disabled, the algorithm skips this step and carries forward $x_k^-$.

## 8. Checking results in the MATLAB workspace

Choose one run before inspecting the workspace. The examples below use run 1. The sequence length $M$ includes the initialization row.

| Question | Where to look | Interpretation |
| --- | --- | --- |
| Which channels were observed? | `find(data_NUSM.output_downsample(idx_y_seq(k),:))` | Index the mask by fast-grid row. |
| How much did the KF change the state? | `x_hats1(k,:) - x_preds1(k,:)` | Correction at the same instant. Meaningful only with KF enabled. |
| How did the parameters change? | `Theta_matrix1`, size $M\times18$ | The first nine columns encode A and the last nine encode B. |
| How close is the recursive estimate to the true state? | `X(idx_y_seq,:) - x_hats1` | Align the fast-grid reference with the update sequence first. |
| Does the final model reproduce the outputs? | `lsim` in [plot_figures.m](../src_matlab/plot_figures.m#L12) | This simulates the entire input with the final model. Evaluate it separately from online predictions. |
| What are the poles of the returned model? | `pole(identmodel1)` | The plot shows only the real parts of poles derived from the parameter history. |

Compare the last parameter row with the returned model using the following code.

```matlab
last = Theta_matrix1(end,:);
A_last = reshape(last(1:9), 3, 3).';
B_last = reshape(last(10:18), 3, 3).';
gap_A = norm(A_last - identmodel1.A, 'fro')
gap_B = norm(B_last - identmodel1.B, 'fro')
```

[At the end of the loop](../src_matlab/iteration_RGIA_NUSM_p.m#L266), the code rebuilds only B from the last row. A retains the matrix used for the last prediction, so `gap_A` can be nonzero. Specify which matrices you use when reporting performance.

### Interpreting the results

- **Error metrics.** The loop logs `sqrt(J/sample_count)`, the root mean square of observed innovations over a reporting interval. In the [plotting script](../src_matlab/plot_figures.m#L20), `std_y`, `std_iter_x`, and `std_x` use $\sqrt{\lVert E\rVert_F/n}$. The standard RMSE for the same $n$ valid residuals is $\lVert E\rVert_F/\sqrt n$.
- **Noise assumptions.** The simulation injects process noise with variance $0.05^2$ at each fast step. The KF adds a fixed $Q$ per observation interval. Record both the magnitudes and the time scales when reproducing a run.
- **Saving results.** Unnumbered variables refer to run 4 when the script finishes. Figure filenames encode only the sampling mode and KF setting. Runs 3 and 4 overwrite the figures from runs 1 and 2, respectively. See the [README](../README.en.md#interpreting-the-four-experiments) for instructions on keeping all figures.

### Further reading

- The [citation and BibTeX entry](../README.en.md#citation) identify the related 2009 paper by Ni and Xiao.
- The [code review in Chinese](code-review.md) proposes tests for noise timing, partial observations, finite-difference sensitivity checks, and model consistency. This guide describes the current implementation. Its equations have yet to be checked against the paper or verified numerically.
