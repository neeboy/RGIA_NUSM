# RGIA_NUSM 代码逻辑与递推辨识原理

> [English](algorithm.en.md) · 对应 [bb7c0df](https://github.com/neeboy/RGIA_NUSM/tree/bb7c0df) · [运行说明](../README.md#快速开始) · [代码审查清单](code-review.md)

假设输入每隔 0.1 秒记录一次，最近两次输出观测却相隔 0.3 秒，而且第二次只测到了第 2 路。算法如何利用中间的输入？只有一个测量值，能更新多少个参数？

**输入决定如何向前预测，输出决定何时校正。** 程序先用这 0.3 秒内的完整输入推进模型，再计算第 2 路输出对全部 18 个参数的灵敏度。一个标量预测误差乘以一个 18 维增益向量，就能给出一次参数修正。一次修正只提供一个方向的信息，能否辨识全部参数还取决于后续输入和观测。

本文沿这条数据路径解释当前 MATLAB 实现。公式按源码整理，便于对照变量和断点。涉及论文假设的细节另列于文末。

## 1. 从主脚本看整个实验

[script_RGIA_NUSM.m](../src_matlab/script_RGIA_NUSM.m) 负责设置仿真真值、准备数据、调度四组实验和绘图。下图的虚线表示可选的数据生成路径。当前脚本默认直接加载已有文件，首次运行需按[首次运行说明](../README.md#首次运行)生成数据。

```mermaid
flowchart TD
    A["script_RGIA_NUSM.m<br/>定义真值、噪声和采样配置"]
    A -.-> B["gen_model_data_3I3O.m<br/>创建连续时间系统"]
    B --> C["genIOforRGIA.m + genInput.m<br/>生成输入、输出和真实状态"]
    C --> D["downsample_RGIA_NUSM.m<br/>按通道抽取观测"]
    D --> E[("MAT 文件")]
    A --> F["load：读取实验数据"]
    E --> F
    F --> G["make_NUSM_sequence.m<br/>合并观测时刻，保留完整输入"]
    G --> H["iteration_RGIA_NUSM_p.m<br/>部分通道，分别开关 KF"]
    G --> I["iteration_RGIA_NUSM.m<br/>全通道，分别开关 KF"]
    H --> J["plot_figures.m<br/>每组单独评估并绘图"]
    I --> J
    J --> K["参数、输出、递推状态、仿真状态、极点实部"]
```

四组共用同一份数据。每次调用递推函数都会重新初始化模型，上一组的最终参数不会传给下一组。工作区变量末尾的数字代表运行次序。

| 组号 | 处理缺失通道的方式 | 卡尔曼滤波（KF） | 下一段预测的初值 |
| --- | --- | --- | --- |
| 1 | 只取已观测通道 | 开 | `x_hats1` 的上一行 |
| 2 | 只取已观测通道 | 关 | `x_preds2` 的上一行 |
| 3 | 保留全部通道，缺失新息填零 | 开 | `x_hats3` 的上一行 |
| 4 | 保留全部通道，缺失新息填零 | 关 | `x_preds4` 的上一行 |

比较第 1、2 组或第 3、4 组，可以观察同一种更新方式下 KF 的影响。跨递推版本的比较还受遗忘因子等参数影响，详见第 6 节。

## 2. 两条时间轴如何对齐

### 2.1 快采样网格上的仿真

示例是三阶、三输入、三输出系统。无噪声的连续时间模型为

$$
\dot x(t)=Ax(t)+Bu(t),\qquad y(t)=Cx(t)+Du(t),\qquad C=I_3,\quad D=0.
$$

[genIOforRGIA.m](../src_matlab/genIOforRGIA.m#L38) 在相邻快采样点之间调用 `lsim`。记本段末端的无噪声计算结果为 $\bar x_i,\bar y_i$，代码保存

$$
X_i=\bar x_i+w_i,\qquad Y_i=\bar y_i+v_i,\qquad i=2,\ldots,N.
$$

这里“无噪声”仅指尚未加入本步噪声。上一时刻存储的 $X_{i-1}$ 已包含历史过程噪声。本步 $w_i$ 会进入下一段的初值，而本步输出取自加入 $w_i$ 之前的仿真。首行状态来自随机初值，输出从第 2 行开始赋值，首行由 MATLAB 补零。

[降采样函数](../src_matlab/downsample_RGIA_NUSM.m) 默认保留全部输入。随机模式下，三个输出在每个快采样点分别以 $1/3$、$1/5$、$1/8$ 的概率被保留。同步模式每三个快周期同时采三路，异步模式则按通道轮流采一路。

### 2.2 从快采样点到递推点

令 $i$ 表示快网格行号，$k$ 表示递推序号，$i_k$ 是 `idx_y_seq(k)`。以 $h$ 表示 `fastTs`，则

$$
t_k=(i_k-1)h,\qquad \Delta_k=(i_k-i_{k-1})h.
$$

[make_NUSM_sequence.m](../src_matlab/make_NUSM_sequence.m) 取所有通道观测行号的并集，并强制保留第 1 行用于初始化。多个通道同时到达时只递推一次。即使第 1 行有观测，循环也从 $k=2$ 开始。

下表是一个手工构造的时间片段。掩码从左到右依次表示第 1、2、3 路，1 表示该通道有观测。

| 快网格行号 i | 时间 / 秒 | 观测掩码 | 递推序号 k | 处理方式 |
| ---: | ---: | :---: | :---: | --- |
| 1 | 0.0 | 000 | 1 | 初始化 |
| 2 | 0.1 | 101 | 2 | 用第 1、3 路更新 |
| 3 | 0.2 | 000 | — | 保留输入 |
| 4 | 0.3 | 000 | — | 保留输入 |
| 5 | 0.4 | 010 | 3 | 用第 2 路更新 |

此时 `idx_y_seq = [1; 2; 5]`。当 $k=3$ 时，程序从第 2 行推进到第 5 行，跨越三个快周期，`lsim` 收到四行输入，包括起点和终点。

```matlab
% 取上表 k = 3 的输入片段
k = 3;
rows = idx_y_seq(k-1):idx_y_seq(k);          % 2:5
Ut = useq(rows,:);                            % 4 × 3
time = data_NUSM.Input{1}.time;
Tu = time(rows) - time(rows(1));              % [0; 0.1; 0.2; 0.3]
obs = find(data_NUSM.output_downsample(rows(end),:));  % 2
```

`useq` 保留全部 $N$ 行输入，`yseq` 只有 $M$ 行递推点。缺失输出在 `yseq` 中填零。判断第 2 路是否真的测得零值，需要查 `output_downsample(i_k,2)`。

## 3. 一次递推的执行顺序

[部分通道版](../src_matlab/iteration_RGIA_NUSM_p.m#L41)与[全通道版](../src_matlab/iteration_RGIA_NUSM.m#L41)共用以下执行顺序。每一轮都先确定本段要使用的模型，随后预测、计算灵敏度并更新参数。KF 开关只控制状态校正，关闭后参数仍然更新。

```mermaid
flowchart TD
    A["读取上一轮参数、状态、协方差和辅助状态"] --> B["截取完整输入段，找出末端可见通道"]
    B --> C{"候选 A 的所有极点实部<br/>是否均不大于 −0.1？"}
    C -->|是| D["从候选参数构造 A 和 B"]
    C -->|否| E["沿用上一段的 A 和 B"]
    D --> F["固定本段模型和输入"]
    E --> F
    F --> G["lsim 推进主模型<br/>得到预测状态和输出"]
    F --> H["calcPsi 推进辅助模型<br/>得到灵敏度并保存辅助状态"]
    G --> I["测量减预测，得到新息"]
    I --> J["更新新息协方差"]
    J --> K["计算参数增益，更新 P 和 θ"]
    H --> K
    K --> L{"启用 KF？"}
    L -->|是| M["用本段模型和同一新息校正状态"]
    L -->|否| N["保留预测状态"]
    M --> O["进入下一个观测区间"]
    N --> O
```

图中两条预测路径共享本段矩阵和输入。源码顺序执行两个 `lsim`，各自维护初值。参数更新后，本轮 KF 仍使用预测时的矩阵，新的参数要到下一轮才参与模型构造。

## 4. 从参数向量到预测模型

[initial_identmodel.m](../src_matlab/initial_identmodel.m) 按每个输出的结构指数初始化模型。当前 `ni = 1`，初始估计矩阵 $\hat A$ 对角元为 −0.5，非对角元为 0.003，$\hat B$ 所有元素均为 0.003。递推函数移除末尾对应 $D$ 的 9 个参数，剩下

$$
\theta=[a_{11},a_{12},a_{13},a_{21},\ldots,a_{33},
b_{11},b_{12},b_{13},b_{21},\ldots,b_{33}]^\mathsf{T}.
$$

主脚本中的 `theta0` 表示仿真真值。`Theta_matrix(1,:)` 才是辨识初值。MATLAB 按列重排数组，因此读取按行存放的两个矩阵时要转置。

```matlab
theta = Theta_matrix1(k-1,:);
A_candidate = reshape(theta(1:9), 3, 3).';
B_candidate = reshape(theta(10:18), 3, 3).';
```

若候选矩阵满足 $\max_j \operatorname{Re}\lambda_j(\hat A)\leq -0.1$，代码采用候选矩阵对。否则恢复旧的 A 并沿用旧的 B。**回退作用于预测模型，参数向量仍从原来的数值继续更新。**

给定本段实际使用的 $\hat A,\hat B$，连续时间预测关系为

$$
x_k^- = e^{\hat A\Delta_k}x_{k-1}^{\mathrm{start}}
+\int_0^{\Delta_k} e^{\hat A(\Delta_k-\tau)}\hat B\,u(t_{k-1}+\tau)\,d\tau.
$$

代码通过 `lsim` 对整段输入求解，只保留末端状态和输出。$x_{k-1}^{\mathrm{start}}$ 取上一轮的 KF 校正值或预测值。两种模式的第一个预测初值均为零。

## 5. calcPsi 如何计算参数灵敏度

预测误差说明模型偏了多少。灵敏度说明微调某个参数会把预测输出推向哪个方向。[calcPsi.m](../src_matlab/calcPsi.m) 为每个参数构造一个辅助系统。

### 5.1 单个参数对应六个状态

在一个区间内把模型参数视为常数。令 $s_j=\partial x/\partial\theta_j$，$A_j=\partial\hat A/\partial\theta_j$，$B_j=\partial\hat B/\partial\theta_j$。对状态方程逐项求导得到

$$
\dot s_j=\hat A s_j+A_jx+B_ju.
$$

把原状态和灵敏度叠在一起，就得到代码中的 `pjA` 和 `pjB`。

$$
\frac{d}{dt}
\begin{bmatrix}x\\s_j\end{bmatrix}
=
\begin{bmatrix}\hat A&0\\A_j&\hat A\end{bmatrix}
\begin{bmatrix}x\\s_j\end{bmatrix}
+
\begin{bmatrix}\hat B\\B_j\end{bmatrix}u.
$$

例如 $\theta_2=a_{12}$，此时 $A_2$ 仅第 1 行第 2 列为 1，其余为零，$B_2=0$。于是第一条灵敏度方程多出驱动项 $x_2$。若改看 $\theta_{11}=b_{12}$，对应驱动项变成 $u_2$。

### 5.2 把 18 个辅助系统合在一次仿真中

```mermaid
flowchart LR
    U["同一段输入 U"] --> A["参数 1<br/>3 个状态 + 3 个导数"]
    U --> B["参数 2 至 17<br/>每个参数各 6 维"]
    U --> C["参数 18<br/>3 个状态 + 3 个导数"]
    A --> D["按输出通道提取 C 的对应行乘以状态导数"]
    B --> D
    C --> D
    D --> E["取末端并重排<br/>每行一个参数，每列一个输出"]
```

代码将 18 个块拼成一个 108 维辅助状态空间模型。`Dtheta_X_matrix` 的每行保存这 108 个量，其中包含每个块内的状态副本。对参与计算的第 $\ell$ 个通道 $c_\ell$，末端输出整理为

$$
\Psi_k[j,\ell]=C_{c_\ell,:}\,s_j(t_k),\qquad
\Psi_k\in\mathbb R^{18\times d}.
$$

$d$ 是本轮实际用于计算的输出维数。第 2 节的例子中，部分通道版只取第 2 路，得到 $18\times1$ 的列向量。全通道版取三路，得到 $18\times3$ 的矩阵。

**辅助状态与 KF 状态独立传递。** [主模型初值](../src_matlab/iteration_RGIA_NUSM_p.m#L99)可以来自 KF 校正结果，[辅助模型初值](../src_matlab/iteration_RGIA_NUSM_p.m#L124)取上一轮辅助系统的末端值。上述方程说明每个块的构造。要把它解释成整个闭环预测过程的精确梯度，还需考虑跨段的参数变化、状态校正与回退。

## 6. 缺失观测如何影响参数更新

### 6.1 两种方式使用哪些量

令 $M_k$ 为从单位阵中抽取可见通道对应行得到的选择矩阵。以当前仅第 2 路可见为例，$M_k=[0\;1\;0]$。记实测值与该路预测值的差为 $\delta=y_2-\hat y_2$，这个差称为新息。

| 计算量 | [部分通道版](../src_matlab/iteration_RGIA_NUSM_p.m#L132) | [全通道版](../src_matlab/iteration_RGIA_NUSM.m#L128) |
| --- | --- | --- |
| 新息 $e_k$ | 单个值 $\delta$ | 列向量 $[0,\delta,0]^\mathsf{T}$ |
| 观测矩阵 $H_k$ | $M_k C$ | $C$ |
| 灵敏度 $\Psi_k$ | 只计算第 2 列 | 计算全部 3 列 |
| 本轮协方差 $R_k$ | 取 `Sigma_y` 的第 2 个对角元更新并写回 | 更新整个 `Sigma_y` |
| 更新系数 $\rho$ | 0.0005 | 0.001 |
| 遗忘因子 $\mu$（`1 - rho_k`） | 0.998 | 0.995 |

对一般观测集合，部分通道版取 $R_{\mathrm{old}}=M_k\Sigma_y M_k^\mathsf{T}$，全通道版取 $R_{\mathrm{old}}=\Sigma_y$。两者都用本步新息更新所取矩阵。

$$
R_k=\operatorname{sym}\left((1-\rho)R_{\mathrm{old}}+\rho e_ke_k^\mathsf{T}\right).
$$

当只有第 2 路可见时，部分版保持第 1、3 路的方差不变。全通道版中这两路的新息是零，对应方差会乘上 $1-\rho$。即使两版的可见通道误差相同，后续增益也可能不同。

### 6.2 从新息到参数修正

$P$ 表示参数协方差，初值为 $0.01I_{18}$。`Sigma_y` 初值为 $0.01I_3$。下式中 $^\dagger$ 对应 `pinv`，[对称化函数](../src_matlab/assure_symmetry.m) 计算 $\operatorname{sym}(Z)=(Z+Z^\mathsf{T})/2$。

$$
\begin{aligned}
S_k &= \Psi_k^\mathsf{T}P_{k-1}\Psi_k+\mu R_k,\\
K_k &= P_{k-1}\Psi_k\operatorname{sym}(S_k^\dagger),\\
P_k &= \mu^{-1}\operatorname{sym}\left(P_{k-1}-K_k S_k K_k^\mathsf{T}\right),\\
\theta_k &= \theta_{k-1}+K_k e_k.
\end{aligned}
$$

在单路观测的部分通道版中，记 $\psi$ 为第 2 路对应的灵敏度列，$r$ 为更新后的标量方差。分母非零时，参数增量可以直接写成

$$
\Delta\theta_k=
\underbrace{\frac{P_{k-1}\psi}{\psi^\mathsf{T}P_{k-1}\psi+\mu r}}_{18\times1}
\,\delta .
$$

这就是开头问题的答案。增益向量的各分量决定每个参数向哪个方向调整、调整多少。若 $\delta=0$，本轮参数不变，但 $P_k$ 仍可能改变。这也解释了为什么把未观测通道的新息置零与直接去除该通道会产生不同结果。

## 7. KF 如何影响下一轮预测

参数增益 $K_k$ 更新 18 个参数。状态增益 $G_k$ 更新 3 个状态。两者复用本次新息和更新后的 $R_k$，但分别维护参数协方差 `P` 和状态协方差 `Px`。

[状态校正代码](../src_matlab/iteration_RGIA_NUSM_p.m#L205)以真实的观测间隔计算状态转移矩阵。记 $P^x$ 为状态协方差，初值为 $0.01I_3$，每个观测区间加入一次固定矩阵 $Q=0.05I_3$。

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

在单路观测例子中，部分版的 $G_k$ 为 $3\times1$。即使只测到第 2 路，若状态之间有相关性，第 1、3 个状态也可能得到校正。下一段以 $x_k^+$ 为初值。关闭 KF 时跳过这一整段，直接使用 $x_k^-$。

## 8. 对照工作区检查结果

运行结束后，先选定一组，再沿下表检查。以下变量均取第 1 组，$M$ 包含用于初始化的第 1 行。

| 想回答的问题 | 查看位置 | 解读要点 |
| --- | --- | --- |
| 这一步测到了哪些通道？ | `find(data_NUSM.output_downsample(idx_y_seq(k),:))` | 用快网格行号查掩码 |
| KF 在这一步改了多少？ | `x_hats1(k,:) - x_preds1(k,:)` | 同一递推时刻的校正量，关闭 KF 时无此含义 |
| 参数如何变化？ | `Theta_matrix1`，大小为 $M\times18$ | 前 9 列是 A，后 9 列是 B |
| 递推状态与真值相差多少？ | `X(idx_y_seq,:) - x_hats1` | 先把快网格真值对齐到递推点 |
| 最终模型能否重现实验输出？ | [plot_figures.m](../src_matlab/plot_figures.m#L12) 的 `lsim` | 用最终模型重新仿真整段输入，与在线预测轨迹分开解释 |
| 返回模型有哪些极点？ | `pole(identmodel1)` | 图中只显示历次参数对应极点的实部 |

可用以下代码检查参数历史末行与模型对象是否一致。

```matlab
last = Theta_matrix1(end,:);
A_last = reshape(last(1:9), 3, 3).';
B_last = reshape(last(10:18), 3, 3).';
gap_A = norm(A_last - identmodel1.A, 'fro')
gap_B = norm(B_last - identmodel1.B, 'fro')
```

[循环末尾](../src_matlab/iteration_RGIA_NUSM_p.m#L266)只根据末行重建 B，A 保留最后一次预测使用的矩阵。因此 `gap_A` 可能非零。报告模型性能时要说明使用哪一组矩阵。

### 结果解释的边界

- **误差口径。** 循环日志的 `sqrt(J/sample_count)` 是一段观测新息的均方根。[绘图脚本](../src_matlab/plot_figures.m#L20)中的 `std_y`、`std_iter_x` 和 `std_x` 使用 $\sqrt{\lVert E\rVert_F/n}$。若需要标准均方根误差，应对相同的 $n$ 个有效残差计算 $\lVert E\rVert_F/\sqrt n$。
- **噪声口径。** 仿真按快步注入方差为 $0.05^2$ 的过程噪声，KF 按观测区间加入固定的 $Q$。两者对应的时间尺度和数值都不同。复现实验时应同时记录。
- **结果保存。** 无编号变量最终对应第 4 组。图文件名只区分采样模式和 KF 开关，第 3、4 组会覆盖第 1、2 组同名图。保留全部图的操作见 [README](../README.md#四组结果怎么读)。

### 进一步阅读

- [论文引用与 BibTeX](../README.md#论文引用)给出 Ni 与 Xiao 在 2009 年发表的相关论文信息。
- [代码审查与修改清单](code-review.md)列出噪声时序、部分观测协方差、灵敏度差分验证与模型一致性的测试建议。本文说明当前代码行为，尚未逐式核对论文或运行数值实验。
