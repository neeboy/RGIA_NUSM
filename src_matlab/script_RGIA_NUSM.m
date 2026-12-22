% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% $$$ 这个脚本的非均匀采样辨识，针对输入为快采样，输出是非均匀。
% $$$ "general recursive identification algorithm for NUSM (non uniformly sampled multirate systems).
% $$$ Since it is NUSM, data is partial for each sampling time spot.

% $$$ 本例中 D = 0!!!

% $$$ STEPS:
% $$$ 1. Create simulation model and data
% $$$ 2. Set identification model and initial conditions
% $$$ 3. Carry out the recursive identification
% $$$ 4. Output the result
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% NOTICE CLEAR HERE

disp('clear workspace...');
clear
close all
DEBUG = false; % 调试标志

%% parameters
OCTAVE = false;
if OCTAVE
    pkg load control;
    available_graphics_toolkits
    graphics_toolkit("gnuplot");
end

%%%%%%% 3rd order
sysparam.PEV = 50;  % make signals PE 持续激励中正弦成分的数量
                    % type='pr' %% ms,sin,pr,st,rp,rd  multi-sin, sin, pseudo rand, step, ramp, randn
sysparam.type = 'ms'; % 输入样式 多正弦 multi-sin
sysparam.n0 = 3;     % states order  状态阶数
sysparam.p = 3; % outputs  %输出维数
p = sysparam.p;
sysparam.q = 3; % inputs   %输入维数
q = sysparam.q;
sysparam.fastTs = 0.1;   %%% related with IST OST  快采样时间
fastTs = sysparam.fastTs;
sysparam.Tend = 20000 * fastTs;  % 总仿真时间
if DEBUG
    sysparam.Tend = 1000 * fastTs;
end
Tend = sysparam.Tend;
sysparam.process_noise = 0.05^2;  % 输出噪声方差
sysparam.output_noise =  0.05^2; % 状态噪声方差
sysparam.downsampling_type = 'random'; % async, sync, random

%% sysparam.A=[-0.3    0.003   0.003;
%%              0.003 -0.8     0.003;
%%              0.003  0.003  -1.20];
%% sysparam.B=[ 1  0    0 ;
%%               0  0.7  0;
%%               0  0    0.3];
sysparam.A=[-0.3    -0.4     0;
             0.1   -0.7   -0.4;
             0.2   -0.3  -1.2];
sysparam.B=[ 1    0.2    0 ;
            0    0.7    1;
            0.5  0.4    0.3];
sysparam.C=[ 1  0  0 ;
             0  1  0 ;
             0  0  1];
sysparam.D=zeros(3);
theta0 = [reshape(sysparam.A', 1, sysparam.n0^2),  reshape(sysparam.B', 1, sysparam.n0 * sysparam.q)];
eigA = eig(sysparam.A)';

IST_factors=[1 1 1];% 各维度平均采样时间和fastTs的比值
OST_factors=[3 5 8]; % 各维度平均采样时间和fastTs的比值

save_file = sprintf("data_NUSM_%s.mat",sysparam.downsampling_type);

% [data_NUSM, IOdata] = gen_model_data_3I3O(sysparam,IST_factors,OST_factors);
% fastInput = IOdata.Input;
% fastOutput = IOdata.Output;
% X = IOdata.X;
% save(save_file, 'data_NUSM', 'fastInput', 'fastOutput', "sysparam", "X", "IOdata")
load(save_file)



%% 设置辨识模型，模型结构
% Since we don't know the true order of the system , and Guidorzi model is
% used, so we assume a number ni to denote the order for each ouptut
% channel. 3 may be enough, it's still a problem for this model structure,
% which makes the order to be large.


%% intitial iteration

disp('准备递推...');



%% t_y_seq: make_time_seq from data_NUSM with point having y sampled
% t_y_seq 是有输出采样的点时刻的序列，也是递推序列
[idx_y_seq, t_y_seq, yseq, useq] = make_NUSM_sequence(data_NUSM, p, q);

time = 0:fastTs:Tend;

%%KalmanFilter = true %
%%[Theta_matrix, identmodel, x_preds, x_hats] = iteration_RGIA_NUSM_v1(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter, DEBUG);
%%plot_figures
%%
%%KalmanFilter = false %
%%[Theta_matrix, identmodel, x_preds, x_hats] = iteration_RGIA_NUSM_v1(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter, DEBUG);
%%plot_figures

KalmanFilter = true %
[Theta_matrix1, identmodel1, x_preds1, x_hats1] = iteration_RGIA_NUSM_p(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter,DEBUG);
Theta_matrix = Theta_matrix1;
identmodel = identmodel1;
x_preds = x_preds1;
x_hats = x_hats1;
Theta_matrix1(end,:)
plot_figures

KalmanFilter = false %
[Theta_matrix2, identmodel2, x_preds2, x_hats2] = iteration_RGIA_NUSM_p(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter, DEBUG);
Theta_matrix = Theta_matrix2;
identmodel = identmodel2;
x_preds = x_preds2;
x_hats = x_hats2;
Theta_matrix2(end,:)
plot_figures

KalmanFilter = true %
[Theta_matrix3, identmodel3, x_preds3, x_hats3] = iteration_RGIA_NUSM(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter,DEBUG);
Theta_matrix = Theta_matrix3;
identmodel = identmodel3;
x_preds = x_preds3;
x_hats = x_hats3;
Theta_matrix3(end,:)
plot_figures

KalmanFilter = false %
[Theta_matrix4, identmodel4, x_preds4, x_hats4] = iteration_RGIA_NUSM(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter, DEBUG);
Theta_matrix = Theta_matrix4;
identmodel = identmodel4;
x_preds = x_preds4;
x_hats = x_hats4;
Theta_matrix4(end,:)
plot_figures
