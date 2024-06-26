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
sysparam.fastTs = 0.01;   %%% related with IST OST  快采样时间
fastTs = sysparam.fastTs;
sysparam.Tend = 10000 * fastTs;  % 总仿真时间
if DEBUG
    sysparam.Tend = 1000 * fastTs;
end
Tend = sysparam.Tend;
sysparam.process_noise = 0.03^2;  % 输出噪声方差
sysparam.output_noise = 0.03^2; % 状态噪声方差
sysparam.downsampling_type = 'random'; % async, sync, random

% eig(A) = [-0.2951   -1.2135   -0.7914]
sysparam.A=[-0.5    0     0.1;
             0.1   -0.8   0;
             0.2    0.3  -2];
eigA = eig(sysparam.A)';
sysparam.B=[ 1  0.2    0 ;
             0  0.7  1;
             0  0    0.3];
% sysparam.A=[-0.3    0.003   0.003;
%              0.003 -0.8     0.003;
%              0.003  0.003  -1.20];
% sysparam.B=[ 1  0    0 ;
%              0  0.7  0;
%              0  0    0.3];
sysparam.C=[ 1  0  0 ;
             0  1  0 ;
             0  0  1];
sysparam.D=zeros(3);
theta0 = [reshape(sysparam.A', 1, sysparam.n0^2),  reshape(sysparam.B', 1, sysparam.n0 * sysparam.q)];

IST_factors=[1 1 1];% 各维度平均采样时间和fastTs的比值
OST_factors=[2 2 2]; % 各维度平均采样时间和fastTs的比值

save_file = sprintf("data_NUSM_%s.mat",sysparam.downsampling_type);

[data_NUSM, fastInput, fastOutput, X] = gen_model_data_TITO_TV(sysparam,IST_factors,OST_factors);
save(save_file, 'data_NUSM', 'fastInput', 'fastOutput', "sysparam", "X")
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
KalmanFilter = true % 是否使用 Kalman Filter, 如果为True，则涉及Psi和Psi_p的计算，基于部分index的计算结果会有差异。

[Theta_matrix, identmodel, x_preds, x_hats] = iteration_RGIA_NUSM(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter);
plot_theta(t_y_seq, Theta_matrix, Tend, theta0, KalmanFilter, data_NUSM.downsampling_type)
yhatvec = lsim(identmodel,fastInput,time); % compatible to octave
plot_output_error(data_NUSM, yhatvec, KalmanFilter, data_NUSM.downsampling_type);
if KalmanFilter
    tmpx = x_hats;
else
    tmpx = x_preds;
end
plot_state_error(data_NUSM, t_y_seq, idx_y_seq, X, tmpx, KalmanFilter)
std_x = std(reshape(X(idx_y_seq,:)-tmpx,numel(tmpx),1))
truey__ = yhatvec;
truey__(idx_y_seq,:) = yseq;
deltay__ = (truey__ - yhatvec) .* data_NUSM.output_downsample;
deltay__ = deltay__(find(deltay__));
std_y = std(deltay__)

delta_theta_norm_1 = norm(theta0- Theta_matrix(end,:),1)
delta_theta_norm_2 = norm(theta0- Theta_matrix(end,:),2)

%%
eigvec = zeros(length(t_y_seq),sysparam.p);
nhat = 3;
ni = 1;
for iseq = 1:length(t_y_seq)
    theta = Theta_matrix(iseq,:);
    for i = 1:p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    eigvec(iseq,:) = sort(eig(Ahat));
end

plot_identified_eigvalue(t_y_seq, eigvec, eigA, Tend, KalmanFilter, sysparam.downsampling_type);


KalmanFilter = false % 是否使用 Kalman Filter, 如果为True，则涉及Psi和Psi_p的计算，基于部分index的计算结果会有差异。
[Theta_matrix, identmodel, x_preds, x_hats] = iteration_RGIA_NUSM(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter);
plot_theta(t_y_seq, Theta_matrix, Tend, theta0, KalmanFilter, data_NUSM.downsampling_type)
yhatvec = lsim(identmodel,fastInput,time); % compatible to octave
plot_output_error(data_NUSM, yhatvec, KalmanFilter, data_NUSM.downsampling_type);
if KalmanFilter
    tmpx = x_hats;
else
    tmpx = x_preds;
end
plot_state_error(data_NUSM, t_y_seq, idx_y_seq, X, tmpx, KalmanFilter)
std_x = std(reshape(X(idx_y_seq,:)-tmpx,numel(tmpx),1))
truey__ = yhatvec;
truey__(idx_y_seq,:) = yseq;
deltay__ = (truey__ - yhatvec) .* data_NUSM.output_downsample;
deltay__ = deltay__(find(deltay__));
std_y = std(deltay__)
delta_theta_norm_1 = norm(theta0- Theta_matrix(end,:),1)
delta_theta_norm_2 = norm(theta0- Theta_matrix(end,:),2)

eigvec = zeros(length(t_y_seq),sysparam.p);
nhat = 3;
ni = 1;
for iseq = 1:length(t_y_seq)
    theta = Theta_matrix(iseq,:);
    for i = 1:p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    eigvec(iseq,:) = sort(eig(Ahat));
end

plot_identified_eigvalue(t_y_seq, eigvec, eigA, Tend, KalmanFilter, sysparam.downsampling_type);

