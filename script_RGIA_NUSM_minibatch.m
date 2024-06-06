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
KalmanFilter = true; % 是否使用 Kalman Filter, 如果为True，则涉及Psi和Psi_p的计算，基于部分index的计算结果会有差异。

%% parameters

sysparam.PEV = 50;  % make signals PE 持续激励中正弦成分的数量
                    % type='pr' %% ms,sin,pr,st,rp,rd  multi-sin, sin, pseudo rand, step, ramp, randn
sysparam.type = 'ms'; % 输入样式 多正弦 multi-sin
sysparam.n0 = 3;     % states order  状态阶数
sysparam.p = 3; % outputs  %输出维数
p = sysparam.p
sysparam.q = 3; % inputs   %输入维数
q = sysparam.q
sysparam.fastTs = 0.1;   %%% related with IST OST  快采样时间
fastTs = sysparam.fastTs
sysparam.Tend = 10000 * fastTs;  % 总仿真时间
if DEBUG
    sysparam.Tend = 1000 * fastTs;
end

Tend = sysparam.Tend
sysparam.process_noise = 0.05^2;  % 输出噪声方差
sysparam.output_noise = 0.05^2; % 状态噪声方差
sysparam.downsampling_type = 'sync'; % async, sync, random

IST_factors=[1 1 1];% 各维度平均采样时间和fastTs的比值
OST_factors=[10 15 20]; % 各维度平均采样时间和fastTs的比值
% OST_factors=[1.9 1.5 1.2]; 


% [data_NUSM, fastInput, fastOutput] = gen_model_data_TITO_TV(sysparam,IST_factors,OST_factors);
% save('data_NUSM.mat', 'data_NUSM', 'fastInput', 'fastOutput', "sysparam")
load("data_NUSM.mat")

%% 设置辨识模型，模型结构
% Since we don't know the true order of the system , and Guidorzi model is
% used, so we assume a number ni to denote the order for each ouptut
% channel. 3 may be enough, it's still a problem for this model structure,
% which makes the order to be large.

ni = 1;
nhat = ni*p;
SI = ni*ones(1,p);  %% structure index;
                    %initialize state space parameter ABCD 
[theta, Ahat, Bhat, Chat, Dhat]  = initial_identmodel(p,q,nhat,SI);
theta(end-p*q+1:end) = [];  %% D 为 0, C 为常数
lentheta = (p+q)*nhat;  
assert(lentheta == length(theta))
%% intitial iteration

disp('准备递推...');

% initialize S0, R0, rho
J = 0; % 代价函数
Q = sysparam.process_noise*eye(nhat);  %% states error, not modifiable， 状态噪声协方差矩阵
S = 1*eye(p);  %% output 输出噪声方差
R = 1*eye(lentheta);  %% theta 参数方差
P = 1*eye(nhat);  %% states 状态方差
Lambda = eye(p); % inv(S)

rho  = 0.002;  % S 和 R的递推,这个参数很重要，大了数值计算容易崩
rhoK = 0.005; % θ的递推，这个大了参数偏差比较大
              % cvf = 3*10^-4;
              % cvf = 0; % 收敛因子（ = 1-遗忘因子）

%% t_y_seq: make_time_seq from data_NUSM with point having y sampled
% t_y_seq 是有输出采样的点时刻的序列，也是递推序列
[idx_y_seq, t_y_seq, yseq, useq] = make_NUSM_sequence(data_NUSM, p, q); 
time = data_NUSM.Input{1}.time;

%%%% begin iteration %%%%
disp('开始递推...');
x_preds = zeros(length(t_y_seq),nhat);
x_hats = zeros(length(t_y_seq),nhat);
y_preds = zeros(length(t_y_seq),p);
% Kalman Gain
KG = zeros(nhat,p); 
% Ψ 是 估计值yhat对θ一阶导 Jacobi矩阵的近似
Psi = zeros(lentheta,p); 
% D_θ Y 和 D_θ X， 这两个是辅助模型的Y和X
Dtheta_X_matrix = zeros(length(t_y_seq), 2*lentheta*nhat); 
Dtheta_Y_matrix = zeros(length(t_y_seq),lentheta*p);

Theta_matrix = zeros(length(t_y_seq),length(theta));
Theta_matrix(1,:) = theta';

batchsize = 1;
batch_frames = 1:batchsize:length(idx_y_seq);
for ibatch = 2:length(batch_frames)

    % 每50 batch 展示一下损失函数J
    if mod(ibatch,50) == 0
        disp([num2str(ibatch),' batch''s passed, total: ', num2str(ceil(length(t_y_seq)/batchsize))])
        disp(['J: ', num2str(J)])
        J = 0;
    end
    
    batch_begin = batch_frames(ibatch-1);
    batch_end = batch_frames(ibatch);
    idx_y_simu_batch = batch_begin:batch_end;
    idx_ux_simu_batch = idx_y_seq(batch_begin):idx_y_seq(batch_end);  

    %% ===>1.5 calc index for states iteration
    % 输入数据
    time_batch = time(idx_ux_simu_batch);
    relative_time_batch = time_batch - time_batch(1);
    Ut = useq(idx_ux_simu_batch,:);

    idx_y_pred_batch = idx_y_simu_batch(2:end);
    rel_idx_ux_pred_batch = idx_y_seq(idx_y_pred_batch) - idx_y_seq(batch_begin) + 1;

    %% 1 calc y_pred, 计算输出估计值 y_pred
    % 15    update Ahat,Bhat,Chat,Dhat，从θ更新到ABCD
    for i = 1:p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    for i = 1:nhat
        for j = 1:q
            Bhat(i,j) = theta(p*nhat+(i-1)*q+j);
        end
    end
    identmodel = ss(Ahat,Bhat,Chat,Dhat);

    %% 状态和输出的仿真（预报值）    
    if KalmanFilter
        init_x = x_hats(batch_begin,:)';
    else
        init_x = x_preds(batch_begin,:)';
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % y_p(k) = C_p e^{A_p ΔT{k}) x_p(k-1) + C_p \int e^{A_p ΔT{k}) B_p u_p(τ) d(τ) (I.6)
    % 12    calc x(t+Δ,t+Δ)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % \hat{x}_p(k) = \tilde{x}_p(k) + K_p(k) \tilde{y}(k)                   (II.4)
    [y_preds__, ~, x_preds__] = lsim(identmodel,Ut,relative_time_batch,init_x,'zoh');  

    x_preds(idx_y_pred_batch,:) = x_preds__(rel_idx_ux_pred_batch, :);
    y_preds(idx_y_pred_batch,:) = y_preds__(rel_idx_ux_pred_batch, :);


    Dtheta_X_previous = Dtheta_X_matrix(batch_begin,:)';

    %% 计算 Ψ的预报值，基于D_θ X
    % 5    calc Psi and D_θ X,   Ψ，y估计值对θ一阶导 Jacobi矩阵的近似
    %                            和 D_θ X， 这两个是辅助模型的Y和X
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Ψ_p(k) = \bar{C}_p e^{\bar{A}_p ΔT{k}) +
    %          \bar{C}_p int e^{\bar{A}_p ΔT{k}) \bar{B}_p u_p (τ) d(τ)            (I.7)
    [~, Dtheta_y__, Dtheta_X__,DtA,DtB,DtC,DtD] = calcPsi(Dtheta_X_previous,Ahat,Bhat,Chat,Ut,relative_time_batch,p,q,nhat,ni);
    Dtheta_X_matrix(idx_y_pred_batch,:) = Dtheta_X__(rel_idx_ux_pred_batch, :);
    Dtheta_Y_matrix(idx_y_pred_batch,:) = Dtheta_y__(rel_idx_ux_pred_batch, :);

    for iseq = idx_y_pred_batch
        %% data_NUSM里记录了y在此刻有哪些点是被采样了，哪些没有
        idx_fast_y_seq = idx_y_seq(iseq);
        idx_y_p = find(data_NUSM.output_downsample(idx_fast_y_seq,:))'; 

        p_p = length(idx_y_p);
        Chat_p = Chat(idx_y_p,:);
        Aind = (ni*(idx_y_p-1)*nhat*ones(1,nhat)+ones(p_p,1)*(1:nhat))';
        idx_theta_p = [reshape(Aind,nhat*p_p,1); nhat*p+(1:nhat*q)'];
        
        %% 2    calc innovation， 新息
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % \tilde{y}_p(k) = y(k) - \hat{y}(k|θ(k-1))                                (I.0)
        innovation = zeros(p,1);  %for calc S
        innovation(idx_y_p) = yseq(iseq,idx_y_p) - y_preds(iseq,idx_y_p);

        %% 3    calc J，代价函数
        DeltaJ =  innovation'*Lambda*innovation;
        J = J+DeltaJ;

        Psi=reshape(Dtheta_Y_matrix(iseq,:),lentheta,p);
        Psi_p = Psi(idx_theta_p,idx_y_p);
        
        %% 算法(I)公式要倒着执行 （除了I.0）
        %% 4    calc S, 和 Λ 输出噪声方差估计
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % S_p(k) = S_p(k-1) + ρ * [\tilde{y}_p(k) * \tilde{y}_p^T(k) - S_p(k-1)]   (I.4)
        S_bak = S;
%         S = (1-rho)*S_bak + rho * (innovation * innovation');
        innovation_p = innovation(idx_y_p);
        S_p = (1-rho)*S_bak(idx_y_p, idx_y_p) + rho * (innovation_p * innovation_p');
%         assert_equal(S_p, S(idx_y_p, idx_y_p))
        S_p = (S_p + S_p')/2;
        S(idx_y_p, idx_y_p) = S_p;
        Lambda = pinv(S);

        %% 6    calc R，计算R，输出估计值对θ二阶导Hessian矩阵的近似
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % R_p(k) = R_p(k-1) + ρ * [Ψ_p(k) * Λ_p(k) Ψ_p^T(k) - S_p(k-1)]            (I.3)
        R_bak = R;
        R = (1-rho)* R_bak +rho*(Psi*Lambda*Psi'); 
        % R_p = (1-rho)* R_bak(idx_theta_p, idx_theta_p) +rho*(Psi_p*Lambda(idx_y_p,idx_y_p)*Psi_p'); 
        % assert_equal(R(idx_theta_p, idx_theta_p), R_p)
        R = (R + R')/2;
 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Kalman滤波器重新估计x和P
        if KalmanFilter
            %% 10   calc P(t+Δ,t)
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % P_pred(k) = e^{A ΔT{k}) P(k-1) e^{A_p^T ΔT{k}) + Q              (II.1)
            Delta = t_y_seq(iseq) - t_y_seq(batch_begin);
            eAd = expm(Ahat*Delta);
            P_pred = eAd*P*eAd'+Q;
            P_pred = (P_pred + P_pred')/2;
            
            %% 11   calc Kalman Gain (k)
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % K_p(k) = P_pred(k) C^T(k)(C(k) P_pred(k-1) C^T(k) + S)^{-1} (II.2)
            TMP = Chat*P_pred*Chat'+S;
            TMP = (TMP + TMP')/2;            
            KG = P_pred*Chat'*pinv(TMP);
            
            %% 13    calc P(t+Δ,t+Δ)
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % P(k) = (I - K_p(k)C(k))P_pred(k)                                (II.3)
            P = (eye(nhat)-KG*Chat)*P_pred;
            P = (P+P')/2;

            %% 12    calc \hat{x}(t+Δ)
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % \hat{x}(k) = \tilde{x}(k) + K(k) \tilde{y}(k)                   (II.4)
            x_pred = x_preds(iseq,:)';
            x_hat = x_pred + KG * innovation;
            x_hats(iseq,:) = x_hat';
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        %  5.1 update Dtheta_X_previous by x
        %% 用x更新D_θ X
        % D_θ X = [ D_θ x_1; D_θ x_2; ... ; D_θ x_2]
        % D_θ x_i = [ x ; D_θ_i x]
%         Dtheta_Xs_previous_reshape = reshape(Dtheta_X_previous,2*nhat,lentheta); 
%         if KalmanFilter
%             for ii = 1:length(theta)
%                 Dtheta_Xs_previous_reshape(1:nhat,ii) = x_hats(batch_begin,:)';
%             end
%         end
%         Dtheta_X_previous = reshape(Dtheta_Xs_previous_reshape,2*length(theta)*nhat,1);
        Dtheta_X = Dtheta_X__(end,:);
        Dtheta_X_reshape = reshape(Dtheta_X,2*nhat,lentheta); 
        if KalmanFilter
            for ii = 1:length(theta)
                Dtheta_X(1:nhat,ii) = x_hats(idx_y_pred_batch(end),:)';
            end
        end
        Dtheta_X = reshape(Dtheta_X_reshape,2*length(theta)*nhat,1);    
        Dtheta_X_matrix(idx_y_pred_batch(end),:) = Dtheta_X;
      
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% K_p(k) = ρ(k) * R_p^{-1}(k-1) Ψ_p(k-1)S^{-1}_p(k-1)                       (I.2)
        %%             --> Lambda = S^{-1)
        %% θ(k) = θ(k-1) + K_p * innovation_p(k)                                     (I.1)

        % 8    calc theta， θ 
        theta_bak = theta;
        invR__ = pinv(R);
        % theta = theta_bak + rhoK * invR__ * Psi * Lambda * innovation;  
        invR_p = invR__(idx_theta_p, idx_theta_p);
        theta_p = theta_bak(idx_theta_p) + rhoK * invR_p * Psi_p * Lambda(idx_y_p,idx_y_p) * innovation_p;
        % assert_equal(theta_p, theta(idx_theta_p))
        theta(idx_theta_p) = theta_p;
        
        Theta_matrix(iseq,:) = theta;
    end

end
%%

time = 0:fastTs:Tend;
yhatvec = lsim(identmodel,fastInput,time,'zoh');

plot_theta(t_y_seq, Theta_matrix, Tend);

plot_output_error(data_NUSM, yhatvec);

for iseq = 1:length(t_y_seq)
    theta = Theta_matrix(iseq,:);
    for i = 1:p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    eigvec(iseq,:) = sort(eig(Ahat)');
end

plot_identified_eigvalue(t_y_seq, eigvec, Tend);

if KalmanFilter
    title('带有Kalman滤波的递推辨识')
else
    title('没有Kalman滤波的递推辨识')
end

%%
function plot_theta(t_y_seq, Theta_matrix, half_time)
    figure
    plot(t_y_seq,Theta_matrix)

    xh = text(half_time + 50,0.55,'{\it a}_{12}','FontSize',15);
    xh = text(half_time + 50,0.3,'{\it b}_{22}','FontSize',15);
    xh = text(half_time + 50,0.17,'{\it a}_{21}','FontSize',15);
    xh = text(half_time + 50,0.-0.02,'{\it b}_{12}','FontSize',15);
    xh = text(half_time + 50,0.-0.58,'{\it b}_{11}','FontSize',15);
    xh = text(half_time + 50,0.-0.79,'{\it a}_{22}','FontSize',15);
    xh = text(half_time + 50,0.-1.2,'{\it a}_{11}','FontSize',15);
    xh = text(half_time + 50,0.-0.21,'{\it b}_{21}','FontSize',15);
end


function plot_identified_eigvalue(t_y_seq, eigvec, Tend)
    figure
    hold on
    plot(t_y_seq,real(eigvec),'linewidth',1);    
    xh1 = text(250,0.-0.22,'{\it \lambda}_{1} = -0.3','FontSize',11);
    xh2 = text(250,0.-0.72,'{\it \lambda}_{2} = -0.8','FontSize',11);
    xh3 = text(250,0.-1.12,'{\it \lambda}_{3} = -1.2','FontSize',11);
    plot([0,Tend],[-0.3,-0.3],'k-.','linewidth',1)
    plot([0,Tend],[-0.8,-0.8],'k-.','linewidth',1)
    plot([0,Tend],[-1.2,-1.2],'k-.','linewidth',1)
    xh1 = text(750,0.-0.32,'{\it \lambda}_{1} = -0.3','FontSize',11);
    xh2 = text(750,0.-0.62,'{\it \lambda}_{2} = -0.8','FontSize',11);
    xh3 = text(750,0.-0.92,'{\it \lambda}_{3} = -1.2','FontSize',11);
    xlabel('time(s)')
    ylabel('poles')
end

function plot_output_error(data_NUSM, yhatvec)
    figure
    axis([118,151,-4,4])
    hold on

    plot(data_NUSM.Output{1}.time,data_NUSM.Output{1}.value,'r');

    index1 = round(data_NUSM.Output{1}.time/data_NUSM.fastTs)+1;

    plot(data_NUSM.Output{1}.time,yhatvec(index1,1),'b--')

    plot(data_NUSM.Output{1}.time,data_NUSM.Output{1}.value-yhatvec(index1,1),'k.-')

    xh = legend('measurement_1','simulation_1','error_1');
    set(xh,'fontsize',15)
end

function [idx_y_seq, t_y_seq, yseq, useq] = make_NUSM_sequence(data_NUSM,p,q)

    idx_y_seq = 1;
    for i = 1:p
        idx_y_seq = [idx_y_seq; find(data_NUSM.output_downsample(:,i))]; 
    end
    idx_y_seq = unique(idx_y_seq);
    t_y_seq = data_NUSM.Input{1}.time(idx_y_seq);

    Output = data_NUSM.Output;
    yseq = zeros(length(t_y_seq),p);
    
    for j = 1:length(t_y_seq)
        for i = 1:p
            if ~isempty(Output{i}.time) && Output{i}.time(1) == t_y_seq(j)
                yseq(j,i) = Output{i}.value(1);
                Output{i}.value(1) = [];
                Output{i}.time(1) = [];
            end
        end
    end
    
    for i = 1:q
        useq(:,i) = data_NUSM.Input{i}.value;
    end
end

function assert_equal(A,B)
    disp("diff of asserted equal values")
    disp(A-B)
    assert(sum(sum(abs(A - B))) < numel(A) * 1e-6)
end
