function [Theta_matrix, identmodel, x_preds, x_hats] = iteration_RGIA_NUSM(data_NUSM, sysparam, idx_y_seq, t_y_seq, yseq, useq, KalmanFilter)

p = sysparam.p;
q = sysparam.q;
Tend = sysparam.Tend;
ni = 1;
nhat = ni*p;
SI = ni*ones(1,p);  %% structure index;
                    %initialize state space parameter ABCD
[theta, Ahat, Bhat, Chat, Dhat]  = initial_identmodel(p,q,nhat,SI);
theta(end-p*q+1:end) = [];  %% D 为 0, C 为常数
lentheta = (p+q)*nhat;
assert(lentheta == length(theta))
time = data_NUSM.Input{1}.time;

% initialize S0, R0, rho
J = 0; % 代价函数
Sigma_y = 1 * eye(p);  %% output 输出噪声方差
Sigma_x = 1 * eye(nhat); %% state 状态噪声方差
S = 1*eye(p);  %%  
P = 1*eye(lentheta);  %% theta 参数协方差
Px = 1*eye(nhat);  %% states 状态方差

rho  = 0.002;  % S 和 R的递推,这个参数很重要，大了数值计算容易崩
rhoK = 0.005; % θ的递推，这个大了参数偏差比较大
              % cvf = 3*10^-4;
              % cvf = 0; % 收敛因子（ = 1-遗忘因子）
% %% μ(k) = ρ(k-1)*(1-ρ(k))/ρ(k), 当ρ(k)是常数时 μ(k) = 1-ρ(k)
% mu_k = 1- rhoK;

%%%% begin iteration %%%%
disp('开始递推...');
x_preds = zeros(length(t_y_seq),nhat);
x_hats = zeros(length(t_y_seq),nhat);
y_preds = zeros(length(t_y_seq),p);
% Ψ 是 估计值yhat对θ一阶导 Jacobi矩阵的近似
% D_θ Y 和 D_θ X， 这两个是辅助模型的Y和X
Dtheta_X_matrix = zeros(length(t_y_seq), 2*lentheta*nhat);
Dtheta_Y_matrix = zeros(length(t_y_seq),lentheta*p);

Theta_matrix = zeros(length(t_y_seq),length(theta));
Theta_matrix(1,:) = theta';

PARTIAL_ITERATE = false;  %% 启用部分递推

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

    %% 计算 index for states iteration
    % 输入数据
    time_batch = time(idx_ux_simu_batch);
    relative_time_batch = time_batch - time_batch(1);
    Ut = useq(idx_ux_simu_batch,:);

    idx_y_pred_batch = idx_y_simu_batch(2:end);
    rel_idx_ux_pred_batch = idx_y_seq(idx_y_pred_batch) - idx_y_seq(batch_begin) + 1;

    %% 1 计算 y_pred, 计算输出估计值 y_pred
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
    % 12    计算 x(t+Δ,t+Δ)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % \hat{x}_p(k) = \tilde{x}_p(k) + K_p(k) \tilde{y}(k)                   (II.4)
    [y_preds__, ~, x_preds__] = lsim(identmodel,Ut,relative_time_batch,init_x); % 最后不要'zoh', 兼容octave

    x_preds(idx_y_pred_batch,:) = x_preds__(rel_idx_ux_pred_batch, :);
    y_preds(idx_y_pred_batch,:) = y_preds__(rel_idx_ux_pred_batch, :);


    Dtheta_X_previous = Dtheta_X_matrix(batch_begin,:)';

    %% 计算 Ψ的预报值，基于D_θ X
    % 5    计算 Ψ 和 D_θ X,   Ψ = y估计值对θ一阶导 Jacobi矩阵的近似
    %                           Ψ  和 D_θ X， 这两个是辅助模型的Y和X
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Ψ_p(k) = \bar{C}_p e^{\bar{A}_p ΔT{k}) +
    %          \bar{C}_p int e^{\bar{A}_p ΔT{k}) \bar{B}_p u_p (τ) d(τ)            (I.5)
    [~, Dtheta_y__, Dtheta_X__] = calcPsi(Dtheta_X_previous,Ahat,Bhat,Chat,Ut,relative_time_batch,p,q,nhat,ni);
    Dtheta_X_matrix(idx_y_pred_batch,:) = Dtheta_X__(rel_idx_ux_pred_batch, :);
    Dtheta_Y_matrix(idx_y_pred_batch,:) = Dtheta_y__(rel_idx_ux_pred_batch, :);

    for iseq = idx_y_pred_batch
        %% data_NUSM里记录了y在此刻有哪些点是被采样了，哪些没有
        idx_fast_y_seq = idx_y_seq(iseq);
        idx_y_p = find(data_NUSM.output_downsample(idx_fast_y_seq,:))';
        if PARTIAL_ITERATE    
            % Chat_p = Chat(idx_y_p,:);
            Aind = (ni*(idx_y_p-1)*nhat*ones(1,nhat)+ones(length(idx_y_p),1)*(1:nhat))';
            idx_theta_p = [reshape(Aind,nhat*length(idx_y_p),1); nhat*p+(1:nhat*q)'];
        end

        %% 0    计算新息(虽然是第二个公式，但新息要先算)
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% \tilde{y}_p(k) = y(k) - \hat{y}(k|θ(k-1))                               (I.2)
        innovation_p = yseq(iseq,idx_y_p) - y_preds(iseq,idx_y_p);
        if PARTIAL_ITERATE == false
            innovation = zeros(p,1);  %for 计算 Sigma_y
            innovation(idx_y_p) = yseq(iseq,idx_y_p) - y_preds(iseq,idx_y_p);
        end               
        %% 顺便计算一下代价函数    计算 J，代价函数

        Lambda__ = pinv(Sigma_y);
        Lambda = (Lambda__ + Lambda__')/2;
        DeltaJ =  innovation'* Lambda *innovation;
        J = J+DeltaJ;

        Psi=reshape(Dtheta_Y_matrix(iseq,:),lentheta,p);
        if PARTIAL_ITERATE
            Psi_p = Psi(idx_theta_p,idx_y_p);
        end

        %% 算法(I)公式要倒着执行 
        %% 4    计算 Σ_y, 输出噪声方差估计
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Σ_p(k) = Σ_p(k-1) + ρ * [\tilde{y}_p(k) * \tilde{y}_p^T(k) - S_p(k-1)]   (I.4)
        Sigma_y_prev = Sigma_y;
        if PARTIAL_ITERATE
            Sigma_y_p__ = (1-rho) * Sigma_y_prev(idx_y_p, idx_y_p) + rho * (innovation_p * innovation_p');
            Sigma_y_p = (Sigma_y_p__ + Sigma_y_p__')/2;
            Sigma_y(idx_y_p, idx_y_p) = Sigma_y_p;
        else
            Sigma_y__ = (1-rho) * Sigma_y_prev + rho * (innovation * innovation');
        end
        Sigma_y = (Sigma_y__ + Sigma_y__')/2;

        %% 5    计算S, 
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% S_p(k) = Ψ_p^T(k) * P_p(k-1) * Ψ_p(k) + μ(k) * Σ_p(k)                   (I.5)
        P_prev = P;
%         if PARTIAL_ITERATE
%             S_p = Psi_p' * P_prev(idx_theta_p,idx_theta_p) * Psi_p + mu_k * Sigma_y_p;
%         else
%             S = Psi' * P_prev * Psi + mu_k * Sigma_y;
%         end
        S_prev = S;
        if PARTIAL_ITERATE
            S_p = (1-rho) * S_prev(idx_theta_p, idx_theta_p) + rho * (Psi_p' * P_prev(idx_theta_p,idx_theta_p) * Psi_p + Sigma_y_p);
            S(idx_theta_p, idx_theta_p) = S_p;
        else
            S = (1-rho) * S_prev  + rho * (Psi' * P_prev * Psi + Sigma_y);
        end
        S = (S + S')/2;


        %% 3    计算参数递推增益
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% K_p(k) = P_p(k-1) * Ψ_p^{-1}(k) Σ_y^{-1}_p(k)                           (I.3)
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        invS__ = pinv(S);
        invS = (invS__ + invS__')/2;
        if PARTIAL_ITERATE
            K_p = P_p_prev * Psi_p * invS(idx_y_p,idx_y_p);
        else
            K = P_prev * Psi * invS;
        end

        %% 4    计算P
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% P_p(k) = 1/μ * (P_p(k-1) - K_p(k) * S_p(k) K_p^T(k))                    (I.4)
        %% 矩阵反演公式  (A+CBD)^-1 = A^-1 - A^-1 C (B^-1 + DA^-1C)^-1DA^-1
        %% 即 P = S^-1
        %% S^-1 = (S_prev + Psi' * P_prev * Psi)^-1
        %% P = P_prev - P_prev * Psi' * (P_prev^-1 + Psi * P_prev * Psi') * Psi * P_prev
        %%   = P_prev - K * (P_prev^-1 + Psi' * S_prev^-1 * Psi)^-1 * K'
        %%   = P_prev - K * (S_prev + Psi' * P_prev * Psi)^-1 * K'
        %%   = P_prev - K * S^-1 * K'
        %%   = P_prev - K * P * K'
        
%         if PARTIAL_ITERATE
%             P_p = 1/mu_k * (P_prev(idx_theta_p,idx_theta_p) - K_p * S_p * K_p');
%         else
%             P = 1/mu_k * (P_prev - K * S * K');
%         end
        if PARTIAL_ITERATE
            P_p = P_prev(idx_theta_p,idx_theta_p) - (K_p * S_p * K_p');
        else
            P = P_prev - K * S * K';
        end
        
        %% 1 递推θ
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% θ(k) = θ(k-1) + K_p * innovation_p(k)                                   (I.1)

        % 8    计算 theta， θ
        theta_prev = theta;
        if PARTIAL_ITERATE
            theta_p = theta_prev(idx_theta_p) + K_p * innovation_p;
            theta(idx_theta_p) = theta_p;
        else
            theta = theta_prev + K * innovation;            
        end
        Theta_matrix(iseq,:) = theta;
        delta_theta = norm(theta- theta_prev,1)
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        %% Kalman滤波器重新估计x和P
        if KalmanFilter
            %% 10   计算 P(t+Δ,t)  状态方差预报
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% P_x_pred(k) = e^{A ΔT{k}) P(k-1) e^{A_p^T ΔT{k}) + Σ_x(k-1)          (II.1)
            Delta = t_y_seq(iseq) - t_y_seq(batch_begin);
            eAd = expm(Ahat*Delta);
            Px_pred__ = eAd* Px *eAd'+ Sigma_x;
            Px_pred = (Px_pred__ + Px_pred__')/2;

            %% 11   计算 Kalman Gain (k) Kalman增益
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% K_x(k) = P_pred(k) C^T(k)(C(k) P_pred(k-1) C^T(k) + Σ_y(k))^{-1}     (II.2)
            CPCS__ = Chat * Px_pred * Chat' + Sigma_y;
            CPCS = (CPCS__ + CPCS__')/2;
            KG = Px_pred * Chat' * pinv(CPCS);

            %% 13    计算 P(t+Δ,t+Δ)  状态方差估计
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% P_x_hat(k) = (I - K_p(k)C(k))P_pred(k)                               (II.3)
            Px__ = (eye(nhat) - KG * Chat) * Px_pred;
            Px = (Px__ + Px__')/2;

            %% 12    计算 \hat{x}(t+Δ) Kalman状态估计
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% \hat{x}(k) = \tilde{x}(k) + K(k) \tilde{y}(k)                        (II.4)
            x_pred = x_preds(iseq,:)';
            x_hat = x_pred + KG * innovation;
            x_hats(iseq,:) = x_hat';

            %% 14 计算 Σ_x, 状态噪声方差估计
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %% Σ_x(k) = Σ_x(k-1) + ρ(k) * ( \tidle x(k) * \tidle x(k)^T - Σ_x(k-1)) (II.5)
            Sigma_x = (1- rhoK) * Sigma_x + rhoK * (x_pred * x_pred');
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        %  5.1 update Dtheta_X_previous by x
        %% 用x更新D_θ X
        % D_θ X = [ D_θ x_1; D_θ x_2; ... ; D_θ x_2]
        % D_θ x_i = [ x ; D_θ_i x]
        Dtheta_X = Dtheta_X__(end,:);
        Dtheta_X_reshape = reshape(Dtheta_X,2*nhat,lentheta);
        if KalmanFilter
            for ii = 1:length(theta)
                Dtheta_X(1:nhat,ii) = x_hats(idx_y_pred_batch(end),:)';
            end
        end
        Dtheta_X = reshape(Dtheta_X_reshape,2*length(theta)*nhat,1);
        Dtheta_X_matrix(idx_y_pred_batch(end),:) = Dtheta_X;

    end

end
%%
eigvec = zeros(length(t_y_seq),sysparam.p);
for iseq = 1:length(t_y_seq)
    theta = Theta_matrix(iseq,:);
    for i = 1:p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    eigvec(iseq,:) = sort(eig(Ahat));
end

plot_identified_eigvalue(t_y_seq, eigvec, Tend, KalmanFilter, sysparam.downsampling_type);

% 15    update Ahat,Bhat,Chat,Dhat，从θ更新到ABCD
for i = 1:nhat
    for j = 1:q
        Bhat(i,j) = theta(p*nhat+(i-1)*q+j);
    end
end
identmodel = ss(Ahat,Bhat,Chat,Dhat);

Psi
Sigma_y
S
K
P

if KalmanFilter
    Px
    KG
    Sigma_x
end

end
