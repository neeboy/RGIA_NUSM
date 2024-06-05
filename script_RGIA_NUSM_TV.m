%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% $$$ This is the script of "general recursive identification algorithm for
% $$$ NUSM (non uniformly sampled multirate systems). In this algorithm,
% $$$ direct differentiation of data if calculated. Since it is NUSM, data
% $$$ is partial for each sampling time spot.

% $$$ For this script D = 0!!!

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

%%%% Call script to generate a Random statespace model, and data %%%%
%% parameters

sysparam.PEV = 50;  % make signals PE 持续激励中正弦成分的数量
                    % type='pr' %% ms,sin,pr,st,rp,rd  multi-sin, sin, pseudo rand, step, ramp, randn
sysparam.type = 'ms'; % 输入样式 多正弦 multi-sin
sysparam.n0 = 3;     % states order  状态阶数
sysparam.p = 3; % outputs  %输出维数
sysparam.q = 3; % inputs   %输入维数
sysparam.fastTs = 0.03;   %%% related with IST OST  快采样时间
sysparam.Tend = 1000;  % 总仿真时间
sysparam.process_noise = 0.01^2;  % 输出噪声方差
sysparam.output_noise = 0.01^2; % 状态噪声方差
sysparam.downsampling_type = 'sync'; % async, sync, random

IST_factors=[1 1 1];% 各维度平均采样时间和fastTs的比值，长度要不小于输入维度
OST_factors=[1.9 1.5 1.2]; % 各维度平均采样时间和fastTs的比值，长度要不小于输出维度
                           % OST_factors=[1.3 1.5 1.1]; 
                           % OST_factors=[2 2 2];
                           % OST_factors=[1 1 1];
[data_NUSM, fastInput, fastOutput] = gen_model_data_TITO_TV(sysparam,IST_factors,OST_factors);
y_abs_max = 0;
for ch = 1:sysparam.p
    y_abs_max = max(y_abs_max, 2 * max(data_NUSM.Output{ch}.value));
end

KalmanFilter = false; % 是否使用 Kalman Filter
partial_update = false; %某些公式部分递推
stablize_A = true;

%%%%% Set up the identification model. %%%%
% Since we don't know the true order of the system , and Guidorzi model is
% used, so we assume a number ni to denote the order for each ouptut
% channel. 3 may be enough, it's still a problem for this model structure,
% which makes the order to be large.

% cvf = 3*10^-4;
% cvf = 0; % 收敛因子（ = 1-遗忘因子）
Lambda = eye(sysparam.p); % inv(S)

ni = 1;
nhat = ni*sysparam.p;
SI = ni*ones(1,sysparam.p);  %% structure index;
                             %initialize state space parameter ABCD 
[theta, Ahat, Bhat, Chat, Dhat]  = initial_identmodel(sysparam.p,sysparam.q,nhat,SI);
theta(end-sysparam.p*sysparam.q+1:end) = [];  %% D 为 0, C 为常数
lentheta = (sysparam.p+sysparam.q)*nhat;  
assert(lentheta == length(theta))

%% intitial iteration
disp('准备递推...');

% initialize S0, R0, rho
J = 0; % 代价函数
Q = sysparam.process_noise*eye(nhat);  %% states error, not modifiable， 状态噪声协方差矩阵
S = 1*eye(sysparam.p);  %% output 输出噪声方差
R = 1*eye(lentheta);  %% theta 参数方差
P = 1*eye(nhat);  %% states 状态方差
P_pred = 1*eye(nhat);   %% states 状态方差预测

rho  = 0.001;  % S 和 R的递推,这个参数很重要，大了数值计算容易崩
rhoK = 0.002; % θ的递推，这个大了参数偏差比较大    



%%% tseq: make_time_seq from data_NUSM with point having y sampled
% tseq是有输出采样的点时刻的序列
[tseq, yseq, useq] = make_NUSM_sequence(sysparam, data_NUSM); 


%%%% begin iteration %%%%
disp('begin iteration...');
t_current = 0;
x_preds = zeros(length(tseq),nhat);
x_hats = zeros(length(tseq),nhat);
y_preds = zeros(length(tseq),sysparam.p);
innovation = zeros(sysparam.p,1); % 新息
Theta_matrix = zeros(length(tseq),length(theta));
Theta_matrix(1,:) = theta';
K = zeros(lentheta,1);  % 参数更新增益系数
KG = zeros(nhat,sysparam.p); % Kalman Gain
Psi = zeros(lentheta,sysparam.p); % Ψ 是 估计值yhat对θ一阶导 Jacobi矩阵的近似       
Dtheta_X_previous = zeros(2*lentheta*nhat,1); % 和 D_θ X， 这两个是辅助模型的Y和X
                                              % Dtheta_Xs = Dtheta_X'; % D_θ X 的序列
Dtheta_X_matrix = zeros(length(tseq), 2*lentheta*nhat);
Psi_matrix = zeros(length(tseq),lentheta*sysparam.p);

Idx_u_x_previous = 1;
for iseq = 1:length(tseq)
    if mod(iseq,100) == 0
        disp([num2str(iseq),' iter''s passed, total: ', num2str(length(tseq))])
        disp(['J: ', num2str(J)])
%         disp('eig(S): ')
%         disp(eig(S)')
%         disp('eig(Lambda): ')
%         disp(eig(Lambda)')
%         disp('eig(R): ')
%         disp(eig(R)')
        J = 0;
    end

    t_previous = t_current;
    %% 定位到当前采样点     
    t_current = tseq(iseq);
    if t_current == 0 || t_current == t_previous  
        continue
    end
    
    % data_NUSM里记录了y在此刻有哪些点是被采样了，哪些没有
    Idx_y_p = find(data_NUSM.output_downsample(iseq,:))'; 
    y_p = yseq(iseq,Idx_y_p)';
    p_p = length(Idx_y_p);
    
    Chat_p = Chat(Idx_y_p,:);
    
    Aind = (ni*(Idx_y_p-1)*nhat*ones(1,nhat)+ones(p_p,1)*(1:nhat))';
    Idx_theta_p = [reshape(Aind,nhat*p_p,1); nhat*sysparam.p+(1:nhat*sysparam.q)'];
    
    % ===>1.5 calc index for states iteration
    Idx_u_x = Idx_u_x_previous(end):(round(t_current/sysparam.fastTs)+1);  % t 开始于0，matlab index开始于1
    Ut = useq(Idx_u_x,:);
    T_s = ((Idx_u_x - Idx_u_x(1))*sysparam.fastTs)';
    
    % 1 calc y_pred, 计算输出估计值 y_pred
    identmodel = ss(Ahat,Bhat,Chat,Dhat);
    if KalmanFilter
        [y_pred, tmp, x_preds__] = lsim(identmodel,Ut,T_s,x_hats(iseq-1,:)','zoh');
    else
        [y_pred, tmp, x_preds__] = lsim(identmodel,Ut,T_s,x_preds(iseq-1,:)','zoh');
    end
    x_pred = x_preds__(end,:)';
    x_preds(iseq,:) = x_pred';

    y_pred = max(y_pred, -y_abs_max * ones(size(y_pred)));
    y_pred = min(y_pred, y_abs_max * ones(size(y_pred)));
    y_preds(iseq,:) = y_pred(end,:);

    Idx_u_x_previous = Idx_u_x;
    % 2    calc innovation， 新息
    innovation = zeros(sysparam.p,1);  %for calc S
    innovation_p = y_p-y_pred(end,Idx_y_p)';
    innovation(Idx_y_p) = innovation_p';

    % 3    calc J，代价函数
    DeltaJ =  innovation_p'*Lambda(Idx_y_p,Idx_y_p)*innovation_p;
    J = J+DeltaJ;

    % 4    calc S, 和 Λ 输出噪声方差估计
    if partial_update
        S(Idx_y_p, Idx_y_p) = (1-rho)*S(Idx_y_p, Idx_y_p) + rho * (innovation_p * innovation_p');
    else
        S = (1-rho)*S + rho * (innovation * innovation');
    end
    S = (S + S')/2;
%     if sum(eig(S)) > y_abs_max^2 * sysparam.p *2 
%         S = 1e2 * eye(sysparam.p);
%         x_preds(end,:) = zeros(1,sysparam.n0);
%     end
    Lambda = pinv(S);
    
    % 5    calc Psi and D_θ X,   Ψ，y估计值对θ一阶导 Jacobi矩阵的近似
    %                            和 D_θ X， 这两个是辅助模型的Y和X
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 如果去除滤波器
    % D_θ X = [ D_θ x_1; D_θ x_2; ... ; D_θ x_2]
    % D_θ x_i = [ x ; D_θ_i x]
    
    % 5.1 update Dtheta_X_previous by x，用x更新D_θ X
    Dtheta_X_previous = Dtheta_X_matrix(iseq-1,:);
    Dtheta_Xs_previous_reshape = reshape(Dtheta_X_previous,2*nhat,lentheta);  %% problem may be here!  2008 4 18
    Dtheta_Xs_previous_reshape_p = Dtheta_Xs_previous_reshape(:,Idx_theta_p);
    if KalmanFilter
        for ii = 1:length(Idx_theta_p)
            Dtheta_Xs_previous_reshape_p(1:nhat,ii) = x_hats(iseq-1,:)';
        end
    end
    Dtheta_X_previous_p = reshape(Dtheta_Xs_previous_reshape_p,2*length(Idx_theta_p)*nhat,1);
    
    Dtheta_p_Idx = zeros(2*nhat,lentheta);
    Dtheta_p_Idx(:, Idx_theta_p) = 1;
    Idx_Dtheta_X_p = find(Dtheta_p_Idx);

    [Psi_p,Dtheta_X_p,DtA,DtB,DtC,DtD] = calcPsi(Dtheta_X_previous_p,Ahat,Bhat,Chat_p,Ut,T_s,p_p,sysparam.q,nhat,ni);
    Psi_p = max(Psi_p, -y_abs_max * ones(size(Psi_p)));
    Psi_p = min(Psi_p, y_abs_max * ones(size(Psi_p)));
    Psi(Idx_theta_p,Idx_y_p) = Psi_p;
    Dtheta_X_previous(Idx_Dtheta_X_p) = Dtheta_X_p(end,:);
    Dtheta_X_matrix(iseq,:) = Dtheta_X_previous;
    if partial_update
        % 6    calc R，计算R，输出估计值对θ二阶导Hessian矩阵的近似
        R(Idx_theta_p, Idx_theta_p) = (1-rho)* R(Idx_theta_p, Idx_theta_p) +rho*(Psi_p*Lambda(Idx_y_p,Idx_y_p)*Psi_p'); 
        R = (R + R')/2;    
        % 8    calc theta， θ 
        pinvR = pinv(R(Idx_theta_p, Idx_theta_p));
        % % 5.5 save Dtheta_X  保存D_θ X
        % Dtheta_Xs = ones(length(Idx_u_x),1)*Dtheta_X_previous'
        % nDtA = length(DtA)
        % Dtmodel = ss(DtA,DtB,eye(nDtA),zeros(nDtA,sysparam.q))
        % Dtheta_Xs(:,Idx_Dtheta_X_p) = lsim(Dtmodel,Ut,T_s,Dtheta_X_previous(Idx_Dtheta_X_p),'zoh')
        
        % rhoK = rhoK*(1-cvf);
        theta(Idx_theta_p) = theta(Idx_theta_p) + rhoK * pinvR * Psi_p * Lambda(Idx_y_p,Idx_y_p) * innovation_p;

    else
        % Dtheta_X = zeros(length(Idx_u_x), 2 *lentheta * nhat)
        % Dtheta_X(:,Idx_Dtheta_X_p) = Dtheta_X_p
        % 6    calc R，计算R，输出估计值对θ二阶导Hessian矩阵的近似
        R = (1-rho)* R +rho*(Psi*Lambda*Psi'); 
        R = (R + R')/2;
%         if sum(eig(R)) > 100^2 * length(theta) * 2;
%             R = 1e4 * eye(length(theta));
%             Dtheta_X_matrix(iseq,:) = Dtheta_X_matrix(iseq-1,:);
%         else
%             % 8    calc theta， θ 
%             pinvR = pinv(R);
%             theta = theta + rhoK * pinvR * Psi * Lambda * innovation;
%         end
        % 8    calc theta， θ 
        pinvR = pinv(R);
        theta = theta + rhoK * pinvR * Psi * Lambda * innovation;
        
    end

    Theta_matrix(iseq,:) = theta;

    % 15    update Ahat,Bhat,Chat,Dhat，从θ更新到ABCD
    for i = 1:sysparam.p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    if stablize_A
        [TeigA, eigA] = eig(Ahat);
        Flip = false;
        for i = 1:nhat
            if eigA(i,i) > 0
                eigA(i,i) = -eigA(i,i);
                Flip = true;
            end
        end
        if Flip
            Ahat = real(TeigA * eigA / TeigA);
            for i = 1:sysparam.p
                for j = 1:nhat
                    theta((i-1)*nhat+j) = Ahat(i*ni,j);
                end
            end
        end    
    end

    for i = 1:nhat
        for j = 1:sysparam.q
            Bhat(i,j) = theta(sysparam.p*nhat+(i-1)*sysparam.q+j);
        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Kalman滤波器重新估计x和P
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 去除Kalman滤波
    if KalmanFilter
        % 10   calc P(t+Δ,t)
        Delta = T_s(end);
        eAd = expm(Ahat*Delta);
        P_pred = eAd*P*eAd'+Q;
        P_pred = (P_pred + P_pred')/2;

        % 11   calc KG
        KG = P_pred*Chat*pinv(Chat*P_pred*Chat'+S);

        % 12    calc x(t+Δ,t+Δ)
        x_hat = x_pred+KG*innovation;
        x_hats(iseq,:) = x_hat';

        % 如果去除滤波器
        % 13    calc P(t+Δ,t+Δ)
        P = (eye(nhat)-KG*Chat)*P_pred;
        P = (P+P')/2;
    end
    % 如果去除滤波器
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

end

time = 0:sysparam.fastTs:sysparam.Tend;
yhatvec = lsim(identmodel,fastInput,time,'zoh');

plot_theta(tseq, Theta_matrix, sysparam.Tend);

% plot_ypred(tseq, y_preds, yseq, i, length(tseq), sysparam.p);

plot_output_error(data_NUSM, yhatvec);

% plot_estimated_output(data_NUSM, yhatvec);

for iseq = 1:length(tseq)
    theta = Theta_matrix(iseq,:);
    for i = 1:sysparam.p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    eigvec(iseq,:) = sort(eig(Ahat)');
end

plot_identified_eigvalue(tseq, eigvec, sysparam.Tend);

if KalmanFilter
    title('带有Kalman滤波的递推辨识')
else
    title('没有Kalman滤波的递推辨识')
end

% Ahat-A;
% mean(mean(abs(ans)))
% Bhat-B;
% mean(mean(abs(ans)))


function plot_theta(tseq, Theta_matrix, half_time)
    figure
    plot(tseq,Theta_matrix)

    xh = text(half_time + 50,0.55,'{\it a}_{12}','FontSize',15);
    xh = text(half_time + 50,0.3,'{\it b}_{22}','FontSize',15);
    xh = text(half_time + 50,0.17,'{\it a}_{21}','FontSize',15);
    xh = text(half_time + 50,0.-0.02,'{\it b}_{12}','FontSize',15);
    xh = text(half_time + 50,0.-0.58,'{\it b}_{11}','FontSize',15);
    xh = text(half_time + 50,0.-0.79,'{\it a}_{22}','FontSize',15);
    xh = text(half_time + 50,0.-1.2,'{\it a}_{11}','FontSize',15);
    xh = text(half_time + 50,0.-0.21,'{\it b}_{21}','FontSize',15);
end


function plot_identified_eigvalue(tseq, eigvec, Tend)
    figure
    hold on
    plot(tseq,real(eigvec),'linewidth',1);    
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


% 
% function plot_estimated_output(data_NUSM, yhatvec)
%     figure
%     set(gcf,'defaulttextintert_previouser','latex')
%     for subi = 1:3
%         subplot(3,1,subi)
%         hold on
%         switch subi
%             case 1,
%                 axis([100,200,-4,4])
%             case 2,
%                 axis([100,200,-3,3])
%             case 3,
%                 axis([100,200,-2,2])
%             otherwise,    
%         end
%         plot(data_NUSM.Output{subi}.time,data_NUSM.Output{subi}.value,'r','linewidth',1);
%         indexi = round(data_NUSM.Output{subi}.time/data_NUSM.sysparam.fastTs)+1;
%         plot(time(indexi),yhatvec(indexi,subi),'b--','linewidth',2)
%         simuerror{subi} = data_NUSM.Output{subi}.value-yhatvec(indexi,subi);
%         plot(time(indexi),simuerror{subi},'k-.','linewidth',1)
%         xh = legend(['$$y_' num2str(i) '$$'],['$$\hat y_' num2str(i) '$$'],['$$\varepsilon_' ...
%             num2str(i) '$$'] );
%         set(xh,'Intert_previouser','latex','fontsize',15)
%         xh = xlabel('$$t$$(s)');
%         set(xh,'Intert_previouser','latex','fontsize',15)
%         xh = ylabel(['$$y_' mat2str(subi) '$$']);
%         set(xh,'Intert_previouser','latex','fontsize',15)    
%         %     xh = legend(['measurement_' num2str(subi)],['simulation_' num2str(subi)],['error_' num2str(subi)]);
%         %     set(xh,'fontsize',15)
%     end
% end



% function plot_ypred(tseq, y_preds, yseq, i, length(tseq), sysparam.p)
%     figure
%     hold on
%     plot(tseq,y_preds,'b')
%     for ch = 1:sysparam.p
%         yplot = yseq(:,ch);
%         tplot = tseq;
%         for i = length(tseq):-1:1
%             if yplot(i) == 0
%                 yplot(i) = [];
%                 tplot(i) = [];
%             end
%         end
%         plot(tplot,yplot,'r');
%     end
% end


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

function [tseq, yseq, useq] = make_NUSM_sequence(sysparam, data_NUSM)
    tseq = 0;
    for i = 1:sysparam.p
        tseq = [tseq; data_NUSM.Output{i}.time]; 
    end
    tseq = unique(tseq);
    Output = data_NUSM.Output;
    yseq = zeros(length(tseq),sysparam.p);
    
    for j = 1:length(tseq)
        for i = 1:sysparam.p
            if ~isempty(Output{i}.time) && Output{i}.time(1) == tseq(j)
                yseq(j,i) = Output{i}.value(1);
                Output{i}.value(1) = [];
                Output{i}.time(1) = [];
            end
        end
    end
    
    for i = 1:sysparam.q
        useq(:,i) = data_NUSM.Input{i}.value;
    end
end      
