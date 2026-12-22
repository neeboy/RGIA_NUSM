% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function plot_iter_state_error(data_NUSM, t_y_seq, idx_y_seq, X, X_hat, KF)
    time = data_NUSM.Input{1}.time;
    DS_type = data_NUSM.downsampling_type;
    figure
    hold on
    [~,n] = size(X);
    for i = 1:n
        subplot(n,1,i)
        hold on
        if i == 1
%%            if KF
%%                title(sprintf('状态估计,有Kalman滤波,非均匀采样方式：%s',DS_type))
%%            else
%%                title(sprintf('状态估计,没有Kalman滤波,非均匀采样方式：%s',DS_type))
%%            end
            if KF
                title(sprintf('iterated state estimation, with KF %s',DS_type))
            else
                title(sprintf('iterated state estimation, without KF %s',DS_type))
            end
        end

        plot(time,X(:,i),'r-')
        plot(t_y_seq,X_hat(:,i),'b--')
        plot(t_y_seq,X(idx_y_seq,i)-X_hat(:,i),'k.-','linewidth',0.3,'markersize',1)
%%        xh = legend(sprintf('真值_%d',i),sprintf('仿真_%d',i),sprintf('差值_%d',i));
        xh = legend(sprintf('true_%d',i),sprintf('simu_%d',i),sprintf('error_%d',i));
    end
    if KF
        savefig(sprintf('iterated state_error_%s_w_KalmanFilter.fig',DS_type))
    else
        savefig(sprintf('iterated state_error_%s_wo_KalmanFilter.fig',DS_type))
    end
end
