% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function plot_theta(t_y_seq, Theta_matrix, Tend, theta0, KF, DS_type)
    figure
    hold
    plot(t_y_seq,Theta_matrix)
    for th = theta0
        plot([0,Tend],[th, th],'k-.','linewidth',1)
        xh = text(Tend - 20,th, num2str(th),'FontSize',11);
    end

%%    if KF
%%        title(sprintf('递推辨识参数,带有Kalman滤波,非均匀采样方式：%s',DS_type))
%%        savefig(sprintf('Theta_%s_w_KalmanFilter.fig',DS_type))
%%    else
%%        title(sprintf('递推辨识参数,没有Kalman滤波,非均匀采样方式：%s',DS_type))
%%        savefig(sprintf('Theta_%s_wo_KalmanFilter.fig',DS_type))
%%    end
    if KF
        title(sprintf('Recursive ident parameters, with Kalman Filter %s',DS_type))
        savefig(sprintf('Theta_%s_w_KalmanFilter.fig',DS_type))
    else
        title(sprintf('Recursive ident parameters, without Kalman Filter %s',DS_type))
        savefig(sprintf('Theta_%s_wo_KalmanFilter.fig',DS_type))
    end
end

