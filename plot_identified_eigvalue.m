% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function plot_identified_eigvalue(t_y_seq, eigvec, eigA, Tend, KF, DS_type)
    figure
    hold on
    plot(t_y_seq,real(eigvec),'.','markersize',1);
    for eA = eigA
        xh = text(Tend - 20,eA + 0.05, num2str(eA));
        plot([0,Tend],[eA, eA],'k-.','linewidth',1)
    end
    xlabel('time(s)')
    ylabel('poles')

%%    if KF
%%        title(sprintf('带有Kalman滤波的递推辨识,非均匀采样方式：%s',DS_type))
%%        savefig(sprintf('Result_%s_w_KalmanFilter.fig',DS_type))
%%    else
%%        title(sprintf('没有Kalman滤波的递推辨识,非均匀采样方式：%s',DS_type))
%%        savefig(sprintf('Result_%s_wo_KalmanFilter.fig',DS_type))
%%    end
    if KF
        title(sprintf('eigenvalues of A, with KF, %s',DS_type))
        savefig(sprintf('Result_%s_w_KalmanFilter.fig',DS_type))
    else
        title(sprintf('eigenvalues of A, without KF, %s',DS_type))
        savefig(sprintf('Result_%s_wo_KalmanFilter.fig',DS_type))
    end
end
