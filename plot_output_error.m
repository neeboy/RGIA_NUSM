% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function plot_output_error(data_NUSM, yhatvec,KF)
    figure
    hold on

    DS_type = data_NUSM.downsampling_type
    [~,p] = size(yhatvec);
    for i = 1:p
        subplot(p,1,i);
        hold on
        if i == 1
%%            if KF
%%                title(sprintf('辨识模型输出,带有Kalman滤波,非均匀采样方式：%s',DS_type))
%%            else
%%                title(sprintf('辨识模型输出,没有Kalman滤波,非均匀采样方式：%s',DS_type))
%%            end
            if KF
                title(sprintf('model output, with KF, %s',DS_type))
            else
                title(sprintf('model output, without KF, %s',DS_type))
            end
        end
        indexi = find(data_NUSM.output_downsample(:,i));
        plot(data_NUSM.Output{i}.time,data_NUSM.Output{i}.value,'r-')
        plot(data_NUSM.Output{i}.time,yhatvec(indexi,i),'b--')
        plot(data_NUSM.Output{i}.time,data_NUSM.Output{i}.value-yhatvec(indexi,i),'k.-','linewidth',0.3,'markersize',1)
        xh = legend(sprintf('measurement_%d',i),sprintf('simulation_%d',i),sprintf('error_%d',i));
        set(xh,'fontsize',15)
    end
    if KF
        savefig(sprintf('identmodel_%s_w_KalmanFilter.fig',DS_type))
    else
        savefig(sprintf('identmodel_%s_wo_KalmanFilter.fig',DS_type))
    end
end
