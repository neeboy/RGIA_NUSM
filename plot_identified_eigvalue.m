function plot_identified_eigvalue(t_y_seq, eigvec, Tend, KF, DS_type)
    figure
    hold on
    plot(t_y_seq,real(eigvec),'linewidth',1);
    xh1 = text(Tend - 100,0.-0.22,'{\it \lambda}_{1} = -0.3','FontSize',11);
    xh2 = text(Tend - 100,0.-0.72,'{\it \lambda}_{2} = -0.8','FontSize',11);
    xh3 = text(Tend - 100,0.-1.12,'{\it \lambda}_{3} = -1.2','FontSize',11);
    plot([0,Tend],[-0.3,-0.3],'k-.','linewidth',1)
    plot([0,Tend],[-0.8,-0.8],'k-.','linewidth',1)
    plot([0,Tend],[-1.2,-1.2],'k-.','linewidth',1)
    xlabel('time(s)')
    ylabel('poles')


    if KF
        title(sprintf('带有Kalman滤波的递推辨识,非均匀采样方式：%s',DS_type))
        savefig(sprintf('Result_%s_w_KalmanFilter.fig',DS_type))
    else
        title(sprintf('没有Kalman滤波的递推辨识,非均匀采样方式：%s',DS_type))
        savefig(sprintf('Result_%s_wo_KalmanFilter.fig',DS_type))
    end
end
