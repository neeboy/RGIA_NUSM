function plot_theta(t_y_seq, Theta_matrix, Tend, theta0, KF, DS_type)
    figure
    hold
    plot(t_y_seq,Theta_matrix)
    plot([0,Tend],[theta0(1),theta0(1)],'k-.','linewidth',1)
    plot([0,Tend],[theta0(5),theta0(5)],'k-.','linewidth',1)
    plot([0,Tend],[theta0(9),theta0(9)],'k-.','linewidth',1)
    plot([0,Tend],[theta0(10),theta0(10)],'k-.','linewidth',1)
    plot([0,Tend],[theta0(14),theta0(14)],'k-.','linewidth',1)
    plot([0,Tend],[theta0(18),theta0(18)],'k-.','linewidth',1)
    
    xh = text(Tend + 50,theta0(1),'{\it a}_{11}','FontSize',15);
    xh = text(Tend + 50,theta0(5),'{\it a}_{22}','FontSize',15);
    xh = text(Tend + 50,theta0(9),'{\it a}_{33}','FontSize',15);
    xh = text(Tend + 50,theta0(10),'{\it b}_{11}','FontSize',15);
    xh = text(Tend + 50,theta0(14),'{\it b}_{22}','FontSize',15);
    xh = text(Tend + 50,theta0(18),'{\it b}_{33}','FontSize',15);
    if KF
        title(sprintf('递推辨识参数,带有Kalman滤波,非均匀采样方式：%s',DS_type))
        savefig(sprintf('Theta_%s_w_KalmanFilter.fig',DS_type))
    else
        title(sprintf('递推辨识参数,没有Kalman滤波,非均匀采样方式：%s',DS_type))
        savefig(sprintf('Theta_%s_wo_KalmanFilter.fig',DS_type))
    end
end

