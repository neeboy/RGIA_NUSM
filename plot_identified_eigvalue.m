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
