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
