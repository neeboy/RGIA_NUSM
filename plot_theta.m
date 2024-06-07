function plot_theta(t_y_seq, Theta_matrix, half_time)
    figure
    plot(t_y_seq,Theta_matrix)

    xh = text(half_time + 50,0.55,'{\it a}_{12}','FontSize',15);
    xh = text(half_time + 50,0.3,'{\it b}_{22}','FontSize',15);
    xh = text(half_time + 50,0.17,'{\it a}_{21}','FontSize',15);
    xh = text(half_time + 50,0.-0.02,'{\it b}_{12}','FontSize',15);
    xh = text(half_time + 50,0.-0.58,'{\it b}_{11}','FontSize',15);
    xh = text(half_time + 50,0.-0.79,'{\it a}_{22}','FontSize',15);
    xh = text(half_time + 50,0.-1.2,'{\it a}_{11}','FontSize',15);
    xh = text(half_time + 50,0.-0.21,'{\it b}_{21}','FontSize',15);
end

