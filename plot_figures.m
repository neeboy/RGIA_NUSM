% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

% 图1
plot_theta(t_y_seq, Theta_matrix, Tend, theta0, KalmanFilter, data_NUSM.downsampling_type)
theta__error_norm_1 = norm(theta0- Theta_matrix(end,:),1)/length(theta0)
mean_theta_error = mean(theta0- Theta_matrix(end,:))
std_theta_error = std(theta0- Theta_matrix(end,:))

% 图2
[yhatvec, ~, xhatvec] = lsim(identmodel,fastInput,time); % compatible to octave
plot_output_error(data_NUSM, yhatvec, KalmanFilter);
if KalmanFilter
    tmpx = x_hats;
else
    tmpx = x_preds;
end

std_y = sqrt(norm((fastOutput - yhatvec).*data_NUSM.output_downsample,"fro")/sum(sum(data_NUSM.output_downsample)))

nhat = 3
% 图3
plot_iter_state_error(data_NUSM, t_y_seq, idx_y_seq, X, tmpx, KalmanFilter)
std_iter_x = sqrt(norm(X(idx_y_seq,:)-tmpx,"fro")/length(idx_y_seq)/nhat)

% 图4
plot_state_error(data_NUSM, t_y_seq, idx_y_seq, X, xhatvec, KalmanFilter)
% std_x = std(reshape(X(idx_y_seq,:)-xhatvec(idx_y_seq,:),numel(xhatvec(idx_y_seq,:)),1))
std_x = sqrt(norm(X(idx_y_seq,:)-xhatvec(idx_y_seq,:),"fro")/length(idx_y_seq)/nhat)

% 图5
eigvec = zeros(length(t_y_seq),sysparam.p);
nhat = 3;
ni = 1;
for iseq = 1:length(t_y_seq)
    theta = Theta_matrix(iseq,:);
    for i = 1:p
        for j = 1:nhat
            Ahat(i*ni,j) = theta((i-1)*nhat+j);
        end
    end
    eigvec(iseq,:) = real(eig(Ahat));
end
plot_identified_eigvalue(t_y_seq, eigvec, eigA, Tend, KalmanFilter, sysparam.downsampling_type);


