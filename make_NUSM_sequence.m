% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function [idx_y_seq, t_y_seq, yseq, useq] = make_NUSM_sequence(data_NUSM,p,q)

    idx_y_seq = 1;
    for i = 1:p
        idx_y_seq = [idx_y_seq; find(data_NUSM.output_downsample(:,i))];
    end
    idx_y_seq = unique(idx_y_seq);
    t_y_seq = data_NUSM.Input{1}.time(idx_y_seq);

    Output = data_NUSM.Output;
    yseq = zeros(length(t_y_seq),p);

    for j = 1:length(t_y_seq)
        for i = 1:p
            if ~isempty(Output{i}.time) && Output{i}.time(1) == t_y_seq(j)
                yseq(j,i) = Output{i}.value(1);
                Output{i}.value(1) = [];
                Output{i}.time(1) = [];
            end
        end
    end

    for i = 1:q
        useq(:,i) = data_NUSM.Input{i}.value;
    end
end
