% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
%%%% Call script to generate a Random statespace model, and data %%%%
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %

function [data_NUSM, IOdata] = gen_model_data_3I3O(sysparam, IST_factors, OST_factors)
    disp('creating system...');

    n0=sysparam.n0;
    fastTs=sysparam.fastTs;
    Tend=sysparam.Tend;
    process_noise=sysparam.process_noise;

    sysparam.Tend = sysparam.Tend;

    % A2=[-0.4  0    0;
    %     0    -0.7  0;
    %     0     0   -1];
    % A2 = A;

    ssmodel=ss(sysparam.A,sysparam.B,sysparam.C,sysparam.D);
    % ssmodel2=ss(A2,B,C,D);

    X_init=sqrt(process_noise)*randn(n0,1);
    IOdata=genIOforRGIA(ssmodel,sysparam,[],sysparam.type,X_init);
    fastInput = IOdata.Input;
    fastOutput = IOdata.Output;
    X =IOdata.X;
    disp('RandSSdata finished')

    %% get NUSM rate we need data_NUSM only
    disp('begin downsampling (NUSM)...');
    data_NUSM = downsample_RGIA_NUSM(fastInput,fastOutput,sysparam,IST_factors, OST_factors);
    data_NUSM.X = X; % 是用来查看状态估计是否正确    
end
