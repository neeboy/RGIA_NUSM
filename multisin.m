% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function Input0=multisin(PEV,omega,q,time)
% generate multi sinusoidal signals

lenV=PEV*length(omega);
longomega=5*reshape(omega*ones(1,PEV),lenV,1);

len=length(time);

for i=1:q
    disp(['assigning the ', num2str(i),'th input']);
    Input0(:,i)=sin(1*time(1:len)*longomega'.*(3*ones(len,1)*rand(1,lenV))+2*pi*ones(len,1)*rand(1,lenV))*rand(lenV,1)/q;
end