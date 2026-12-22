% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function Mserial = MakeM(CPN)
% MAKEM create a M-series with seed CPN
% Mserial = MakeM(CPN)
% CPN is a binary vector that decide the initial condition of the series

% neeboy 4-16-2005
sz=size(CPN);
feedback=sz(2)-1;
bit=CPN(1);
cycle=power(2,bit)-1;
Mserial=zeros(cycle,1);
seed=floor(2*rand(bit,1));
for index=1:cycle
    Mserial(index)=xor(seed(CPN(1)),seed(CPN(2)));
    for ind=3:feedback
        Mserial(index)=xor(seed(CPN(ind)),Mserial(index));
    end
    for j=bit:-1:2
        seed(j)=seed(j-1);
    end
    seed(1)=Mserial(index);
end
for index=1:cycle
    if Mserial(index)==0
        Mserial(index)=-1;
    end
end
