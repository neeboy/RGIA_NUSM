% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function Mserial=PRS(Mcyclebit)
% PRS create a Pseudo random sequence
Mcycle=power(2,Mcyclebit)-1;
switch Mcyclebit
    case 3
        Mserial=MakeM([3,1,0]);
    case 4
        Mserial=MakeM([4,1,0]);
    case 5
        Mserial=MakeM([5,2,0]);
    case 6
        Mserial=MakeM([6,1,0]);
    case 7
        Mserial=MakeM([7,1,0]);
    case 8
        Mserial=MakeM([8,7,2,1,0]);
    case 9
        Mserial=MakeM([9,4,0]);
    case 10
        Mserial=MakeM([10,3,0]);
    otherwise
        Mserial=floor(2*rand(Mcycle,1))*2-1;
end                                      %%%%%%% make M serial
        