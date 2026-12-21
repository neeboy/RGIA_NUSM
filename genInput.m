% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function Input0=genInput(sysparam,type,omega)
% GENOUTPUT function used to generate input signal through a
% combination of simple signals

field=fieldnames(sysparam);
for i=1:length(field)
	eval([field{i},'=sysparam.',field{i},';']);
end
time=(0:fastTs:Tend)'; %% finest sampling grid
len=length(time);  %% length of "time"

disp('creating Input...')
switch type
    case 'ms' %% multi Sinosoidal
        Input0=multisin(PEV,omega,q,time);
    case 'sin' %% sinosoidal
        sig=sym(zeros(q,1));   % % SINUSOIDAL
        for i=1:q
            sig(i)=sin(i*pi*t);
        end
        time=(0:fastTs:Tend)';
        len=length(time);
        for i=1:q
            Input0(:,i)=subs(sig(i),'t',time);
        end
    case 'pr' %% pseudo random :M series
        % % PSEUDO RANDOM SERIES, NEW USAGE
        DSratio=50;
        Mcyclebit=10;
        Mlength=Tend/fastTs/DSratio;
        Mcycle=power(2,Mcyclebit)-1;          %%%%%   get user input
        for i=1:q
            MSequence=PRS(Mcyclebit);
            remain=Mlength;
            index=1;
            while remain>=Mcycle
                remain=remain-Mcycle;
                InputData.y(index:index+Mcycle-1)=MSequence;
                index=index+Mcycle;
            end
            if remain>=0
                InputData.y(index:index+remain)=MSequence(1:remain+1);
            end
            temp(:,i)=InputData.y';
        end
        for ind=1:length(temp)
            for i=1:q
                Input0((ind-1)*DSratio+1:ind*DSratio,:)=ones(DSratio,1)*temp(ind,:);
            end
        end
        Input0=Input0(1:Tend/fastTs+1,:);
    case 'st'  %% step
        Input0=ones(len,q);  % step input
    case 'rp'  %% ramp
        Input0=zeros(len,q);  %%%ramp input
        for i=1:q
            Input0(:,i)=(0:len-1)';
        end
    case 'rd'  %% rand
        Input0=randn(len,q);  % rand ( not proper, integration not available)
    otherwise,
end