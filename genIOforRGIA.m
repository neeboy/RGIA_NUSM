% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function IOdata = genIOforRGIA(ssmodel,sysparam,Input0,type,X0)
% GENIODATA From model and input, generate the Output data.

% Different type is given: ms,sin,pr,st,rp,rd means multi-sin, sin, pseudo
          %rand, step, ramp, randn
%% if control_model is given, it automatically goto closed-loop system
% SAMPLING


field=fieldnames(sysparam);
for i=1:length(field)
	eval([field{i},'=sysparam.',field{i},';']);
end

time=(0:fastTs:Tend)'; %% finest sampling grid
len=length(time);  %% length of "time"

if nargin<4
    type='ms';
end

omega=abs(pole(ssmodel(1,1)));
if nargin<3 || (nargin>3 && isempty(Input0))
	Input0=genInput(sysparam,type,omega);
end

%% store back
q=sysparam.q;

ampt=2;
Input=Input0*ampt;

%% GENETATE OUTPUT
X=X0';
for i=2:len
    [y_noise_free,part_t,X_noise_free]=lsim(ssmodel,Input(i-1:i,:),time(i-1:i)'-time(i-1),X(i-1,:)'); % 去掉
    % [y_noise_free,part_t,X_noise_free]=lsim(ssmodel,Input(i-1:i,:),time(i-1:i)'-time(i-1),X(i-1,:)','zoh');

    X(i,:)=X_noise_free(end,:)+sqrt(process_noise)*randn(1,n0);
    Output(i,:)=y_noise_free(end,:)+sqrt(output_noise)*randn(1,p);
end

IOdata.Input=Input;
IOdata.Output=Output;
IOdata.time=time;
IOdata.class='IODATA';
IOdata.X=X;

display = false;
if display
    %%%% SHOW INPUT
    figure
    for i=1:q
        subplot(q,1,i)
        plot(time(1:1000), Input(1:1000,i))
    end
    title('Input')
    %%%%%

    %%%% SHOW OUTPUT
    figure
    for j=1:p
        subplot(p,1,j)
        plot(time(1:1000), Output(1:1000,j))
    end
    title('Output')
    %%%%%

    %%%% FFT %%%%%
    freq = -1/fastTs:2/Tend:1/fastTs;
    figure
    for i=1:q
        subplot(q,1,i)
        plot(freq, abs(fft(Input(:,i))))
    end
    title('fft')
end
disp('finished')
