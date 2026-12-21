% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function [Psi, Dtheta_y,Dtheta_Xs,Dtheta_A,Dtheta_B,Dtheta_C,Dtheta_D]=calcPsi(Dtheta_X_previous,Ahat,Bhat,Chat,idx_y_p,Ut,Tu,p,q,nhat,ni)
%% this p is not exactly the number of the whole output, but the number of
%% the outputs being sampled at this moment.

lentheta = (p+q)*nhat;
p_p = length(idx_y_p);

%% calcDtheta_A
for j=1:lentheta
    pjA=Ahat;
    pjA(nhat+1:2*nhat,nhat+1:2*nhat)=Ahat;
    % get related y index
    if j<=nhat*p
        irow=ceil(j/nhat);
        icolumn=mod(j,nhat);
        if icolumn==0
            icolumn=nhat;
        end
        pjA(nhat+(irow-1)*ni+1,icolumn)=1;
    end
    if j==1
        Dtheta_A=pjA;
    else
        Dtheta_A(end+1:end+2*nhat,end+1:end+2*nhat)=pjA;
    end
end

%% calcDtheta_B
for j=1:lentheta
    pjB=Bhat;
    pjB(nhat+1:2*nhat,1:q)=zeros(size(Bhat));
    % get related y index
    if j>nhat*p
        irow=ceil((j-nhat*p)/q);
        icolumn=mod((j-nhat*p),q);
        if icolumn==0
            icolumn=q;
        end
        pjB(nhat+(irow-1)*ni+1,icolumn)=1;
    end
    if j==1
        Dtheta_B=pjB;
    else
        Dtheta_B=[Dtheta_B; pjB];
    end
end

%% calcDtheta_C
Dtheta_C=[];
for i=idx_y_p
    Dtheta_Ci=[];
    for j=1:lentheta
        pjC=[zeros(1,nhat), Chat(i,:)];
        Dtheta_Ci(end+1,end+1:end+2*nhat)=pjC;
    end
    Dtheta_C=[Dtheta_C; Dtheta_Ci];
end

%% calcDtheta_D

Dtheta_D=zeros(p_p*lentheta,q);

aux_model = ss(Dtheta_A,Dtheta_B,Dtheta_C,Dtheta_D);

%% calc Dtheta_y;%%Dtheta_C*e^Dtheta_A*Dtheta_X_previous+integrate(Dtheta_A*Dtheta_B*u)Dtheta_+Dtheta_D*u;
[Dtheta_y, ~, Dtheta_Xs]=lsim(aux_model,Ut,Tu,Dtheta_X_previous);
Psi=reshape(Dtheta_y(end,:)',lentheta,p_p);
% Dtheta_X=Dtheta_Xs(end,:)';
