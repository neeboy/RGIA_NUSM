% Copyright (c) 2006-2026 Boyi Ni
% SPDX-License-Identifier: LicenseRef-MITNC-1.0
% See LICENSE for the full license terms.

function [theta, Ahat, Bhat, Chat, Dhat] =initial_identmodel(p,q,nhat,SI)
for i=1:p
	RI(i)=sum(SI(1:i));  %% row index
end
Ahat=zeros(nhat);
for i=1:p
    for j=1:p
        if i==j
            Ahat(RI(i),RI(j)-SI(j)+1:RI(j))=-0.5*ones(1,SI(j));
            for ii=1:SI(i)-1
                Ahat(RI(i)-SI(i)+ii,RI(j)-SI(j)+ii+1)=1;
            end
        else
            Ahat(RI(i),RI(j)-SI(j)+1:RI(j))=0.003*ones(1,SI(j));
        end
    end
end
Bhat=0.003*ones(nhat,q);
Chat=zeros(p,nhat);
for i=1:p
    Chat(i,1+RI(i)-SI(i))=1;
end
Dhat=zeros(p,q);
IdentModel=ss(Ahat,Bhat,Chat,Dhat);

% % initial theta
count=1;
for i=RI
    for j=1:nhat
        theta(count,1)=Ahat(i,j);
        count=count+1;
    end
end
for i=1:nhat
    for j=1:q
        theta(count,1)=Bhat(i,j);
        count=count+1;        
    end
end
for i=1:p
    for j=1:q
		theta(count,1)=Dhat(i,j);
        count=count+1;
    end
end