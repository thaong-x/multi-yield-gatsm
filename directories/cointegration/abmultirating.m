function out = abmultirating(mu,phi,psi,lambda1,lambda0,delta0,delta1,T,k,units,noBonds)

% T=100;
units.stateEq = eye(k);
units.yields = 1;
 
a  = zeros(noBonds*T,1);    aNoPor  = zeros(noBonds*T,1);
b  = zeros(noBonds*T,k);    bNoPor  = zeros(noBonds*T,k);
posBonds = 1:T:noBonds*T;
out.aLoad       = a;            out.bLoad       = b;
aLoadNoPor      = a;            bLoadNoPor      = b;
out.aPremFull   = a;            out.bPremFull   = b;
out.aLrFull     = a;            out.bLrFull     = b;   
% out.aPrem       = a;            out.bPrem       = b;
a(posBonds,1)        = -delta0/12;   out.aLoad(posBonds,1)  = -a(posBonds,1);
b(posBonds,:)        = -delta1/12;   out.bLoad(posBonds,:)  = -b(posBonds,:);
aNoPor(posBonds,1)   = -delta0/12;   aLoadNoPor(posBonds,1)  = -aNoPor(posBonds,1);
bNoPor(posBonds,:)   = -delta1/12;   bLoadNoPor(posBonds,:)  = -bNoPor(posBonds,:);
 
muEq            = mu  - psi * units.stateEq * lambda0;
posBonds        = posBonds-1;
phiPrem         = zeros(k,k,T);
phiPrem(:,:,1)  = eye(k);
for j = 2:T
    phiPrem(:,:,j)  =    phiPrem(:,:,j-1) + phi^(j-1);
    bpsi            =    b(posBonds+j-1,:) * psi;
    bpsiNoPor       =    bNoPor(posBonds+j-1,:) * psi; 
    b(posBonds+j,:) =    b(posBonds+j-1,:) * phi - bpsi * units.stateEq * lambda1 - delta1/12;
    a(posBonds+j)   =    a(posBonds+j-1) + 0.5 * diag((bpsi) * (bpsi)') * units.yields ... 
        + b(posBonds+j-1,:) * muEq - delta0/12;
    bNoPor(posBonds+j,:) =    bNoPor(posBonds+j-1,:) * phi - delta1/12;
    aNoPor(posBonds+j)   =    aNoPor(posBonds+j-1) + 0.5 * diag((bpsiNoPor) * (bpsiNoPor)') * units.yields ...
        + bNoPor(posBonds+j-1,:) * mu - delta0/12;
    % compute the loadings of the yield curve
    out.aLoad(posBonds+j)       =   -a(posBonds+j)/j;
    out.bLoad(posBonds+j,:)     =   -b(posBonds+j,:)/j;
    aLoadNoPor(posBonds+j)      =   -aNoPor(posBonds+j)/j;
    bLoadNoPor(posBonds+j,:)    =   -bNoPor(posBonds+j,:)/j;
    %     out.aPrem(posBonds+j)     =    delta0 +  (b(posBonds+j-1,:) * psi) * lambda0 -...
    %         0.5 * diag((b(posBonds+j-1,:) * psi)  * (b(posBonds+j-1,:) * psi)');
    %     out.bPrem(posBonds+j,:)   =    (b(posBonds+j-1,:) * psi) * lambda1;
    %     out.aPrem(posBonds+j)       =    delta0 +  (b(posBonds+j-1,:) * psi)  * units.yields * lambda0 -...
    %         0.5 * diag((b(posBonds+j-1,:) * psi)   * units.yields * (b(posBonds+j-1,:) * psi)');
    %     out.bPrem(posBonds+j,:)     =    (b(posBonds+j-1,:) * psi) * lambda1 * units.stateEq;
%     if any(any(abs(out.bLoad(posBonds+j,:))> 1))
%         out.aLoad     =   out.aLoad*12;
%         out.bLoad     =   out.bLoad*12;
%         out.penalty   =  1;
%         return
%     end
    %         for jj =2:min(j,13) % jj = holding period, j =
    %             hpd     = (jj-1);  matur   = j;
    %             out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur) + ...
    %                   b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
    %             out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
    %                 + b((posBonds+hpd),:));
    %     %         out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) - a(posBonds+matur) + ...
    %     %               b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
    %     %         out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
    %     %             );
    %         end

    if j >= 13 % jj = holding period, j =
        jj =13; % jj = holding period, j =
        hpd     = (jj-1);  matur   = j;
        out.aPremFull(posBonds+matur,hpd)     =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur) + ...
            b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
        out.bPremFull(posBonds+matur,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
            + b((posBonds+hpd),:));
        out.aLrFull(posBonds+matur,hpd)     =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur));
        out.bLrFull(posBonds+matur,:,hpd)   =  ((b(posBonds+matur-hpd,:) - b(posBonds+matur,:)) + b((posBonds+hpd),:));        
%         out.aPremFull(posBonds+matur,hpd)     =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur));
%         out.bPremFull(posBonds+matur,:,hpd)   =  ((b(posBonds+matur-hpd,:) - b(posBonds+matur,:)) + b((posBonds+hpd),:));        
%         if any(any((out.aPremFull(posBonds+matur,hpd)<0)))
%             disp('negative const')
%             out.aLoad     =   out.aLoad*12;
%             out.bLoad     =   out.bLoad*12;
%             out.penalty   =  1;
%             return
%         end
        %         out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) - a(posBonds+matur) + ...
        %             b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
        %         out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
        %             );
    end
    
%      if j >= 37 % jj = holding period, j =
%         jj = 37; % jj = holding period, j =
%         hpd     = (jj-1);  matur   = j;
%         aPremFull24 =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur) + ...
%             b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
%         if any(any((aPremFull24<0)))
%             disp('negative const0')
%             out.aLoad     =   out.aLoad*12;
%             out.bLoad     =   out.bLoad*12;
%             out.penalty   =  1;
%             return
%         end
% %                 out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) - a(posBonds+matur) + ...
%         %             b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
%         %         out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
%         %             );
%      end
    
%     if j >= 25 % jj = holding period, j =
%         jj =25; % jj = holding period, j =
%         hpd     = (jj-1);  matur   = j;
%         aPremFull24 =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur) + ...
%             b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
%         if any(any((aPremFull24<0)))
%             disp('negative const1')
%             out.aLoad     =   out.aLoad*12;
%             out.bLoad     =   out.bLoad*12;
%             out.penalty   =  1;
%             return
%         end
%         %         out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) - a(posBonds+matur) + ...
%         %             b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
%         %         out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
%         %             );
%     end
    
%         for jj =2:min(j,13) % jj = holding period, j =
%             hpd     = (jj-1);  matur   = j;
%             out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur) + ...
%                   b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
%             out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
%                 + b((posBonds+hpd),:));
%     %         out.aPremFull(posBonds+matur,hpd) =  (a(posBonds+matur-hpd) - a(posBonds+matur) + ...
%     %               b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
%     %         out.bPremFull(posBonds+j,:,hpd)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
%     %             );
%         end

    if (j>=13) % jj = holding period, j =
        hpd     = 12;  matur   = j;
        out.aPrem1y(posBonds+matur) =  (a(posBonds+matur-hpd) + (a(posBonds+hpd)) - a(posBonds+matur) + ...
            b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
        out.bPrem1y(posBonds+j,:)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
            + b((posBonds+hpd),:));
        %         out.aPrem1y(posBonds+matur) =  (a(posBonds+matur-hpd) - a(posBonds+matur) + ...
        %             b(posBonds+matur-hpd,:) * (phiPrem(:,:,hpd)*mu));
        %         out.bPrem1y(posBonds+j,:)   =  ((b(posBonds+matur-hpd,:) * phi^hpd - b(posBonds+matur,:))...
        %             );
    end
end
out.aLoad     =  out.aLoad*12;
out.bLoad     =  out.bLoad*12;
out.aLoadTp   =  out.aLoad - aLoadNoPor*12;
out.bLoadTp   =  out.bLoad - bLoadNoPor*12;
out.penalty   =  0;