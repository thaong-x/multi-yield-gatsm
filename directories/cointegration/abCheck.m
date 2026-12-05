function out = abCheck(mu,phi,psi,lambda1,lambda0,delta0,delta1,T,k)
% note that: 
% (1) ln(p) = A + B * X               
% (2) the unit of time is one quarter
A               = zeros(T,1);   B               = zeros (T,k);
out.ALoad       = A;            out.BLoad       = B;
out.APrem       = A;            out.BPrem       = B;
out.APrem2y     = A;            out.BPrem2y     = B;
out.APrem1y     = A;            out.BPrem1y     = B;
out.APrem6m     = A;            out.BPrem6m     = B;
out.APremDec    = B;            out.BPremDec    = B; 
A(1,1)          = -delta0/4;      out.ALoad(1,1)  = -A(1,1);
B(1,:)          = -delta1'/4;     out.BLoad(1,:)  = -B(1,:);
muEq            = mu  - psi * lambda0;
Lambda          = psi .* repmat((ones(k,1)./diag(psi))',k,1);  % To be used in the decomposition of the oadings of the expetcted excess retuns
diagPsi         = diag((diag(psi))); % To be used in the decomposition of the oadings of the expetcted excess retuns
phiPrem = zeros(k,k,T);
phiPrem(:,:,1) = eye(k);
for j = 2:T
    phiPrem(:,:,j)  =   phiPrem(:,:,j-1) + phi^(j-1);
    bpsi            =    B(j-1,:) * psi;
    B(j,:)          =    B(j-1,:) * phi - bpsi * lambda1 -delta1'/4; 
    A(j)            =    A(j-1) + 0.5 * (bpsi) * (bpsi)' + B(j-1,:) * muEq - delta0/4;
    % compute the loadings of the yield curve 
    out.ALoad(j)    =   -A(j)/j;
    out.BLoad(j,:)  =   -B(j,:)/j;
    % compute the  
    out.APrem(j)    =    delta0 +  (B(j-1,:) * psi) * lambda0 - 0.5 * (B(j-1,:) * psi)  * (B(j-1,:) * psi)';
    out.BPrem(j,:)  =    (B(j-1,:) * psi) * lambda1;
    % decompose the loadings of the expetcted excess retuns (one quater holding period)   
    out.APremDec(j,:) =    delta0 + (B(j-1,:) * Lambda * (diagPsi * (diag(lambda0))));
    out.BPremDec(j,:) =    B(j-1,:) * Lambda * (diagPsi* (diag(lambda1(:,6))));
    
    if j > 8 % Compute the excpected excess holding returns 
        out.APrem2y(j)   =  (A(j-8) + A(8) - A(j)+ B(j-8,:) * (eye(k) + phi + phi^2 +  phi^3 ...
        +  phi^4 + phi^5 + phi^6 + phi^7)*mu);
        out.BPrem2y(j,:) =  ((B(j-8,:) * phi^8 - B(j,:))  + B(8,:));
        
    end
    if j > 4 % Compute the excpected excess holding returns 
        out.APrem1y(j)   =  (A(j-4) + A(4) - A(j)+ B(j-4,:) * (eye(k) + phi + phi^2 +  phi^3)*mu);
        out.BPrem1y(j,:) =  ((B(j-4,:) * phi^4 - B(j,:))  + B(4,:));
        
    end 
    if j > 2 % Compute the excpected excess holding returns 
        out.APrem6m(j)      =  (A(j-2) + A(2) - A(j)+ B(j-2,:) * (eye(k) + phi)*mu);
        out.BPrem6m(j,:)    =  ((B(j-2,:) * phi^2 - B(j,:))  + B(2,:));
        out.APrem6mDiff(j)  =  (A(j-2) + A(1) - A(j-1)+ (B(j-2,:) * ...
            (eye(k) + phi)- B(j-1,:)+ B(1,:))*mu);
        out.BPrem6mDiff(j,:)=   B(j-2,:) * phi^2 - (B(j-1,:) - B(2,:))* phi;        
    end
    for jj =2:j 
        out.APremFull(j,jj)   =  (A(j-(jj-1)) + A((jj-1)) - A(j) + ...
            B(j-(jj-1),:) * phiPrem(:,:,jj-1)*mu)*4/(jj-1);
        out.BPremFull(j,:,jj) =  ((B(j-(jj-1),:) * phi^(jj-1) - B(j,:))...
            + B((jj-1),:))*4/(jj-1);
    end
end
out.ALoad = out.ALoad*4;
out.BLoad = out.BLoad*4;
out.APrem = out.APrem*4;
out.BPrem = out.BPrem*4; 
out.APrem6m = out.APrem6m*2; 
out.BPrem6m = out.BPrem6m*2;
out.APrem2y = out.APrem2y/2;
out.BPrem2y = out.BPrem2y/2;
