function out = ab(mu,phi,psi,lambda1,lambda0,delta0,delta1,T,k,units)

% note that: 
% (1) ln(p) = a + b * X               
% (2) the unit of time is one quarter
a               = zeros(T,1);   b               = zeros (T,k);
out.aLoad       = a;            out.bLoad       = b;
out.aPrem       = a;            out.bPrem       = b;
a(1,1)          = -delta0;      out.aLoad(1,1)  = -a(1,1);
b(1,:)          = -delta1;      out.bLoad(1,:)  = -b(1,:);
h = 1;
muEq            = mu  - psi * h * lambda0;
for j = 2:T 
    bpsi            =    b(j-1,:) * psi;
    b(j,:)          =    b(j-1,:) * phi - bpsi * h...
        * lambda1 - delta1; 
    a(j)            =    a(j-1) + 0.5 * (bpsi) * (bpsi)'  ...
        + b(j-1,:) * muEq - delta0;
    % compute the loadings of the yield curve 
    out.aLoad(j)    =   -a(j)/j;
    out.bLoad(j,:)  =   -b(j,:)/j;
    out.aPrem(j)    =    delta0 +  (b(j-1,:) * psi) * lambda0 - 0.5 * (b(j-1,:) * psi)  * (b(j-1,:) * psi)';
    out.bPrem(j,:)  =    (b(j-1,:) * psi) * lambda1;
end