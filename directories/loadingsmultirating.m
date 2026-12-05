function out = loadingsmultirating(c_q,phi_q,sig_q,rho_0,rho_1,mat,k,freq,nTs,output)
mat     = round(mat,0); 
M       = max(mat); 
a       = zeros(nTs*M,1);    
b       = zeros(nTs*M,k);    
aLoad	= a;            
bLoad	= b;
posBonds            = 1:M:nTs*M;
a(posBonds,1)       = -rho_0/freq;   
aLoad(posBonds,1)	= -a(posBonds,1);
b(posBonds,:)       = -rho_1/freq;   
bLoad(posBonds,:)   = -b(posBonds,:);
posBonds            = posBonds-1;

for j = 2:M
    bSig_q          =    b(posBonds+j-1,:) * sig_q;
    b(posBonds+j,:) =    b(posBonds+j-1,:) * phi_q - rho_1/freq;
    a(posBonds+j)   =    a(posBonds+j-1) + 0.5 * diag((bSig_q) * (bSig_q)') ... 
        + b(posBonds+j-1,:) * c_q - rho_0/freq;
    % compute the loadings of the yield curve
    aLoad(posBonds+j)       =   -a(posBonds+j)/j;
    bLoad(posBonds+j,:)     =   -b(posBonds+j,:)/j;
end
matBasis  =mat; 
for j=1:nTs-1
    mat =   [mat;matBasis+j*M]; 
end  
switch output
    case 'full'
        out.a       =  aLoad(mat,:)*freq;
        out.b       =  bLoad(mat,:)*freq;
        out.aFull   =  aLoad*freq;
        out.bFull   =  bLoad*freq;
    case 'short' 
        out.a       =  aLoad(mat,:)*freq;
        out.b       =  bLoad(mat,:)*freq;
end
