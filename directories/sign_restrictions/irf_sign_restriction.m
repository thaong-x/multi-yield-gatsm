function Oirf = irf_sign_restriction(Prop,nfct,betaRB,TT)

% Authors: Christiane Baumeister and Arnoud Stevens
% Modifications: Bruno De Backer

n = nfct;
l = Prop.l;
p = Prop.p;

beta = betaRB;

% Calculations: IRFs for each shock
IRFs=zeros(n,l,n);                 
for ii=1:n   %for each shock
    % Shock Matrix
    %%%%%%%%%%%%%%
    E=zeros(n,1);
    if Prop.shockSt==0
        E(ii,1)=1;      %1 st dev shock
    elseif Prop.shockSt==1
        E(ii,1)=1/TT(ii,ii); %Unit shock (standardized) 
    else
        errordlg('Prop.shockSt must be either 0 or 1','Invalid IRF Options')
        error('Prop.shockSt must be either 0 or 1')
    end

    % Matrix to be filled with IRFs
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    IRF = zeros(n,p+l);

    % First p columns
    AA(:,:) = eye(n,n);
    A0 = beta(:,1);
    Ax = zeros(n,1);
    for mm=1:p
        Ap=beta(:,1+1+(mm-1)*n:1+mm*n);
        AA=AA-Ap;
    end
    B0 = inv(AA)*A0 + inv(AA)*Ax;
    IRF(:,1:p)=repmat(B0,1,p);
    % IRF at impact: fill the p+1 column of IRF
    ZX = IRF(:,1:p);
    ZX = fliplr(ZX);
    ZX = reshape(ZX,n*p,1);
    ZX = cat(1,1,ZX);
    Z = beta*ZX + TT*E;
    IRF(:,p+1)=Z;
    % Other IRFs: fill the remaining columns of IRF: p+2 -> %p+l
    for nn=p+2:p+l
        ZX = IRF(:,nn-p:(nn-p)+(p-1));
        ZX = fliplr(ZX);
        ZX = reshape(ZX,n*p,1);
        ZX = cat(1,1,ZX);
        Z = beta*ZX;
        IRF(:,nn)=Z;
    end

    % Summary: storing the results
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Reduce the IRF matrix (start: impact -> END:l)
    IRF1=IRF(:,p+1:p+l);
    if Prop.irfPl==0
        IRF2=IRF1-(repmat(B0,1,l));
    elseif Prop.irfPl==1
        IRF2=IRF1;
    else
        errordlg('Prop.irfPl must be either 0 or 1','Invalid IRF Options')
        error('Prop.irfPl must be either 0 or 1')
    end

    IRFs(:,:,ii)=IRF2;
end            

% Output
Oirf.IRFs=IRFs;
