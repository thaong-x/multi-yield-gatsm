function out = cointegration(muSt,phiSt,sSt,tv,untitVar,sRw)

delta   = (eye(size(phiSt,1))-phiSt); 
aSt     = delta*muSt; 
cSt     = delta*tv;  
[out.mu out.phi out.sig]= transitioneqliq(aSt,...
    phiSt,cSt,sSt,zeros(untitVar,1),...
    eye(untitVar),zeros(untitVar,size(phiSt,1)),sRw,size(phiSt,1),untitVar);
end

   function [mu phi psi]= transitioneqliq(Ao,Bo,Co,So,Au,Bu,Cu,Su,ko,ku)
        % This function does the following trasformation
        % Consider the following system
        % Xo(t) = Ao + Bo * Xo(t-1) + Co * Xu(t) + So * eo(t)   (1)
        % Xu(t) = Au + Bu * Xu(t-1) + Cu * Xo(t) +  Su * eu(t)  (2)

        % Where:
        % "o" stands for observable variable (ko)
        % "u" stands for unobservable variable (ku)

        % rewrite 1 and 2 as
        % Xo(t) - Co * Xu(t) = Ao + Bo * Xo(t-1) + So * eo(t)
        % Xu(t) - Cu * Xl(t) = Au + Bu * Xu(t-1) + Su * eu(t)

        % Therefore, we can consider (1) and (2) as the transition equation of our
        % state space from :
        % D * X(t) = mu + phi * X(t-1) + psi * e(t)
        % With
        % mu = [Ao
        %      Au]
        % phi = [Bo  0
        %       0   Bu]
        % D = [I   -Co
        %      -Cu  I] 
        % psi = [So   0
        %       0   Su]
        % or
        % X(t) = D^(-1) * mu + D^(-1) * phi * X(t-1) + D^(-1) * psi * e(t)
        D       =   [eye(ko)  -Co;  -Cu   eye(ku)];
        invD    =   D\eye(size(D,2));        
        mu  =   invD *  [Ao; Au];
        phi =   invD *  [Bo  zeros(ko,ku); zeros(ku,ko)  Bu];
        psi =   invD *  [So  zeros(ko,ku); zeros(ku,ko)  Su];
    end