function out = kalmanffwboot(y, a, b, sigma, mu, phi, psi, xPrev, pPrev, mdsp)

[n, k] = size(y);
if n > k, y=y';end
s = length(psi);
sigmaSquare = sigma*sigma';
psiSquare   = psi*psi';
% Computations
% Preallocation
nanInd  = eye(k);
nanInd(isnan(y(:,1)),:)=[];
[xPrev, pPrev, loglik, jxErr, jyErr, f, gain, fChol]=  kalmanstepsboot(y(~isnan(y(:,1)),1),nanInd*a, nanInd*b, ...
    nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
out{1}.yNaN     = (~isnan(y(:,1))==1); 
out{1}.nanInd   = nanInd; 
out{1}.xUpd     = xPrev;
out{1}.yErr     = jyErr';
out{1}.yErrStd  = fChol\jyErr;
out{1}.xErr     = jxErr;
out{1}.loglik   = loglik;
out{1}.f        = f;
out{1}.gain     = gain;
out{1}.fChol    = fChol;
out{1}.logLik   = loglik;
out{1}.ind = [mdsp.stationary_rFactors ones(1,mdsp.untitVar)];
for j=2:n           % other steps
    nanInd  = eye(k);
    nanInd(isnan(y(:,j)),:)=[];
    [xPrev, pPrev, loglik, jxErr, jyErr, f, gain, fChol]=  kalmanstepsboot(y(~isnan(y(:,j)),j),nanInd*a, nanInd*b, ...
        nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
    out{j}.yNaN     = (~isnan(y(:,j))==1); 
    out{j}.nanInd   = nanInd; 
    out{j}.xUpd     = xPrev;
    out{j}.yErr     = jyErr;
    out{j}.yErrStd  = fChol\jyErr;
    out{j}.xErr     = jxErr;
    out{j}.loglik   = loglik;
    out{j}.f        = f;
    out{j}.gain     = gain;
    out{j}.fChol    = fChol;
    out{j}.logLik   = loglik;
    out{j}.ind      = [mdsp.stationary_rFactors ones(1,mdsp.untitVar)];

end



    function [xUpd, pUpd, logLik, xErr, yErr, f, gain, fChol]= kalmanstepsboot(yStp, aStp, bStp, sigmaSquareStp,...
            muStp, phiStp, psiSquareStp, xPrevStp, pPrevStp,modSpec)
        xPrd    =   muStp + phiStp * xPrevStp;
        yErr    =   yStp - aStp - bStp * xPrd;
        ind = [modSpec.stationary_rFactors ones(1,modSpec.untitVar)];
        jpPrevStp = pPrevStp(ind>0,ind>0);
        jphiStp = phiStp(ind>0,ind>0);
        jpsiSquareStp = psiSquareStp(ind>0,ind>0);
        jpPrd   = jphiStp *jpPrevStp *  jphiStp' + jpsiSquareStp;
        jpPrd    = (jpPrd+jpPrd')/2;
        jbStp = bStp(:,ind>0);
        ff      =   jpPrd * jbStp';
        f       = jbStp * ff + sigmaSquareStp;
        fChol = chol(f)';
        fInv  = f\eye(length(f));
        gain  =   ff * fInv;
        gain(abs(gain)<10e-15) = 0;
        xErr = zeros(size(xPrd,1),1);
        xErr(ind>0,:) = gain * yErr;
        xUpd  =   xPrd + xErr;
        pUpd   = zeros(size(pPrevStp,1),size(pPrevStp,2));
        jpUpd  =   jpPrd - gain * jbStp *jpPrd; %(eye(size(pPrd,1)) - gain * bStp) * pPrd;%
        jpUpd = (jpUpd + jpUpd')/2;
        pUpd(ind>0,ind>0) = jpUpd;
        logLik=  -(0.0*numel(yErr)) * log(2*pi) - 0.5*log(det(f)) - 0.5*((yErr' *  fInv) * yErr); % by the identity |A|=|chol(A)*chol(A)'|= |chol(A)|*|chol(A)'|;
    end
end


