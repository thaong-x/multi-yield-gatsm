function out = kalmanffw(y, a, b, sigma, mu, phi, psi, xPrev, pPrev,model, mdsp)

[n, k] = size(y);
if n > k, y=y';end
s = length(psi);
sigmaSquare = sigma*sigma';
psiSquare   = psi*psi'; 
% Computations
if (model==1)
        % Preallocation
    out.xUpd = zeros(n,s);
    out.yErr  = NaN*y'; 
    out.xErr  = zeros(n,s);
    nanInd  = eye(k);
    nanInd(isnan(y(:,1)),:)=[]; 
        [xPrev, pPrev, loglik, jxErr, jyErr, ~, ~]=  kalmansteps(y(~isnan(y(:,1)),1),nanInd*a, nanInd*b, ...
        nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1

%     out.xUpd = zeros(n,s); 
%     out.yErr  = NaN*y';
%     out.xErr  = zeros(n,s);
%     nanInd  = eye(k);
%     nanInd1 = isnan(y(:,1)); 
%     y(isnan(y(:,1)),1)=0; 
%     diagSigmaSquare = diag(sigmaSquare); 
%     diagSigmaSquare(nanInd1,:) = 10e40; 
%     jsigmaSquare = diag(diagSigmaSquare); 
% 
%     [xPrev, pPrev, loglik, jxErr, jyErr, ~, ~]=  kalmansteps(y(~isnan(y(:,1)),1),nanInd*a, nanInd*b, ...
%         nanInd*jsigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1

    out.xUpd(1,:)   = xPrev;
    out.yErr(1,~isnan(y(:,1))')  = jyErr';
    out.xErr(1,:)  = jxErr;
    out.logLik(1)   = loglik;
    for j=2:n           % other steps
        nanInd  = eye(k);
        nanInd(isnan(y(:,j)),:)=[];
        [xPrev, pPrev, loglik, jxErr, jyErr, ~, ~]=  kalmansteps(y(~isnan(y(:,j)),j),nanInd*a, nanInd*b, ...
                nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1

%         nanInd  = eye(k);
%         nanInd1=isnan(y(:,j)); 
%         y(isnan(y(:,j)),j)=0;
%         diagSigmaSquare = diag(sigmaSquare);
%         diagSigmaSquare(nanInd1,:) = 10e40; 
%         jsigmaSquare = diag(diagSigmaSquare); 
%         
%         [xPrev, pPrev, loglik, jxErr, jyErr, ~, ~]=  kalmansteps(y(~isnan(y(:,j)),j),nanInd*a, nanInd*b, ...
%                 nanInd*jsigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
%             [xPrev, pPrev, loglik, jxErr, jyErr, ~, ~]=  kalmanstepssparse(y(~isnan(y(:,j)),j),sparse(nanInd*a), sparse(nanInd*b), ...
%                 sparse(nanInd*sigmaSquare*nanInd'), sparse(mu), sparse(phi), sparse(psiSquare), xPrev, sparse(pPrev),mdsp); % step 1
            out.xUpd(j,:)   = xPrev;
            out.yErr(j,~isnan(y(:,j)))  = jyErr;
            out.xErr(j,:)  = jxErr;
            out.logLik(j)   = loglik;
    end
else
    
    out.xPrd = zeros(n,s);   out.pPrd = zeros(s,s,n); out.xUpd = zeros(n,s);
    out.pUpd = zeros(s,s,n); out.yErr = zeros(n,k);   % out.f    = zeros(k,k,n);
    % out.k    = zeros(s,k,n);
    out.logLik  = zeros(n,1);
    nanInd  = eye(k);
    nanInd(isnan(y(:,1)),:)=[];
    outj =  kalmancomputations(y(~isnan(y(:,1)),1),nanInd*a, nanInd*b, ...
        nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
    cond = any(any(abs(xPrev)>1e010)||any(any(abs(outj.f))>1e010)||(abs(outj.logLik) > +1e050)||(isnan(outj.logLik)));
    if (cond)
        out.logLik   = -1e050;
        return
    end
    out.logLik(1)   = outj.logLik;
    xPrev           = outj.xUpd;
    pPrev           = outj.pUpd;
    out.xPrd(1,:)   = outj.xPrd';
    out.pPrd(:,:,1) = outj.pPrd;
    out.xUpd(1,:)   = outj.xUpd;
    out.pUpd(:,:,1) = outj.pUpd;
    % out.f(1:end-Indexes.NRiskPremia,1:end-Indexes.NRiskPremia,1)    = outj.f;
    % out.k(:,1:end-Indexes.NRiskPremia,1)            = outj.k;
    out.yErr(1,1:end-sum(isnan(y(:,1)))) = outj.yErr;
    for j=2:n     % other steps
        nanInd  = eye(k);
        nanInd(isnan(y(:,j)),:)=[];
        outj =  kalmancomputations(y(~isnan(y(:,j)),j),nanInd*a, nanInd*b, ...
            nanInd*sigmaSquare*nanInd', mu, phi, psiSquare, xPrev, pPrev,mdsp); % step 1
        out.logLik(j)   = outj.logLik;
        xPrev           = outj.xUpd;
        pPrev           = outj.pUpd;
        out.xPrd(j,:)   = outj.xPrd';
        out.pPrd(:,:,j) = outj.pPrd;
        out.xUpd(j,:)   = outj.xUpd';
        out.pUpd(:,:,j) = outj.pUpd;
        % out.f(1:end-Indexes.N1yInfl,1:end-Indexes.N1yInfl,j)    = outj.f;
        % out.k(:,1:end-Indexes.N1yInfl,j)            = outj.k;
        out.yErr(j,1:end-sum(isnan(y(:,j))))  = outj.yErr;
        cond = any(any(abs(xPrev)>1e010)||any(any(abs(outj.f))>1e010)||(abs(outj.logLik) > +1e050)||(isnan(outj.logLik)));
        if cond ==1
            out.logLik   = -1e050;
            break
        else
            out.logLik(j)   = outj.logLik;
        end
    end
%     1 
 

end 
    function [xUpd, pUpd, logLik, xErr, yErr, fChol, cond]= kalmansteps(yStp, aStp, bStp, sigmaSquareStp,...
            muStp, phiStp, psiSquareStp, xPrevStp, pPrevStp,modSpec,N)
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
        fPsdTest = 0; 
        fChol = [];
        fInv  = f\eye(length(f));
        gain  =   ff * fInv;
        xErr = zeros(size(xPrd,1),1); 
        xErr(ind>0,:) = gain * yErr; 
        xUpd  =   xPrd + xErr; 
        pUpd   = zeros(size(pPrevStp,1),size(pPrevStp,2)); 
        jpUpd  =   jpPrd - gain * jbStp *jpPrd; %(eye(size(pPrd,1)) - gain * bStp) * pPrd;%
        jpUpd = (jpUpd + jpUpd')/2; 
         pUpd(ind>0,ind>0) = jpUpd; 
        logLik=  -(0.0*numel(yErr)) * log(2*pi) - 0.5*log(det(f)) - 0.5*((yErr' *  fInv) * yErr); % by the identity |A|=|chol(A)*chol(A)'|= |chol(A)|*|chol(A)'|;
        cond  = (fPsdTest)||(isnan(logLik)); 
    end 


    function [xUpd, pUpd, logLik, xErr, yErr, fChol, cond]= kalmanstepssparse(yStp, aStp, bStp, sigmaSquareStp,...
            muStp, phiStp, psiSquareStp, xPrevStp, pPrevStp,modSpec,N)
        xPrd    =   muStp + phiStp * xPrevStp; 
        yErr    =   yStp - aStp - bStp * xPrd;
        pPrd   = phiStp *pPrevStp *  phiStp' + psiSquareStp;
        pPrd    = (pPrd+pPrd')/2;
        ff      =   pPrd * bStp';
        f       = bStp * ff + sigmaSquareStp; 
        fPsdTest = 0; 
        fChol = [];
        fInv  = f\eye(length(f));
        gain  =   ff * fInv;
        gain(abs(gain)<10e-15) = 0;
        xErr = gain * yErr; 
        xUpd  =   xPrd + xErr; 
        pUpd  =   pPrd - gain * bStp *pPrd; %(eye(size(pPrd,1)) - gain * bStp) * pPrd;%
        pUpd = (pUpd + pUpd')/2; 
        logLik=  -(0.0*numel(yErr)) * log(2*pi) - 0.5*log(det(f)) - 0.5*((yErr' *  fInv) * yErr); % by the identity |A|=|chol(A)*chol(A)'|= |chol(A)|*|chol(A)'|;
        cond  = (fPsdTest)||(isnan(logLik)); 
    end



%     function [xUpd logLik]= kalmansteady(yStp, aStp, bStp, sigmaSquareStp,...
%             muStp, phiStp, psiSquareStp, xPrevStp, pPrevStp,gain,fInv,fChol)
%         xUpd    =   (muStp + phiStp * xPrevStp) + gain * (yStp - aStp - bStp * (muStp + phiStp * xPrevStp));
%         logLik=  -(0.5*numel(yStp)) *...
%             log(2*pi) - log(prod(diag(fChol))) - 0.5*...
%             (((yStp - aStp - bStp * (muStp + phiStp * xPrevStp))' *  fInv) * (yStp - aStp - bStp * (muStp + phiStp * xPrevStp))); % by the identity |A|=|chol(A)*chol(A)'|= |chol(A)|*|chol(A)'|;
%     end

end 


