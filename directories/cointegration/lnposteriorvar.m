function out = lnposteriorvar(x0,distrInfo,xFull,trsf,est2full,dim,indicator,mdsp,y)
%% ---------------------- DESCRIPTION --------------------------------------
% load y
% mdsp.optim.model=2
% x0 = candidate point

% Get the log of the priors
[jOut.lnPriors flag] = priorspdf(x0,distrInfo);
if (flag)
    %     out      = 10e50;
    out.lnPriors =  10e50;
    out.lnLik = 10e50;
    return 
end
jOut.prms = prms2modvar(x0,xFull,trsf,est2full,dim,indicator,mdsp);
if  jOut.prms.penalty, 
    %     out      = 10e50;
    out.lnPriors =  10e50;
    out.lnLik = 10e50;
    return 
end

    
    [llk_p] = llkiterfast(y,jOut.prms,mdsp);
    out.lnPriors    =  jOut.lnPriors;
    eigPhi =jOut.prms.alleig;
        negeig = real(eigPhi(real(eigPhi)<-.0));
        imageig = imag(eigPhi);
    if max(abs(eigPhi))>.999 
        out.lnLik       =  -llk_p + 1*abs(1/(1-max(abs(eigPhi)))^4); %+ (sum(abs(imag(eigPhi))))^4;
    else
        out.lnLik       =  -llk_p; %+ (sum(abs(imag(eigPhi))))^4; % + (sum(abs(imag(eigPhi))))^4;
    end
       out.lnLik = out.lnLik + 4*sum((1./(1+negeig)).^2) + 4*sum((1./(1-abs(imageig))).^2); %     end
    out.lnPenalty   = 0;
    out.prms        =   jOut.prms;  
    out.x           =   y;

    function [llk_p] = llkiterfast(z,mtrx,modSpec) 
        [tZ, nZ] = size(z); 
        lagindicator = [modSpec.stationary_rFactors'];
        errVar     = ((z(2:end,lagindicator>0)' - (mtrx.mu(lagindicator>0)*ones(1,tZ-1) + (mtrx.phi(lagindicator>0,:))*z(1:end-1,:)')))';
        logDetSig  = log(det(2*pi*mtrx.sig(lagindicator>0,lagindicator>0)*mtrx.sig(lagindicator>0,lagindicator>0)'));
        invSigSq   = (mtrx.sig(lagindicator>0,lagindicator>0)*mtrx.sig(lagindicator>0,lagindicator>0)')\eye(sum(lagindicator));
        llk_p = -sum(diag((.5*errVar*invSigSq*errVar'))+ .5*logDetSig);
    end



end