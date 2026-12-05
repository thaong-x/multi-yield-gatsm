function out = lnposteriorcointegrationboot(x0,distrInfo,xFull,trsf,est2full,dim,indicator,mdsp,y)
%% ---------------------- DESCRIPTION --------------------------------------
% load y
% mdsp.optim.model=2
% x0 = candidate point

% Get the log of the priors
[jOut.lnPriors, flag] = priorspdf(x0,distrInfo);
if (flag)
    out.lnPriors =  10e50;
    out.lnLik = 10e50;
    return
end
jOut.prms = prms2modcointegration(x0,xFull,trsf,est2full,dim,indicator,mdsp);
if  jOut.prms.penalty
    out.lnPriors =  10e50;
    out.lnLik = 10e50;
    return
end
out  = kalmanffwboot(y,jOut.prms.aMeas,jOut.prms.bMeas,...
    jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
    jOut.prms.x0, jOut.prms.p0_0,mdsp);
end