function out = lnposteriorsa(x0,distrInfo,xFull,trsf,est2full,dim,indicator,mdsp,y)
%% ---------------------- DESCRIPTION --------------------------------------

% x0 = candidate point

% Get the log of the priors
[jOut.lnPriors flag] = priorspdf(x0,distrInfo);
if (flag)
        out      = 10e50; 
%     out.lnPriors =  10e50;
%     out.lnLik = 10e50;
    return
end 
jOut.prms = prms2mod(x0,xFull,trsf,est2full,dim,indicator,mdsp);
if  jOut.prms.penalty,
        out      = 10e50; 
%     out.lnPriors =  10e50;
%     out.lnLik = 10e50;
    return 
end 
jOut.kalman  = kalmanffw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
    jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
    jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,[]);
jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);
% mdsp.optim.model = 0
if (mdsp.optim.model==1)
%     out    = (jOut.kalman.sumLnLogLik + jOut.lnPriors);
    out =  jOut.lnPriors + jOut.kalman.sumLnLogLik;
else
    out    = jOut;
end 

end