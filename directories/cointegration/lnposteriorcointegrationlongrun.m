function out = lnposteriorcointegrationlongrun(x0,distrInfo,xFull,trsf,est2full,dim,indicator,mdsp,y)
%% ---------------------- DESCRIPTION --------------------------------------

% x0 = candidate point 

% Get the log of the priors
[jOut.lnPriors flag] = priorspdf(x0,distrInfo);
if (flag)
    %     out      = 10e50;
    out.lnPriors =  10e50;
    out.lnLik = 10e50; 
    return
end    
jOut.prms = prms2modcointegrationlongrun(x0,xFull,trsf,est2full,dim,indicator,mdsp);
if  jOut.prms.penalty,   
    %     out      = 10e50; 
    out.lnPriors =  10e50;  
    out.lnLik = 10e50;
    return  
end  
% mdsp.optim.model = 0 
if (mdsp.optim.model==1)
    %     out    = (jOut.kalman.sumLnLogLik + jOut.lnPriors); 
    jOut.kalman  = kalmanffw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
        jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
        jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,[]);
    jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik)+ 0*1/(1-max(abs(eig(jOut.prms.phi(1:end-2,1:end-2)))))^2;% (penalty2)/180000;
    out.lnPriors    =  jOut.lnPriors;
    out.lnLik       =  jOut.kalman.sumLnLogLik;
    out.lnPenalty   = 0;
    out.prms        =   jOut.prms;
    out.x           =   jOut.kalman.xUpd;
elseif (mdsp.optim.model==0)
    jOut.kalman  = kalmanffw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
        jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
        jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,[]);
    jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);
    out    = jOut;
    
else 
    jOut.kalman  = kalmanbkw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
        jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
        jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,[]);
    jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);
    out    = jOut;
end

end