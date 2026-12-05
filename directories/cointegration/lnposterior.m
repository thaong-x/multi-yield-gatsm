function out = lnposterior(x0,distrInfo,xFull,trsf,est2full,dim,indicator,mdsp,y)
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
jOut.prms = prms2mod(x0,xFull,trsf,est2full,dim,indicator,mdsp);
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
    penalty1 = sum(jOut.prms.tpAMeas.^2+(jOut.prms.tpBMeas*(var(100*jOut.kalman.xUpd)')).^2);
%     penalty2 =1800*(100*sum(min(mean(repmat(jOut.prms.AMeas10y,1,length(jOut.kalman.xUpd)) ...
%         + (jOut.prms.BMeas10y*jOut.kalman.xUpd'),2),0)))^2;
    penalty2 = 0; %;1800*(100*sum(min(mean(repmat(jOut.prms.AMeas10y,1,length(jOut.kalman.xUpd)) ...
%         + (jOut.prms.BMeas10y*jOut.kalman.xUpd'),2),0)))^2;
%     penalty2/180000
    jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);%+ jOut.prms.lnPenalty+penalty1/100;% (penalty2)/180000;
    
    out.lnPriors    =  jOut.lnPriors;
    out.lnLik       =  jOut.kalman.sumLnLogLik;
    out.lnPenalty   = jOut.prms.lnPenalty;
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