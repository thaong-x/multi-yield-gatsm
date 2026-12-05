function out = lnposteriorcointegration(x0,distrInfo,xFull,trsf,est2full,dim,indicator,mdsp,y)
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
jOut.prms = prms2modcointegration(x0,xFull,trsf,est2full,dim,indicator,mdsp);
if  jOut.prms.penalty,  
    %     out      = 10e50; 
    out.lnPriors =  10e50;
    out.lnLik = 10e50;
    return 
end  
if (mdsp.optim.model==1)
    jOut.kalman  = kalmanffw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
        jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
        jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,mdsp);
    eigPhi =jOut.prms.alleig(1:end-mdsp.untitVar,:);
    negeig = real(eigPhi(real(eigPhi)<-.0));
    imageig = imag(eigPhi);
    
    if max(abs(eigPhi))>0.999
        jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik)+ 1*(abs(1/(1-max(abs(eigPhi)))))^4;% (penalty2)/180000;
    else
        jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);% (penalty2)/180000;
    end
    %     if any(jOut.kalman.xUpd(:,end-1)<0)
    %         out.lnPriors =  10e50;
    %         out.lnLik = 10e50;
    %         return
    %     end
    out.lnPriors    =  jOut.lnPriors; 
    out.lnLik       =  jOut.kalman.sumLnLogLik;
%         out.lnLik = out.lnLik + 200*sum(abs(negeig)) + 100*sum(abs(imageig)); %     end
    %     if max(abs(negeig))>.5
    %         out.lnLik = out.lnLik + 10*sum((1./(1+min(negeig))).^4) ; %     end
    %     end
    %     if max(abs(imageig))>.5
    %         out.lnLik = out.lnLik + 10*sum((1./(1-max(abs(imageig)))).^4); %     end
    %     end
%     out.lnLik = out.lnLik + 4*sum((1./(1+negeig)).^2) + 4*sum((1./(1-abs(imageig))).^2); %     end
%     out.lnLik = out.lnLik +  2*sum((1./(1-abs(imageig))).^2); %     end
     
    out.lnPenalty   = 0;  
    out.prms        =   jOut.prms;
    out.x           =   jOut.kalman.xUpd;    
    out.yErr        =   jOut.kalman.yErr; 
    out.xErr           =   jOut.kalman.xErr;           
elseif (mdsp.optim.model==2)
    
    [llk_p] = llkiterfast(y,jOut.prms,mdsp);
    out.lnPriors    =  jOut.lnPriors;
    eigPhi =jOut.prms.alleig(1:end-mdsp.untitVar,:);
    negeig = real(eigPhi(real(eigPhi)<-.0));
    imageig = imag(eigPhi);
    if max(abs(eigPhi))>.999
        out.lnLik       =  -llk_p + 1*abs(1/(1-max(abs(eigPhi)))^4); %+ (sum(abs(imag(eigPhi))))^4;
    else
        out.lnLik       =  -llk_p; %+ (sum(abs(imag(eigPhi))))^4; % + (sum(abs(imag(eigPhi))))^4;
    end
    out.lnLik = out.lnLik + 5*sum((1./(1+negeig)).^2) + 5*sum((1./(1-abs(imageig))).^2); %     end
    out.lnPenalty   = 0;
    out.prms        =   jOut.prms;
    out.x           =   y;
elseif (mdsp.optim.model==0)
    jOut.kalman  = kalmanffw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
        jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
        jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,mdsp);
    jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);
    out    = jOut;
     
else
    jOut.kalman  = kalmanbkw(y,jOut.prms.aMeas,jOut.prms.bMeas,...
        jOut.prms.sigMeas,jOut.prms.mu, jOut.prms.phi,jOut.prms.sig, ...
        jOut.prms.x0, jOut.prms.p0_0,mdsp.optim.model,mdsp);
    jOut.kalman.sumLnLogLik = -sum(jOut.kalman.logLik);
    out    = jOut;
end

    function [llk_p] = llkiterfast(z,mtrx,modSpec)
        [tZ, nZ] = size(z);
        lagindicator = [modSpec.stationary_rFactors';1*ones(modSpec.untitVar,1) ];
        errVar     = ((z(2:end,lagindicator>0)' - (mtrx.mu(lagindicator>0)*ones(1,tZ-1) + (mtrx.phi(lagindicator>0,:))*z(1:end-1,:)')))';
        logDetSig  = log(det(2*pi*mtrx.sig(lagindicator>0,lagindicator>0)*mtrx.sig(lagindicator>0,lagindicator>0)'));
        invSigSq   = (mtrx.sig(lagindicator>0,lagindicator>0)*mtrx.sig(lagindicator>0,lagindicator>0)')\eye(sum(lagindicator));
        llk_p = -sum(diag((.5*errVar*invSigSq*errVar'))+ .5*logDetSig);
    end



end