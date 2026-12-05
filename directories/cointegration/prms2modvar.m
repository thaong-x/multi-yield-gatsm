function out = prms2modvar(xEst,xFull,trsf,est2full,dim,indicator,mdsp)

sSt     = zeros(mdsp.statVar);
phiSt   = zeros(mdsp.statVar);
muSt    = zeros(mdsp.statVar,1);
xFull(est2full)  = xEst; 
xFull(trsf==1)   = exp(xFull(trsf==1))/100;
xFull(trsf==2)   = (-1+2./(1+exp(-xFull(trsf==2))));
xFull(trsf==3)   = exp(xFull(trsf==3))/100;
xFull(trsf==4)   = (xFull(trsf==4))/10000;
% First
sSt(indicator.sSt)      = xFull(1:dim.indSSt);
phiSt(indicator.phi)    = xFull(dim.indSSt+1:dim.indPhi);
% sSt(4,4)                = sSt(4,4)*.75;
muSt(indicator.muSt)    = xFull(dim.indPhi+1:dim.indMuSt);
muSt = [repmat(muSt(1:mdsp.n_stat_lagged_urf,1),mdsp.lags,1); muSt(end-mdsp.oneLag+1:end,1)];
out.mu=muSt; 
out.phi = phiSt; 
out.sig = sSt; 
alleig = (eig(out.phi));
abseig = abs(alleig); 
out.alleig=alleig;    
% d = abs(eigs(out.phi));  
out.penalty = 0;

 if any(abseig(1:end-mdsp.untitVar,:)>.999) 
         out.penalty = 1;
    return 
 end  
out.x0 = zeros(mdsp.stateVar,1);
out.x0(indicator.xSt0)       = xFull(dim.indMuSt+1:dim.indXSt0);
end  
