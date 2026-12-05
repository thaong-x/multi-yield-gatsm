function out = prms2modcointegrationlongrun(xEst,xFull,trsf,est2full,dim,indicator,mdsp)
% clear 
% clc
% load prms2mod
% Prms.Dim. = Dim.
% Indicator = Prms.Full
% Prms.Sigma.Full
% This function generates the reduced form of a linear rational
% expectations model



% Connsider the following system
% Xst(t) = Ast + Bst * Xst(t-1) + Cst * Xrw(t) +  Sst * eSt(t)  (1)
% Xrw(t) = Arw + Brw * Xrw(t-1) + Crw * Xst(t) +  Srw * eRw(t)  (2)

% Where:
% "St" stands for stationary
% "Rw" stands for random walk

% rewrite 1 and 2 as
% Xst(t) - Cst * Xrw(t) = Ast + Bst * Xst(t-1) + Sst * eo(t)
% Xrw(t) - Crw * Xst(t) = Arw + Brw * Xrw(t-1) + Srw * eu(t)

% Therefore, we can consider (1) and (2) as the transition equation of our
% state space from :
% D * X(t) = mu + phi * X(t-1) + psi * e(t)
% With
% mu = [Ast
%      Arw]
% phi = [Bst  0
%       0   Brw]
% D = [I   -Cst
%      -Crw  I]
% psi = [Sst   0
%       0   Srw]
% or
% X(t) = D^(-1) * mu + D^(-1) * phi * X(t-1) + D^(-1) * psi * e(t)
 
sSt     = zeros(mdsp.statVar);
sRw     = zeros(mdsp.untitVar);
phiSt   = zeros(mdsp.statVar);
muSt    = zeros(mdsp.statVar,1);
xFull(est2full)  = xEst; 
xFull(trsf==1)   = exp(xFull(trsf==1))/100;
xFull(trsf==2)   = (-1+2./(1+exp(-xFull(trsf==2))));
xFull(trsf==3)   = exp(xFull(trsf==3))/100;
xFull(trsf==4)   = (xFull(trsf==4))/10000;
% First
sSt(indicator.sSt)      = xFull(1:dim.indSSt);
sRw(indicator.sRw)      = xFull(dim.indSSt+1:dim.indSRw);
phiSt(indicator.phi)    = xFull(dim.indSRw+1:dim.indPhi);
% sSt(4,4)                = sSt(4,4)*.75;
muSt(indicator.muSt)    = xFull(dim.indPhi+1:dim.indMuSt);
% muSt(4)                = 0;
% L = [[0 1;1 0] zeros(2,5); zeros(5,2) eye(5)];
% sSt = chol(L(1:end-1,1:end-1)*sSt*sSt'*L(1:end-1,1:end-1)')';
% phiSt = L(1:end-1,1:end-1)*phiSt*L(1:end-1,1:end-1)';
% muSt  =  L(1:end-1,1:end-1)*muSt;

tv      = mdsp.tv;

% 
%%% to change the ordering of the equations
% tv(2,1) = 1;
% tv(3,1) = 1;  
%%% to change the ordering of the equations

% delta   = [(eye(mdsp.stateStatioratyNoLags)-sum(reshape(phiSt,mdsp.stateStatioratyNoLags,mdsp.stateStatioratyNoLags,[]),3))]; 
delta   = [(eye(mdsp.stateStatioratyNoLags)-sum(reshape(phiSt,mdsp.stateStatioratyNoLags,mdsp.stateStatioratyNoLags,[]),3))]; 

% delta   = [(eye(mdsp.stateStatioratyNoLags)-phiSt(1:mdsp.stateStatioratyNoLags,1:mdsp.stateStatioratyNoLags))]; 
delta   = [delta zeros(mdsp.stateStatioratyNoLags,mdsp.statVar-mdsp.stateStatioratyNoLags);
    zeros(mdsp.statVar-mdsp.stateStatioratyNoLags,mdsp.statVar)]; 
aSt     = delta*muSt;  
cSt     = delta*tv;     
[out.mu out.phi out.sig]= transitioneqliq(aSt,...
    phiSt,cSt,sSt,zeros(mdsp.untitVar,1),...
    eye(mdsp.untitVar),zeros(mdsp.untitVar,mdsp.statVar),sRw,mdsp.statVar,mdsp.untitVar);
% Check for stationarity:
% eigv = sort(abs(eig(out.phi)),'descend');
% out.penalty = any(eigv(mdsp.untitVar+1:end)>.9999999);
% if out.penalty % out.penalty = 1, i.e. the system is instable
%     return        
% end 
out.penalty = 0;
out.x0 = zeros(mdsp.stateVar,1);
out.x0(indicator.xSt0)       = xFull(dim.indMuSt+1:dim.indXSt0);
out.x0(indicator.xSt0(end)+indicator.xRw0) ...
    = xFull(dim.indXSt0+1:dim.indXRw0);
out.x0(indicator.xSt0)       = xFull(dim.indMuSt+1:dim.indXSt0);
switch mdsp.sigmaMeas % Choose the function of the meas errors and how many parameters to estimate
    case 'parabola'
        x = reshape(xFull(dim.indLambda1+1:dim.indSigMeasConstr),3,[]);
        y = [];
        for j = 1:mdsp.rating+1
            n = (1:mdsp.noBonds(j))'/(1+mdsp.noBonds(j));
            jy = x(1,j) + x(1,j) * (1 + x(2,j) *n.*(1 + x(3,j) .* n));
            y = [y;jy];
        end 
        sigMeasConstr = y;
    case 'beta' 
        x = reshape(xFull(dim.indLambda1+1:dim.indSigMeasConstr),3,[]);
        y = [];
        for j = 1:mdsp.rating+1
            n = (1:mdsp.noBonds(j))'/(1+mdsp.noBonds(j));
            jy = x(1,j) + n.^(x(2,j)-1).*(1-n).^(x(3,j)-1);
            y = [y;jy];
        end 
        sigMeasConstr = y;
    case 'single'  
        x = xFull(dim.indLambda1+1:dim.indSigMeasConstr);
        y = [];
        for j = 1:mdsp.rating+1
            jy = ones(mdsp.noBonds(j),1)*x(j);
            y = [y;jy];
        end 
        sigMeasConstr = y;
    case  'full'
        sigMeasConstr = zeros(mdsp.measVarConstr);
        sigMeasConstr(indicator.sigMeasConstr)   = xFull(dim.indXRw0+1:dim.indSigMeasConstr);
    otherwise
end    
sigMeasFree= xFull(dim.indSigMeasConstr+1:dim.indSigMeasFree);
out.sigMeas = diag([zeros(mdsp.measVarNoError,1);sigMeasConstr; sigMeasFree]);
% sigMeasFree = zeros(mdsp.measVarFree);
% sigMeasFree(indicator.sigMeasFree)   = xFull(dim.indSigMeasConstr+1:dim.indSigMeasFree);
% out.sigMeas = diag([diag(sigMeasFree);diag(sigMeasConstr);]);
out.aMeas   = zeros(mdsp.measVar,1);
out.aMeas(indicator.aMeas) = xFull(dim.indSigMeasFree+1:dim.indAMeas);
out.bMeas   = zeros(mdsp.measVar,mdsp.stateVar);
out.bMeas(indicator.bMeas) = xFull(dim.indAMeas+1:dim.indBMeas);
abPower     = abpower(out.mu,out.phi,12,24,60,mdsp.stateVar);


out.aMeas(mdsp.posLrInfl(1),:)  = abPower.aPw1q(mdsp.posLrInflVar);
out.aMeas(mdsp.posLrInfl(2),:)  = abPower.aPw1y(mdsp.posLrInflVar);
out.aMeas(mdsp.posLrInfl(3),:)  = abPower.aPw10y(mdsp.posLrInflVar);
% out.aMeas(mdsp.posLrInfl(4),:)  = abPower.aPw10y(5);
% out.aMeas(mdsp.posLrInfl(5),:)  = abPower.aPw1y(5);
out.aMeas(mdsp.posRr(1),:)  = abPower.aPw1q(mdsp.posLrRRlVar);
% out.aMeas(mdsp.posRr(2),:)  = abPower.aPw1y(6);
 


out.bMeas(mdsp.posLrInfl(1),:)  = abPower.bPw1q(mdsp.posLrInflVar,:);
out.bMeas(mdsp.posLrInfl(2),:)  = abPower.bPw1y(mdsp.posLrInflVar,:);
out.bMeas(mdsp.posLrInfl(3),:)  = abPower.bPw10y(mdsp.posLrInflVar,:);
% out.bMeas(mdsp.posLrInfl(4),:)  = abPower.bPw10y(5,:);
% out.bMeas(mdsp.posLrInfl(5),:)  = abPower.bPw1y(5,:);
out.bMeas(mdsp.posRr(1),:)      = abPower.bPw1q(mdsp.posLrRRlVar,:);
% out.bMeas(mdsp.posRr(2),:)      = abPower.bPw1y(6,:); 

out.aMeas(mdsp.posFlex(1),:)      = xFull(dim.indBMeas+1:dim.indAMeasFlex) * out.aMeas(mdsp.posFlex(1),:);
out.bMeas(mdsp.posFlex(1),:)      = xFull(dim.indAMeasFlex+1:dim.indBMeasFlex)*out.bMeas(mdsp.posFlex(1),:) ;

% out.aMeas(mdsp.posConsens(1),:) = out.aMeas(mdsp.posConsens(1),:) + out.aMeas(mdsp.posConsensYd(1)) + ...
%     out.bMeas(mdsp.posConsensYd(1),:)* abPower.aPw1q;
% out.aMeas(mdsp.posConsens(2),:) = out.aMeas(mdsp.posConsens(2),:) + out.aMeas(mdsp.posConsensYd(1)) + ...
%     out.bMeas(mdsp.posConsensYd(1),:)* abPower.aPw1y;
% out.bMeas(mdsp.posConsens(1),:) = out.bMeas(mdsp.posConsensYd(1),:)*abPower.bPw1q;
% out.bMeas(mdsp.posConsens(2),:) = out.bMeas(mdsp.posConsensYd(1),:)*abPower.bPw1y;

% 
% out.aMeas(mdsp.posConsens(3),:) = out.aMeas(mdsp.posConsens(3),:) + out.aMeas(mdsp.posConsensYd(2)) + ...
%     out.bMeas(mdsp.posConsensYd(2),:)* abPower.aPw1q;
% out.aMeas(mdsp.posConsens(4),:) = out.aMeas(mdsp.posConsens(4),:) + out.aMeas(mdsp.posConsensYd(2)) + ...
%     out.bMeas(mdsp.posConsensYd(2),:)* abPower.aPw1y;
% out.bMeas(mdsp.posConsens(3),:) = out.bMeas(mdsp.posConsensYd(2),:)*abPower.bPw1q;
% out.bMeas(mdsp.posConsens(4),:) = out.bMeas(mdsp.posConsensYd(2),:)*abPower.bPw1y;
  
out.p0_0  = eye(mdsp.stateVar);
out.p0_0([mdsp.stateStatioratyNoLags+1: end-mdsp.untitVar],...
        [mdsp.stateStatioratyNoLags+1: end-mdsp.untitVar]) = 0;
   
% out.p0_0  = reshape((eye(mdsp.stateVar^2)...
%     /(eye(mdsp.stateVar^2)-kron(out.phi,out.phi)))*(reshape(out.sig*out.sig',[],1)),mdsp.stateVar,[]);
out.p0_0   = solvericcati(out.bMeas(mdsp.measVarNoError+1:end,:),... 
    1000*out.sigMeas(mdsp.measVarNoError+1:end,mdsp.measVarNoError+1:end) * ...
    out.sigMeas(mdsp.measVarNoError+1:end,mdsp.measVarNoError+1:end)',out.phi,...
     1000*out.sig * out.sig',out.p0_0,mdsp.riccatiDiff,mdsp.riccatiCount,mdsp);
out.p0_0 = out.p0_0/1000;   
if any(any(abs(out.p0_0)>20))   
    out.penalty = 1;
%     disp('long run variance is exploding')
end
% out.abPower = abPower; 
%% --------------   Extra Functions ---------------------------------- %%%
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
end  
