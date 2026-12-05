function out = prms2modcointegration(xEst,xFull,trsf,est2full,dim,indicator,mdsp)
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
muSt = [repmat(muSt(1:mdsp.n_stat_lagged_urf,1),mdsp.lags,1); muSt(end-mdsp.oneLag+1:end,1)];
tv      = mdsp.tv;
tv(indicator.tv)    = xFull(dim.indXRw0+1:dim.indTv);
delta   = eye(size(phiSt)) - phiSt;
aSt     = delta*muSt;
[out.mu out.phi out.sig]= transitioneq(aSt,phiSt,sSt,zeros(mdsp.untitVar,1),eye(mdsp.untitVar),...
    sRw,mdsp.statVar,mdsp.untitVar,tv,delta);
alleig = (eig(out.phi));
abseig = abs(alleig);
out.alleig=alleig;
% d = abs(eigs(out.phi));
if any(abseig(1:end-mdsp.untitVar,:)>.999)
    out.penalty = 1;
    return
end


out.penalty = 0;
out.x0 = zeros(mdsp.stateVar,1);
out.x0(indicator.xSt0)       = xFull(dim.indMuSt+1:dim.indXSt0);
out.x0(indicator.xSt0(end)+indicator.xRw0) ...
    = xFull(dim.indXSt0+1:dim.indXRw0);
out.x0(indicator.xSt0)       = xFull(dim.indMuSt+1:dim.indXSt0);

sigMeasFree= xFull(dim.indTv+1:dim.indSigMeasFree);
out.sigMeas = diag([zeros(mdsp.measVarNoError,1); sigMeasFree]);

out.aMeas   = zeros(mdsp.measVar,1);
out.aMeas(indicator.aMeas) = xFull(dim.indSigMeasFree+1:dim.indAMeas);
out.bMeas   = zeros(mdsp.measVar,mdsp.stateVar);
out.bMeas(indicator.bMeas) = xFull(dim.indAMeas+1:dim.indBMeas);
%
% if mdsp.abpower
%     abPower                         = abpower(out.mu,out.phi, mdsp.infl.forHorizon(1) , mdsp.infl.forHorizon(2) , mdsp.infl.forHorizon(3) , mdsp.infl.forHorizon(4) ,mdsp.stateVar);
%     out.aMeas(mdsp.posIp(1),:)  = abPower.(['a',mdsp.infl.power1])(mdsp.posLrIplVar,:);
%     out.aMeas(mdsp.posLrInfl(1),:)  = abPower.(['a',mdsp.infl.power1])(mdsp.posLrInflVar,:);
%     out.aMeas(mdsp.posLrInfl(2),:)  = abPower.(['a',mdsp.infl.power2])(mdsp.posLrInflVar,:);
%     out.aMeas(mdsp.posLrInfl(3),:)  = abPower.(['a',mdsp.infl.power3])(mdsp.posLrInflVar,:);
%     out.aMeas(mdsp.posLrInfl(4),:)  = abPower.(['a',mdsp.infl.power4])(mdsp.posLrInflVar,:);
%     out.aMeas(mdsp.posRr(1),:)      = abPower.aPw1(mdsp.posLrRRlVar);
%     out.aMeas(mdsp.posRr(2),:)      = abPower.(['a',mdsp.infl.power4])(mdsp.posLrRRlVar,:);
%
%     out.bMeas(mdsp.posIp(1),:)  = abPower.(['b',mdsp.infl.power1])(mdsp.posLrIplVar,:);
%     out.bMeas(mdsp.posLrInfl(1),:)  = abPower.(['b',mdsp.infl.power1])(mdsp.posLrInflVar,:);
%     out.bMeas(mdsp.posLrInfl(2),:)  = abPower.(['b',mdsp.infl.power2])(mdsp.posLrInflVar,:);
%     out.bMeas(mdsp.posLrInfl(3),:)  = abPower.(['b',mdsp.infl.power3])(mdsp.posLrInflVar,:);
%     out.bMeas(mdsp.posLrInfl(4),:)  = abPower.(['b',mdsp.infl.power4])(mdsp.posLrInflVar,:);
%     out.bMeas(mdsp.posRr(1),:)      = abPower.bPw1(mdsp.posLrRRlVar,:);
%     out.bMeas(mdsp.posRr(2),:)      = abPower.(['b',mdsp.infl.power4])(mdsp.posLrRRlVar,:);
%
%     for j = 1: mdsp.measFlex
%         out.aMeas(mdsp.posFlex(j),:)    = xFull(dim.indBMeas+j) + out.aMeas(mdsp.posFlex(j),:);
%         out.bMeas(mdsp.posFlex(j),:)    = xFull(dim.indAMeasFlex+j)*out.bMeas(mdsp.posFlex(j),:) ;
%
%     end
%     out.sigMeas(mdsp.n_extra_macro+2,mdsp.n_extra_macro+2) = xFull(dim.indBMeasFlex+1:dim.indSigMeasIp);
% end

out.p0_0  = 0*eye(mdsp.stateVar);
% out.p0_0(:,[mdsp.stationary_rFactors ones(1,mdsp.untitVar)]==0)  = 0;
%
% if mdsp.optim.model ~=2
%     out.p0_0   = solvericcati(out.bMeas(mdsp.measVarNoError+1:end,:),...
%         1000*out.sigMeas(mdsp.measVarNoError+1:end,mdsp.measVarNoError+1:end) * ...
%         out.sigMeas(mdsp.measVarNoError+1:end,mdsp.measVarNoError+1:end)',out.phi,...
%         1000*out.sig * out.sig',out.p0_0,mdsp.riccatiDiff,mdsp.riccatiCount,mdsp);
%     out.p0_0 = out.p0_0/1000;
%     if any(any(abs(out.p0_0)>20))
%         out.penalty = 1;
%         %     disp('long run variance is exploding')
%     end
% end
% out.p0_0  = reshape((eye(mdsp.stateVar^2)...
%     /(eye(mdsp.stateVar^2)-kron(out.phi,out.phi)))*(reshape(out.sig*out.sig',[],1)),mdsp.stateVar,[]);

% out.abPower = abPower;

%% --------------   Extra Functions ---------------------------------- %%%
    function [mu phi psi]= transitioneq(Ao,Bo,So,Au,Bu,Su,ko,ku,tv,delta)
        % This function does the following trasformation
        % Consider the following system
        % Xo(t) = Ao + Bo * (Xo(t-1) - Xu(t-1)) + Xu(t) + So * eo(t)   (1)
        % Xu(t) =  Xu(t-1) + Su * eu(t)  (2)
        
        % Where:
        % "o" stands for observable variable (ko)
        % "u" stands for unobservable variable (ku)
        
        % Xo(t) = Ao + Bo * Xo(t-1) + (I - Bo)*tv*Xu(t-1) + Su * tv * eu(t) + So * eo(t)   (1)
        % Xu(t) =  Xu(t-1) + Su * eu(t)  (2)
        
        % Therefore, we can consider (1) and (2) as the transition equation of our
        % state space from :
        % X(t) = mu + phi * X(t-1) + psi * e(t)
        % With
        % mu = [Ao
        %      Au]
        % phi = [[Bo  (I - Bo)*tv]  0
        %       0   Bu]
        % psi = [So   Su * tv
        %       0   Su]
        % or
        mu  =   [Ao; Au];
        phi =   [Bo  delta*tv; zeros(ku,ko)  Bu];
        psi =   [So   (delta*tv)*Su; zeros(ku,ko)  Su];
        %         psi =   [So   (tv)*Su; zeros(ku,ko)  Su];
    end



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
