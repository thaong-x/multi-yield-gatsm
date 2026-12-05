function Out = nostructmodrp(XEst,XFull,Est2Full,Dim,Indicator,Mdsp,DataMacro)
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

Sst = zeros(Mdsp.ObsVar+Mdsp.StatVar);
Srw = zeros(Mdsp.UntitVar); 
Bst = zeros(Mdsp.ObsVar+Mdsp.StatVar);
Cst = zeros(Mdsp.StatVar,1);

Out.X0 = zeros((Mdsp.ObsVar + Mdsp.LatVar),1);

XFull(Est2Full) = XEst;
% First 
Sst(Indicator.Sst) = XFull(1:Dim.IndSst); 
Srw(Indicator.Srw) = XFull(Dim.IndSst+1:Dim.IndSrw);
Bst(Indicator.Bst) = XFull(Dim.IndSrw+1:Dim.IndBst);
Cst(Indicator.Cst) = XFull(Dim.IndBst+1:Dim.IndCst);
Tv      = zeros(Mdsp.ObsVar+Mdsp.StatVar,Mdsp.UntitVar);
Tv(1,1) = 1; 
Tv(3,1) = 1;
Tv(3,2) = 1;
Delta = (eye(size(Bst,1))-Bst); 
Ast = Delta*[zeros(Mdsp.ObsVar,1);Cst]; 
Cst = Delta*Tv;
[Out.C Out.Phi Out.Sig]= transitioneqliq(Ast,...
    Bst,Cst,Sst,zeros(Mdsp.UntitVar,1),...
    eye(Mdsp.UntitVar),zeros(Mdsp.UntitVar,size(Bst,1)),Srw,size(Bst,1),Mdsp.UntitVar);
% Out.Sig(6,6)=0.016;
% Out.Sig(6,1)=0.0;
% Out.Phi(6,1:5) =0;
% Out.Phi(6,7:end) =0;
% Out.Phi(6,1:5) =0;
% Out.Phi(6,7:end) =0;

% Out.Phi = [0.757640607198886,0.00160395016345101,0.0688021275072202,-0.0377727779600709,0.278833781507493,0,0.173557265293894,-0.0688021275072202;-0.00899125635358523,0.921826377965333,-0.0620875531566737,-0.168833396870195,-0.0530192084770976,0,0.0710788095102589,0.0620875531566737;0.104207764959140,0.0936987539593977,0.989236762959409,-0.402608564367614,0.495676260205963,0,-0.0934445279185490,0.0107632370405910;0.0745154857170908,0.0246765493727434,0.177109721912426,0.254465860450934,0.0583674932615513,0,-0.251625207629517,-0.177109721912426;0.0291347638646554,-0.0491752631799176,-0.0429550225688212,0.104126296186779,0.435019694295496,0,0.0138202587041658,0.0429550225688212;0.122629400631499,0.0153764748656767,-0.0573578109235151,-0.0927219096331733,-0.0166475370194195,0.918462778358969,-0.0652715897079839,0.0573578109235151;0,0,0,0,0,0,1,0;0,0,0,0,0,0,0,1;];
% Out.Sig = [0.0114027636027976,0,0,0,0,0,0.000352757069764140,-6.16206682683981e-05;-0.000918353552945166,0.00729189665561154,0,0,0,0,0.000144468469946816,5.56069507627134e-05;0.00226620922845131,0.00117284550900552,0.0141370895108562,0,0,0,-0.000189927041073287,9.63978707057849e-06;0.00142642358876625,-0.000778850636889529,0.00589874564106215,0.00527699973905059,0,0,-0.000511431029821052,-0.000158623284140865;-8.07734346517275e-05,-0.000397259651934265,-0.00300571890159814,-0.00254370797666556,0.00499884841344670,0,2.80898293459997e-05,3.84714440101742e-05;-0.00816799987376486,-0.00188460583904676,0.0137085468623686,-0.00921754156628028,0.000818439516229535,0.0260058419644576,-0.000132665231186065,5.13708916798905e-05;0,0,0,0,0,0,0.00203251110903826,0;0,0,0,0,0,0,0,0.000895621552719159;];
eigv = sort(eig(Out.Phi),'descend');
Out.Penalty = any((abs(eigv(Mdsp.UntitVar+1:end)))>=.99);
if Out.Penalty
    return
end
% Uncomment that part if you want to rule out the price puzzle
% varAnalisys  = histdec([],Out.Phi,Out.Sig,[],...
%     zeros(12,1),zeros(12,8),[],3,100,[0,1,0]);
% varAnalisys.xImpResp  = permute(varAnalisys.xImpResp, [3 2 1]);
% varAnalisys.xImpResp  = permute(varAnalisys.xImpResp(:,3,:),[1,3,2]);
% Out.Penalty = any(varAnalisys.xImpResp(:,1)>0);
% if Out.Penalty
%     return
% end 
% Out.X0(1:Mdsp.ObsVar)           = DataMacro(1,:)';
Out.X0(1:Mdsp.ObsVar)         = [DataMacro(1,1:end)'];
Out.X0(Mdsp.ObsVar+1:end)         = [XFull(Dim.IndCst+1:Dim.IndXrw0)];
Out.Lambda0                     = zeros(Mdsp.ObsVar + Mdsp.LatVar,1);
Out.Lambda0(Indicator.Lambda0)  = XFull(Dim.IndXrw0+1:Dim.IndLambda0); 
Out.Lambda1                     = zeros(Mdsp.ObsVar + Mdsp.LatVar);
Out.Lambda1(Indicator.Lambda1)  = XFull(Dim.IndLambda0+1:Dim.IndLambda1);
% SigTv   = eye(2);  
% D1 = eye(Mdsp.ObsVar+Mdsp.StatVar+ Mdsp.UntitVar) - [zeros(Mdsp.ObsVar+Mdsp.StatVar+ Mdsp.UntitVar,Mdsp.ObsVar+Mdsp.StatVar) [Tv;SigTv]] ;
% Out.Lambda1   =  Out.Lambda1  * D1;
Out.SigMeas = zeros(Mdsp.measVar);
jX                      = zeros(Mdsp.measVar);
jX(Indicator.SigMeas)   = XFull(Dim.IndLambda1+1:Dim.IndSigMeas);
Out.SigMeas(Mdsp.ObsVar +1:end,Mdsp.ObsVar +1:end) = jX;
Out.AMeas = zeros(2,1); 
Out.AMeas(:,1) = XFull(Dim.IndSigMeas+1:Dim.IndAMeas);
Out.BMeas = XFull(Dim.IndAMeas+1:Dim.IndBMeas);
Out.CEq    = (Out.C  -  Out.Sig * Out.Lambda0);
Out.PhiEq   = (Out.Phi -  Out.Sig * Out.Lambda1); 
if (Mdsp.StatRiskNeutr)
    eigv = sort(eig(Out.PhiEq(1:end-2,1:end-2)),'descend');
%     Out.Penalty = any((abs(eigv))>=.99);
    if Out.Penalty
        return
    end 
end

% stdMat = repmat(sqrt(diag(Out.Sig*Out.Sig')'),size(Out.Sig,1),1);
% stdMat = stdMat .* stdMat';
% Out.SigCorr = (Out.Sig*Out.Sig') ./ stdMat; 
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
        invD    =   inv(D);
        mu  =   invD *  [Ao; Au];
        phi =   invD *  [Bo  zeros(ko,ku); zeros(ku,ko)  Bu];
        psi =   invD *  [So  zeros(ko,ku); zeros(ku,ko)  Su];
    end
end
