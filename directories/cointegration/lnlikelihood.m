function Out = lnlikelihood(X0,Model,DistrInfo,LnPriors,Subset,LwBd,UpBd,XFull,Est2Full,Dim,PrmsFull,PrmsFixed,Mdsp,Y,Macro,Indexes)
% ---------------------- DESCRIPTION --------------------------------------
% This function computes the loglikelihood of the model. It is used as an
% input for the optimization routines
% ---------------------- Inputs  ------------------------------------------
% X0        : This is the cadidate parameter vector
% LwBd
% UpBd
% Prms
% Mdsp
% Y 
% Macro
% Indexes
% ---------------------- Output  ------------------------------------------

% Get the parameters vectors and matrixes.
if ~isempty(Model)
    Mdsp.Optim.Model = Model;
end
jOut.LnPriors    = 0;
if ~isempty(LnPriors)
    [jOut.LnPriors Flag] = priorspdf(X0,LnPriors, DistrInfo);
    if (Flag)
        Out.LnLik       = Inf;
        Out.LnPriors    = sum(jOut.LnPriors);
        return
    end
end   
jOut.Prms = nostructmodrp(X0,XFull,Est2Full,Dim,PrmsFull,Mdsp,Macro);
if  jOut.Prms.Penalty,  
    Out.LnLik       = Inf;
    Out.LnPriors    = sum(jOut.LnPriors);
    return
end  
[RSig CSig] = size(jOut.Prms.Sig);
% Compute the factor loadings (A and B) and the a's and b's
% relative to the

%% Uncomment this below when you want to check resutls
% loadings = ab(jOut.Prms.C,jOut.Prms.Phi,jOut.Prms.Sig,jOut.Prms.Lambda1,jOut.Prms.Lambda0,PrmsFixed.Delta0,PrmsFixed.Delta1,1.5*max(Mdsp.Maturities),RSig);
%% Uncomment this above when you want to check resutls

loadings = ab(jOut.Prms.C,jOut.Prms.Phi,jOut.Prms.Sig,jOut.Prms.Lambda1,jOut.Prms.Lambda0,PrmsFixed.Delta0,PrmsFixed.Delta1,max(Mdsp.Maturities),RSig);

if any(loadings.BLoad(:,6)<0)    
    Out.LnLik       = Inf;
    Out.LnPriors    = sum(jOut.LnPriors);
    disp('the factor is inverted')
    return
end 

jOut.APrem   = loadings.APrem(Mdsp.MaturitiesEr1q);
jOut.BPrem   = loadings.BPrem(Mdsp.MaturitiesEr1q,:);

%% Uncomment this below when you want to check the results: 
% 
% jOut.APrem6m = loadings.APrem6m(Mdsp.MaturitiesEr6m);
% jOut.BPrem6m = loadings.BPrem6m(Mdsp.MaturitiesEr6m,:);
% jOut.APrem1y = loadings.APrem1y(Mdsp.MaturitiesEr1y);
% jOut.BPrem1y = loadings.BPrem1y(Mdsp.MaturitiesEr1y,:); 
% jOut.APremFull  = loadings.APremFull([2 3 4 8 12 16 20 32 36 40 44 48 52 56 60],[2 3 5 9 13 17 21 25 29]);
% jOut.BPremFull  = loadings.BPremFull([2 3 4 8 12 16 20 32 36 40 44 48 52 56 60],:,[2 3 5 9 13 17 21 25 29]);
% % loadings.BPremFull = [Bond Maturity, State Variables, Holding period-1]
% 
% jOut.APremFull1  = loadings.APremFull([2 3 4 8 12 16 20 24 28 32 36 40 44 48 52 56 60],[2 3 5 9 13 17 21 25 29]);
% jOut.BPremFull1  = loadings.BPremFull([2 3 4 8 12 16 20 24 28 32 36 40 44 48 52 56 60],:,[2 3 5 9 13 17 21 25 29]);
% % jOut.APrem2y = loadings.APrem2y(Mdsp.MaturitiesEr2y); 
% % jOut.BPrem2y = loadings.BPrem2y(Mdsp.MaturitiesEr2y,:); 
% % jOut.APrem6mDiff  = loadings.APrem6mDiff(Mdsp.MaturitiesEr6m);
% % jOut.BPrem6mDiff  = loadings.BPrem6mDiff(Mdsp.MaturitiesEr6m,:);
% jOut.ALoadPremDec   = loadings.APremDec;
% jOut.BLoadPremDec   = loadings.BPremDec;
 %% Uncomment this above when you want to check the results 

jOut.ALoad   = loadings.ALoad(1:max(Mdsp.Maturities));
jOut.BLoad   = loadings.BLoad(1:max(Mdsp.Maturities),:);
jOut.A       = jOut.ALoad(Mdsp.Maturities);
jOut.A       = [zeros(Mdsp.ObsVar,1); jOut.Prms.AMeas(1); jOut.A];
jOut.B       = jOut.BLoad(Mdsp.Maturities,:);
jOut.B       = [eye(Mdsp.ObsVar) zeros(Mdsp.ObsVar, RSig-Mdsp.ObsVar);...
    [0 0 0 0 0 0 0 jOut.Prms.BMeas(1)];jOut.B]; 
if any(isnan(loadings.ALoad))||any(any(isnan(loadings.BLoad)))||any(abs(loadings.ALoad>10e+5))||any((abs(any(loadings.BLoad)))>10e+5),
    Out.LnLik       = Inf;
    Out.LnPriors    = sum(jOut.LnPriors);
    return  
end 
ABPower = abpower(jOut.Prms.C,jOut.Prms.Phi,4,40, RSig);
jOut.A   = [jOut.A; ABPower.A1Y(1);   ABPower.A10Y(1)];
jOut.B   = [jOut.B; ABPower.B1Y(1,:); ABPower.B10Y(1,:)];
jOut.A   = [jOut.A; PrmsFixed.AMeas(1) ; jOut.Prms.AMeas(2); PrmsFixed.AMeas(2)];
jOut.B   = [jOut.B; PrmsFixed.BMeas(1,:); PrmsFixed.BMeas(1,:); PrmsFixed.BMeas(2,:);];

if any(isnan(jOut.A))||any(any(isnan(jOut.B)))||any(abs(jOut.A >10e+5))||any((abs(any(jOut.B)))>10e+5),
    Out.LnLik       = Inf;
    Out.LnPriors    = sum(jOut.LnPriors);
    return 
end
try 
    jOut.Prms.p0_0;
catch
    % Solve the riccati equations
    jOut.Prms.p0_0   = solvericcati(jOut.B, jOut.Prms.SigMeas * jOut.Prms.SigMeas',...
        jOut.Prms.Phi, jOut.Prms.Sig * jOut.Prms.Sig',eye(RSig),Mdsp.Riccati.Diff,...
        Mdsp.Riccati.Count);
end
if isinf(jOut.Prms.p0_0)
    Out.LnLik       = Inf;
    Out.LnPriors    = sum(jOut.LnPriors);
    % --- Discart this proposed parameter vector ----
    return
else   
    % ---  compute the lnlikelihood -----------------
    jOut.Kalman  = kalmanffw(Y,jOut.A,jOut.B,jOut.Prms.SigMeas,... 
        jOut.Prms.C, jOut.Prms.Phi, jOut.Prms.Sig, jOut.Prms.X0, ...
        jOut.Prms.p0_0,jOut.APrem,jOut.BPrem,Mdsp.Optim.Model,Indexes,[]);
    jOut.Kalman.SumLnLogLik = -sum(jOut.Kalman.LogLik);
    if (Mdsp.Optim.Model)
        Out.LnLik    = jOut.Kalman.SumLnLogLik;
        Out.LnPriors = sum(jOut.LnPriors);
    else
        [jOut.LnPriors Flag] = priorspdf(X0,LnPriors, DistrInfo);
        jOut.Kalman.SumLnLogLik = -sum(jOut.Kalman.LogLik)+sum(jOut.LnPriors);
        Out     = jOut;
        Out.Y   = Y;
    end
end
end