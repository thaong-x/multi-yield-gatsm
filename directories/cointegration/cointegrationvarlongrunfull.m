function out = cointegrationvarlongrunfull(y,y_1,jOut,jOut1,opt_model)
% clear
% clc
% load cointegration3lags
% opt_model.nlunsp = 3;
% load y
% lag = 3;
%% ----- ---------------- Description --------------------------------- %%
% Add description
% Name
% m = mai
% p = parabola function fot the measurement errors
% s = first SA then TA
% n = normal draw for the TA
% s = strict priors for the TA
% opt_model.measObs = 9;
% opt_model.sa_first_vecm = 100000;
% opt_model.fminunc_first_vecm = 200000;
% opt_model.fminsearch_first_vecm =100000;
modSpec.mu_lr = inv(eye(size(jOut.prms.phi,1) - opt_model.nst)- ...
    jOut.prms.phi(1:end-opt_model.nst,1:end-opt_model.nst))*jOut.prms.mu(1:end-opt_model.nst,:);
modSpec.mu =jOut.prms.mu(1:end-opt_model.nst,:);
modSpec.phi = jOut.prms.phi(1:end-opt_model.nst,1:end-opt_model.nst);
modSpec.sig = jOut.prms.sig(1:end-opt_model.nst,1:end-opt_model.nst);
modSpec.sigStTrends = diag(jOut.prms.sig(end-1:end,end-1:end));
modSpec.xStTrends0 = jOut.prms.x0(end-opt_model.nst+1:end);
modSpec.xStationary0 = jOut.prms.x0(1:end-opt_model.nst,1);
modSpec.varb = jOut.penalty.varb;
modSpec.lambda = jOut.penalty.lambda;
modSpec.lambda1 = jOut.penalty.lambda1;
modSpec.xsi  = jOut.penalty.xsi;
modSpec.betarr= jOut.prms.betarr;


modSpec.priorb = jOut.penalty.priorb;
modSpec.tv = opt_model.tv_full;
modSpec.n_extra_macro =opt_model.n_extra_macro;
%% ------------------- Model specifications -------------------------- %%
modSpec.n_stat_lagged_urf = opt_model.nurf  - opt_model.nst;
modSpec.n_stat_f = opt_model.nurf  - opt_model.nst+opt_model.nsrf;
modSpec.n_stat_urf      = opt_model.nurf+opt_model.nsrf;     % total number of measured variables with error (exluding the yields)
modSpec.nurf= opt_model.nurf;
modSpec.lags            = opt_model.nlunsp;
modSpec.oneLag          = opt_model.nsrf;
modSpec.statStationaryNoLags      = opt_model.nsrf+opt_model.nurf- opt_model.nst;        % total number of measured variables with error (exluding the yields)
modSpec.optim.model     = 1; %
% modSpec.measVarNoError  = modSpec.nurf*modSpec.lags+opt_model.nsrf;        % total number of measured variables without error
modSpec.measVarNoError  = modSpec.n_stat_lagged_urf+opt_model.nsrf;        % total number of measured variables without error
modSpec.measVarFree     = opt_model.measObs;        % total number of measured variables with error (exluding the yields)
modSpec.measVar         = modSpec.measVarFree+modSpec.measVarNoError;       % total number of measured variables
modSpec.stateVar        = (modSpec.nurf-opt_model.nst)*modSpec.lags +opt_model.nsrf + opt_model.nst;        % total number of state variables
modSpec.untitVar        = opt_model.nst;        % total number of latent variables with unit root
modSpec.statVar         = modSpec.stateVar - modSpec.untitVar;    % total number of stationary latent variables
modSpec.rating          = 0;        % number of corporate rating classes
modSpec.measFlex        = 3;
modSpec.abpower         = 1;

modSpec.meas_indicator =  opt_model.meas_macro;

modSpec.infl.power1         = opt_model.infl.power1;
modSpec.infl.power2         = opt_model.infl.power2;
modSpec.infl.power3         = opt_model.infl.power3;
modSpec.infl.power4         = opt_model.infl.power4;
modSpec.infl.forHorizon     = opt_model.infl.forHorizon;

modSpec.tv = opt_model.tv_full;
modSpec.tv_estimate = opt_model.tv_full_estimate;
modSpec.sigmaMeas     = 'full'; % 'parabola','full','beta' ('single' (?))
% Set the units conversion
modSpec.riccatiDiff     = 1e-4;
modSpec.riccatiCount    = 100;
modSpec.stationary_rFactors    = opt_model.stationary_rFactors;
modSpec.block_order    = 'none';
indicator   = repmat([1;0;0],size(y(:,8),1)/3,1);



nnreal1     = NaN(size(y(:,8),1),1);
% nnreal2     = NaN(size(y(:,12),1),1);
nninfl11    = NaN(size(y(:,8),1),1);
% nninfl12    = NaN(size(y(:,12),1),1);
nninfl21    = NaN(size(y(:,8),1),1);
nninfl31    = NaN(size(y(:,8),1),1);
nnreal2    = NaN(size(y(:,8),1),1);
% nninfl22    = NaN(size(y(:,12),1),1);

nnreal1(indicator>0,:)   = y(indicator>0,8);
% nnreal2(indicator==0,:)  = y(indicator==0,12);
nninfl11(indicator>0,:)  = y(indicator>0,4);
% nninfl12(indicator==0,:) = y(indicator==0,7);
nninfl21(indicator>0,:)  = y(indicator>0,5);
nninfl31(indicator>0,:)  = y(indicator>0,10);
nnreal2(indicator>0,:)  = y(indicator>0,11);
% nninfl22(indicator==0,:) = y(indicator==0,8);
yyy = NaN*y(modSpec.lags:end,2);
yyy(end-24:end-21,1) = y(end-24:end-21,2);
jOut.x(end-24:end-21,2+modSpec.n_extra_macro) = NaN;

y = [jOut.x(:,modSpec.stationary_rFactors>0) yyy y(modSpec.lags:end,9) nninfl31(modSpec.lags:end,:)  nnreal2(modSpec.lags:end,:) y(modSpec.lags:end,6) nninfl11(modSpec.lags:end,:)  nninfl21(modSpec.lags:end,:)  y(modSpec.lags:end,7) nnreal1(modSpec.lags:end,:)];

modSpec.posLrInflVar     = 1+modSpec.n_extra_macro;
modSpec.posLrIplVar      = 2+modSpec.n_extra_macro;
modSpec.posLrRRlVar      = 3+modSpec.n_extra_macro;
modSpec.posLrInfl(1)     = size(y,2)-4;       % Pos the 1 Year CE Inflation
modSpec.posLrInfl(2)     = size(y,2)-3;       % Pos the 2 Year Long Run Inflation
modSpec.posLrInfl(3)     = size(y,2)-2;       % Pos the 5 Year Long Run Inflation
modSpec.posRr(1)         = size(y,2)-1;       % Pos the 1 Year real rate
modSpec.posFlex(1)       = size(y,2)-4;       % Pos the 1 Year CE Inflation
modSpec.posFlex(2)       = size(y,2)-6;       % Pos the 1 Year CE Inflation
modSpec.posFlex(3)       = size(y,2)-5;       % Pos the 1 Year CE Inflation
modSpec.posRr(2)         = size(y,2)-5;       % Pos the 1 Year real rate
modSpec.posLrInfl(4)     = size(y,2)-6;       % Pos the 5-10 CE Inflation
modSpec.posIp(1)         = size(y,2)-7;       % Pos the 1 Year IP
% par = setpriorsState(modSpec);

modSpec0=modSpec;
parVar = setpriorsVar(modSpec0);
par0 = setpriorsStateProfile(modSpec0);
modSpec0.est(1:12)=1;
modSpec0.est(11)=0;
modSpec0.est(5)=0;
mainPar = jSetpriorsState(modSpec0);
modSpec0.est = 0*modSpec0.est;
% par.vec.est(end-17:end,1) = jOut1.parVec.vec.est(end-17:end,1);
% par.vec.est(end-17:end,1) = jOut1.parVec.vec.est(end-17:end,1);
% par =setpriorsStateConstr(modSpec);
%% Simulation
par = par0 ;
job  = 1;
clear jOut1 jOut

jjMax = 4;
jjXOpt  = par.vec.est;
jjVarXOpt= parVar.vec.est;
for jj =  1:jjMax
    for jjPar = [7 4 2 6 3 1 8]
        modSpec0.est(jjPar) = 1;
        jPar = jSetpriorsState(modSpec0);
        jPar.vec.full = mainPar.vec.full;
        jPar.vec.est = jPar.vec.full(ismember(1:size(jPar.vec.full,1), jPar.vec.est2full)==1,:);
        
        jjXOpt = jPar.vec.est;
%         [jjXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,jPar.vec.bayes, jPar.vec.full, ...
%             jPar.vec.trsf, jPar.vec.est2full, jPar.dim, jPar.full,modSpec0,y,...
%             jPar.vec.lwBd,jPar.vec.upBd),...
%             jjXOpt,optimset(...
%             'Display','iter','FinDiffType','central',...
%             'MaxFunEvals', min(max(1*20*opt_model.nlunsp*numel(jjXOpt),1000),20000),...
%             'MaxIter', 10*opt_model.nlunsp*numel(jjXOpt),...
%             'TolFun', 1.0000e-06,...
%             'TolX', 1.0000e-06));
        
        [jjXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,jPar.vec.bayes, jPar.vec.full, ...
            jPar.vec.trsf, jPar.vec.est2full, jPar.dim, jPar.full,modSpec0,y,...
            jPar.vec.lwBd,jPar.vec.upBd),...
            jjXOpt,optimset(...
            'Display','iter','FinDiffType','central',...
            'MaxFunEvals', min(max(50*opt_model.nlunsp*numel(jjXOpt),2000),20000),...
            'MaxIter', 25*opt_model.nlunsp*numel(jjXOpt),...
            'TolFun', 1.0000e-06,...
            'TolX', 1.0000e-06));
        
        
        mainPar.vec.full(ismember(1:size(mainPar.vec.full,1), jPar.vec.est2full)==1,:)=jjXOpt;
        mainPar.vec.est = mainPar.vec.full(ismember(1:size(mainPar.vec.full,1), mainPar.vec.est2full)==1,:);
        modSpec0.est = 0*modSpec0.est;
    end
    modSpec0.est([7 4 2 6 1 8]) = 1;
    jPar = jSetpriorsState(modSpec0);
    jPar.vec.full = mainPar.vec.full;
    jPar.vec.est = jPar.vec.full(ismember(1:size(jPar.vec.full,1), jPar.vec.est2full)==1,:);
    
    jjXOpt = jPar.vec.est;
    [jjXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,jPar.vec.bayes, jPar.vec.full, ...
        jPar.vec.trsf, jPar.vec.est2full, jPar.dim, jPar.full,modSpec0,y,...
        jPar.vec.lwBd,jPar.vec.upBd),...
        jjXOpt,optimset(...
        'Display','iter','FinDiffType','central',...
        'MaxFunEvals', min(max(50*opt_model.nlunsp*numel(jjXOpt),5000),20000),...
        'MaxIter', 25*opt_model.nlunsp*numel(jjXOpt),...
        'TolFun', 1.0000e-06,...
        'TolX', 1.0000e-06));
    mainPar.vec.full(ismember(1:size(mainPar.vec.full,1), jPar.vec.est2full)==1,:)=jjXOpt;
    mainPar.vec.est = mainPar.vec.full(ismember(1:size(mainPar.vec.full,1), mainPar.vec.est2full)==1,:);
    modSpec0.est = 0*modSpec0.est;
    
    modSpec0.est([7 4 3 2 6 1 8]) = 1;
    jPar = jSetpriorsState(modSpec0);
    jPar.vec.full = mainPar.vec.full;
    jPar.vec.est = jPar.vec.full(ismember(1:size(jPar.vec.full,1), jPar.vec.est2full)==1,:);
    
    jjXOpt = jPar.vec.est;
    [jjXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,jPar.vec.bayes, jPar.vec.full, ...
        jPar.vec.trsf, jPar.vec.est2full, jPar.dim, jPar.full,modSpec0,y,...
        jPar.vec.lwBd,jPar.vec.upBd),...
        jjXOpt,optimset(...
        'Display','iter','FinDiffType','central',...
        'MaxFunEvals', min(max(jj*25*opt_model.nlunsp*numel(jjXOpt),10000),50000),...
        'MaxIter', jj*40*opt_model.nlunsp*numel(jjXOpt),...
        'TolFun', 1.0000e-06,...
        'TolX', 1.0000e-06));
    
%         [jjXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,jPar.vec.bayes, jPar.vec.full, ...
%         jPar.vec.trsf, jPar.vec.est2full, jPar.dim, jPar.full,modSpec0,y,...
%         jPar.vec.lwBd,jPar.vec.upBd),...
%         jjXOpt,optimset(...
%         'Display','iter','FinDiffType','central',...
%         'MaxFunEvals', min(max(jj*25*opt_model.nlunsp*numel(jjXOpt),1000),100000),...
%         'MaxIter', jj*40*opt_model.nlunsp*numel(jjXOpt),...
%         'TolFun', 1.0000e-06,...
%         'TolX', 1.0000e-06));
%     
    mainPar.vec.full(ismember(1:size(mainPar.vec.full,1), jPar.vec.est2full)==1,:)=jjXOpt;
    mainPar.vec.est = mainPar.vec.full(ismember(1:size(mainPar.vec.full,1), mainPar.vec.est2full)==1,:);
    modSpec0.est = 0*modSpec0.est;
    
end


par = mainPar;

clear jpar par0 parVar
job  = 1;

x0  = par.vec.est;
jjXOpt = x0;
lnPostTry = Inf;
for jj = 1:1
    jjStart = [];
    jjLnPdf = [];
    for jjj = 1:1
        while (lnPostTry > 1e+16)
            jXStart        = x0 + .00*max(sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
            jXStart((par.vec.bayes(:,1)==5)) = ...
                x0(par.vec.bayes(:,1)==5) +  ...
                .0*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
                ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
            %                 tic
            lnPdf       = lnposteriorcointegration(jXStart,par.vec.bayes, par.vec.full, ...
                par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y);
            %                 toc
            lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik);
        end
        jjStart = [jjStart jXStart];
        jjLnPdf = [jjLnPdf lnPostTry];
        if jjj>1
            if lnPostTry < min(jjLnPdf(1:end-1))
                x0 = jXStart;
            end
        end
        lnPostTry= Inf;
    end
    jjXOpt= x0;
    
    saOpt.saStep    = .01;
    saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
    saOpt.dgYini    = 1;     % Initial average variation of the likelihood function
    saOpt.nMax      = opt_model.nlunsp*20000;   % Max numer of initial iterations
%     saOpt.nMax      = opt_model.nlunsp*100000;   % Max numer of initial iterations
    saOpt.xTransf   = 1;      % = 1, means: Map the parameters to the [-1,+1] support
    % = 0, means: Perform a simple random walk
    % around the current paremeters values
    saOpt.nTemp1    = 10;      % Adjust the temperature if a lower value of
    % the posterior has been accepted saOpt.Temp1*numel(parameter vector)
    saOpt.nTemp2    = 50;      % Adjust the temperature if the number of trials
    % have exceeded saOpt.nTemp2*numel
    saOpt.extStp    = 2;   % (Up) Step vector adjustment: increase the step size for the
    % k-th parameter if the number of accepted movements
    % at the current temperature level exceed saOpt.ratMax * numb. Movements
    saOpt.shrStp    = .5;    % (Down) Step vector adjustment decrease the step size for the
    % k-th parameter if the number of accepted movements
    % at the current temperature level is below saOpt.ratMin * numb. Movements
    saOpt.ratMax    = .2;
    saOpt.ratMin    = .05;
    saOpt.xSubs     = .01;   % at each step move only saOpt.xSubs*numel(parameter vector)
    saOpt.tempAdjMin = .15;   % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
    saOpt.tempAdjMax = .90;   % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    saOpt.Dir       = job;
    [jjXOpt  jjFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
        jjXOpt,par.vec.lwBd,par.vec.upBd,saOpt);
    [jjXOpt  jFSa] = fminsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jjXOpt,optimset(...
        'Display','iter',...
        'MaxFunEvals', opt_model.nlunsp*40000,...
        'MaxIter', opt_model.nlunsp*40000,...
        'TolFun', 1.0000e-04,...
        'TolX', 1.0000e-04,...
        'FunValCheck', 'on',...
        'DiffMaxChange',2e+1,...
        'DiffMinChange',1e-7));
    
    [jjXOpt , jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jjXOpt,optimset(...
        'Display','iter','FinDiffType','central',...
        'MaxFunEvals',opt_model.nlunsp*40000,...
        'MaxIter', opt_model.nlunsp*40000,...
        'TolFun', 1.0000e-04,...
        'TolX', 1.0000e-04));
    saOpt.dgYini    = .001;
    [jjXOpt  jjFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
        jjXOpt,par.vec.lwBd,par.vec.upBd,saOpt);
    jXStart = jjXOpt;
    [jjXOpt , jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jjXOpt,optimset(...
        'Display','iter','FinDiffType','central',...
        'MaxFunEvals', opt_model.nlunsp*40000,...
        'MaxIter', opt_model.nlunsp*40000,...
        'TolFun', 1.0000e-03,...
        'TolX', 1.0000e-03));
end


jXOpt = jjXOpt;
% load DrawsEU3Lags xMode
jOut = lnposteriorcointegration(jXOpt,par.vec.bayes, par.vec.full, ...
    par.vec.trsf,par.vec.est2full, par.dim,par.full,modSpec,y);

out.y = y;
out.prms = jOut.prms;
out.x = jOut.x;
out.xOpt = jXOpt;
out.parVector = par;
out.modSpec = modSpec;
out.prms.mu_lr = modSpec.mu_lr;
out.penalty.varb = modSpec.varb;
% modSpec.varb = modSpec.varb'*(1./modSpec.varb);
out.penalty.lambda = modSpec.lambda;
out.penalty.xsi =  modSpec.xsi;

