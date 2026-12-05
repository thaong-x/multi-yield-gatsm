function out = cointegrationvarlatent(y,yMeas,jOut,opt_model)
% clear 
% clc
% load cointegrationlongrun
% load dataVar 
% load jout
%% --------------------- Description --------------------------------- %%
% Add description
% Name
% m = mai 
% p = parabola function fot the m  easurement errors
% s = first SA then TA
% n = normal draw for the TA
% s = strict priors for the TA  
% opt_model.nlunsp = 3;  
% y(:,9) = jOut.x(:,end-1); 
% y2 = jOut.x(:,end); 
% y2 = y(:,10)-y(:,9);
% y1
% 1 = first PC ILS
% 2 = second PC ILS
% 3 = real activity PC ILS
% 4 = Inflation
% 5 = 1 year interest rate
% 6 = ECB inflation 1 year
% 7 = ECB inflation 5 year
% 8 = ECB inflation 10 year
% 9 = Consensus one year inlation
% 10 = Consensus interest rates year 3 months
% 11 = Consensus interest rates year 12 months
% 12 = Natural rate
% 13 = Consensus 10 year interest rates year 3 months
% 14 = Consensus 10 year interest rates year 12 months
% 15 = 10 year rates
% 
% opt_model.nlunsp = 3;  
%  
nnreal1     = NaN(size(y(:,1),1),1);
% nnreal2     = NaN(size(y(:,12),1),1);
nninfl11    = NaN(size(y(:,1),1),1);
% nninfl12    = NaN(size(y(:,12),1),1);
nninfl21    = NaN(size(y(:,1),1),1);
% nninfl22    = NaN(size(y(:,12),1),1);
indicator   = repmat([1;0;0],size(y(:,1),1)/3,1);  
nnreal1(indicator>0,:)   = yMeas(indicator>0,5);
yMeas(:,5)  = nnreal1; 
% nnreal2(indicator==0,:)  = y(indicator==0,12);
nninfl11(indicator>0,:)  = yMeas(indicator>0,1);
yMeas(:,1)  = nninfl11; 
% nninfl12(indicator==0,:) = y(indicator==0,7);
nninfl21(indicator>0,:)  = yMeas(indicator>0,2);
yMeas(:,2)  = nninfl21; 


% nninfl22(indicator==0,:) = y(indicator==0,8);

modSpec.tv = opt_model.tv_full;
 
switch opt_model.block_order
    case 'macro_first'
         y1 =   [y(opt_model.nlunsp:end,opt_model.nsrf_bestRating+1:end) y(opt_model.nlunsp:end,1:opt_model.nsrf_bestRating)];
         y1 = y1 - (opt_model.tv_full_no_lags*jOut.x(:,end-opt_model.nst+1:end)')';

        VAR =varestimate_unbalanced(y1,opt_model.nlunsp,opt_model.nsrf,opt_model.zero_restrictions,opt_model.intercept,opt_model.block_order);
        [modSpec.mu, modSpec.mu_lr,modSpec.phi, modSpec.sig] = ...
            companionform_asymmetric_macro_first(VAR.b(:,1), VAR.b(:,2:end), VAR.sigma,opt_model.nstationaryurf);
        y_lag = mylagmatrix(y(:,opt_model.nsrf+1:opt_model.nfct-opt_model.nst),opt_model.nlunsp);
        y_lag = [y_lag(:,2:end) y(opt_model.nlunsp:end,1:opt_model.nsrf) ];
        y = [y_lag jOut.x(1:end,end-1:end)];
        modSpec.se = VAR.stErrors(:,2:end);
        if opt_model.zero_restrictions
            modSpec.se(1:opt_model.nstationaryurf,end-opt_model.nsrf+1:end)= 0.0001;
        end
    case 'pc_first'
        if opt_model.nsrf==3
            y1  =  [y(opt_model.nlunsp:end,1)-modSpec.tv(1,1)*jOut.x(1:end,end-1) y(opt_model.nlunsp:end,2)-modSpec.tv(2,1)*jOut.x(1:end,end-1) y(opt_model.nlunsp:end,3)-modSpec.tv(3,1)*jOut.x(1:end,end-1) y(opt_model.nlunsp:end,4)-jOut.x(1:end,end-1) y(opt_model.nlunsp:end,5) y(opt_model.nlunsp:end,6)-jOut.x(1:end,end-1)-jOut.x(1:end,end) ];
        end
        if opt_model.nsrf==2
            y1  =  [y(opt_model.nlunsp:end,1)-modSpec.tv(1,1)*jOut.x(1:end,end-1) y(opt_model.nlunsp:end,2)-modSpec.tv(2,1)*jOut.x(1:end,end-1)  y(opt_model.nlunsp:end,3)-jOut.x(1:end,end-1) y(opt_model.nlunsp:end,4) y(opt_model.nlunsp:end,5)-jOut.x(1:end,end-1)-jOut.x(1:end,end) ];
        end
        VAR =varestimate_unbalanced(y1,opt_model.nlunsp,opt_model.nsrf,0,opt_model.intercept,opt_model.block_order);
        [modSpec.mu, modSpec.mu_lr,modSpec.phi, modSpec.sig] = ...
            companionform_asymmetric(VAR.b(:,1), VAR.b(:,2:end), VAR.sigma,opt_model.nsrf);
        y_lag = mylagmatrix(y(:,opt_model.nsrf+1:opt_model.nfct-opt_model.nst),opt_model.nlunsp);
        y_lag = [y(opt_model.nlunsp:end,1:opt_model.nsrf) y_lag(:,2:end)];
        y = [y_lag jOut.x(1:end,end-1:end)];
        modSpec.se = VAR.stErrors(:,2:end);
end 

modSpec.sigStTrends = diag(jOut.prms.sig(end-1:end,end-1:end));
modSpec.xStTrends0 = jOut.prms.x0(end-1:end);
modSpec.xStationary0 = y_lag(1,:)';

modSpec.sigMeasFree = jOut.prms.sigMeas(end-(size(yMeas,2))+1:end,end-(size(yMeas,2))+1:end);
modSpec.bRr         = jOut.prms.bMeas(end,end);
modSpec.aRr         = jOut.prms.aMeas(end,end);
modSpec.aMeasFlex   = diag(jOut.prms.sig(end-1:end,end-1:end));
modSpec.bMeasFlex   = diag(jOut.prms.sig(end-1:end,end-1:end));
% out.cointlongrun.prms.bMeas
% out.cointlongrun.prms.aMeas(:,1)
% varestimate(y(:,1:6),1) 

%% ------------------- Model specifications -------------------------- %%
modSpec.n_stat_lagged_urf = opt_model.nurf  - opt_model.nst;
modSpec.n_stat_f = opt_model.nurf  - opt_model.nst+opt_model.nsrf;
modSpec.lags      = opt_model.nlunsp;
modSpec.oneLag    = opt_model.nsrf;
modSpec.statStationaryNoLags     = opt_model.nsrf+opt_model.nurf- opt_model.nst;        % total number of measured variables with error (exluding the yields)
modSpec.n_stat_urf      = opt_model.nurf;     % total number of measured variables with error (exluding the yields)
modSpec.optim.model     = 1; %   
modSpec.measVarNoError  = modSpec.n_stat_lagged_urf*opt_model.nlunsp + opt_model.nsrf;        % total number of measured variables without error
modSpec.measVarFree     = opt_model.measObs;        % total number of measured variables with error (exluding the yields)
% modSpec.measVarFree     = 5;        % total number of measured variables with error (exluding the yields)
modSpec.measVar         = modSpec.measVarFree+modSpec.measVarNoError;       % total number of measured variables
modSpec.stateVar        = modSpec.n_stat_lagged_urf*opt_model.nlunsp + opt_model.nsrf +opt_model.nst;        % total number of state variables
modSpec.untitVar        = opt_model.nst;        % total number of latent variables with unit root
modSpec.statVar         = modSpec.stateVar - modSpec.untitVar;    % total number of stationary latent variables
modSpec.rating          = 0;        % number of corporate rating classes
modSpec.measFlex        = 1; 
modSpec.abpower         = 1;
modSpec.infl.power1 = opt_model.infl.power1; 
modSpec.infl.power2 = opt_model.infl.power2; 
modSpec.infl.power3 = opt_model.infl.power3;
modSpec.infl.forHorizon = opt_model.infl.forHorizon;
modSpec.meas_indicator =  opt_model.meas_full; 
modSpec.riccatiDiff     = 1e-4;
modSpec.riccatiCount    = 1000; 
modSpec.stationary_rFactors    = opt_model.stationary_rFactors;
modSpec.block_order    = opt_model.block_order;
modSpec.tv = opt_model.tv_full;
modSpec.tv_estimate = opt_model.tv_full_estimate;
ab = abpower([modSpec.mu;zeros(opt_model.nst,1)],[modSpec.phi (eye(size(modSpec.phi,1))-modSpec.phi)*opt_model.tv_full; zeros(opt_model.nst,size(modSpec.phi,1)) eye(opt_model.nst)],12,12,12,size(modSpec.phi,1)+opt_model.nst);
inflFor = ab.aPw1(opt_model.n_extra_macro+1,1) + (ab.bPw1(opt_model.n_extra_macro+1,:)*y(:,:)')'; 
regab = regstats(yMeas(opt_model.nlunsp:end,3),inflFor,'linear','tstat'); 
modSpec.aMeasFlex   = regab.tstat.beta(1);
modSpec.bMeasFlex   = regab.tstat.beta(2);
y = [y(:,1:end-modSpec.untitVar) yMeas(end-size(y,1)+1:end,[3 1 2 4 5])]; 


 
modSpec.posLrInflVar     = 1; 
modSpec.posLrRRlVar      = 3;  
modSpec.posLrInfl(1)     = size(y,modSpec.untitVar)-4;       % Pos the 1 Year CE Inflation
modSpec.posLrInfl(2)     = size(y,modSpec.untitVar)-3;       % Pos the 2 Year Long Run Inflation
modSpec.posLrInfl(3)     = size(y,modSpec.untitVar)-2;       % Pos the 5 Year Long Run Inflation
modSpec.posRr(1)           = size(y,modSpec.untitVar)-1;       % Pos the 1 Year real rate
modSpec.posFlex(1)         = size(y,modSpec.untitVar)-4;       % Pos the 1 Year CE Inflation 
 
 

%% Data
   
par = setpriorsStateEqLatent(modSpec);  
%% Simulation
 
%% Set up the seed 
jobName = ['cointegrationfull'];  
try
    load (jobName)
catch
    job = 0;
end
job  =1;
save([jobName],'job')
% job  = 1;
% jobName = 'test';
results.Seed = 100*job + 100*sum(clock);
rand('twister',results.Seed)
randn('state',results.Seed)
par.vec.full(par.vec.est2full)  =   par.vec.est;
% ----------- Perform the Sa optimization --------------------------

% 1) Run the simulating annealing n-times to get a good initial value
x0 = par.vec.est;
jXOpt= par.vec.est;
results.optFSa   = Inf;
results.optXSa   = x0;
for j = 1:1
    lnPostTry = Inf;  
    %     load test 
    while (lnPostTry > 1e+16) 
        jXStart        = x0 + .00*max (sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
        jXStart((par.vec.bayes(:,1)==5)) = ...
            x0(par.vec.bayes(:,1)==5) +  ...  
            .00*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
            ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
        lnPdf       = lnposteriorcointegration(jXStart,par.vec.bayes, par.vec.full, ...
            par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y); 
          lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik); 
    end      
    % Run the simulating annealing to get a good initial value of the chain
    % Most important parameter setting for the SA
    %     jXStart = best; 
    saOpt.saStep    = .00001; 
    saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
    saOpt.dgYini    = 1;     % Initial average variation of the likelihood function
    saOpt.nMax      = opt_model.sa_second_vecm;  % Max numer of initial iterations
    saOpt.xTransf   = 1;      % = 1, means: Map the parameters to the [-1,+1] support
    % = 0, means: Perform a simple random walk
    % around the current paremeters values
    saOpt.nTemp1    = 10;      % Adjust the temperature if a lower value of
    % the posterior has been accepted saOpt.nTemp1*numel(parameter vector)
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
    saOpt.xSubs     = .05;   % at each step move only saOpt.xSubs*numel(parameter vector)
    saOpt.tempAdjMin = .15;   % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
    saOpt.tempAdjMax = .90;   % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
    saOpt.Dir       = job;
%     saOpt.Partial   = SaDirPartial1;
    % Run the SA
    tic   
%     
      [jXOpt  jFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
        jXStart,par.vec.lwBd,par.vec.upBd,saOpt);
    toc
        % Save the preliminary results 
    if results.optFSa > jFSa % Update the best point if necessary
        results.optFSa   = jFSa;
        results.optXSa   = jXOpt;
        results.modSpecCoint   = modSpec;         
    end  
     results.jOptimum(:,j) = jXOpt; 
    results.jLnLik(:,j)   = jFSa; 
    [jXOpt  jFSa] = fminsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jXOpt,optimset(...
        'Display','iter',...
        'MaxFunEvals', Inf,...
        'MaxIter', opt_model.fminsearch_second_vecm,...
        'TolFun', 1.0000e-04,...
        'TolX', 1.0000e-08,...
        'FunValCheck', 'on',...
        'DiffMaxChange',2e+1,...
        'DiffMinChange',1e-7));
    results.jOptimum(:,j) = jXOpt;
    results.jLnLik(:,j)   = jFSa;
    if results.optFSa > jFSa % Update the best point if necessary
        results.optFSa   = jFSa;
        results.optXSa   = jXOpt;
        results.modSpecCoint   = modSpec;
    end 
      
    [jXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        par.vec.lwBd,par.vec.upBd),...
        jXOpt,optimset(...
        'Display','iter',...
        'MaxFunEvals', Inf,...
        'MaxIter', opt_model.fminunc_second_vecm,...
        'TolFun', 1.0000e-04,...
        'TolX', 1.0000e-08));
    results.jOptimum(:,j) = jXOpt; 
    results.jLnLik(:,j)   = jFSa;
    if results.optFSa > jFSa % Update the best point if necessary
        results.optFSa   = jFSa;
        results.optXSa   = jXOpt;
        results.modSpecCoint   = modSpec;
    end 
end 
jOut = lnposteriorcointegration(jXOpt,par.vec.bayes, par.vec.full, ...
    par.vec.trsf,par.vec.est2full, par.dim,par.full,modSpec,y);
out.prms = jOut.prms;
out.prms.mu_lr = modSpec.mu_lr;  
 out.x = jOut.x;    
 out.yErr = jOut.yErr;  
out.xErr = jOut.xErr;  
% indicator = [ones(modSpec.n_stat_urf,1);zeros(modSpec.statVar-modSpec.n_stat_urf,1);ones(modSpec.untitVar,1);]; 
% [out] = testvar(modSpec.mu, modSpec.phi, modSpec.sig, sRw, mdsp,modSpec.tv)         
% outVar = varanalysis(jOut.prms.mu,jOut.prms.phi,jOut.prms.sig,...
%     jOut.prms.sig,[],[],[],120,120,[0 1 0],indicator);
% outVar = varanalysis(jOut.prms.mu,jOut.prms.phi,jOut.prms.sig,...
%     jOut.prms.sig,jOut.prms.aMeas,jOut.prms.bMeas,[],120,120,[0 1 0],indicator);
% 
% % outVar = varanalysis(modSpec.mu,modSpec.phi,modSpec.sig,...
% %     [],[],modSpec.phi,[],120,120,[0 1 0],[]);
% % modSpec.phi
% for nn = 1:size(jOut.prms.phi,1)
%     figure
%     for n = 1:size(modSpec.sig,1)
%         subplot(ceil(size(jOut.prms.phi,1)/3),3,n)
%         plot(squeeze(permute(outVar.xImpResp(n,nn,:),[3 2 1]))); % see function "riskpremia.m" for details
%         line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
%     end
% end
