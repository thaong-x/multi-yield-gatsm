function out = cointegrationvarlongrun(y,x_exogenous,opt_model)
clear
clc
load  datacointtest
% opt_model = options; 
opt_model.nst = 1; 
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
opt_model.nurf = opt_model.mdl.nsrf_bestRating+ opt_model.nst; 
%% ------------------- Model specifications -------------------------- %%
modSpec.n_stat_lagged_urf = 0;
modSpec.lags            = opt_model.mdl.nlunsp;
%% to eliminate/rename? 
modSpec.oneLag          = 0; 
modSpec.statStationaryNoLags      = opt_model.mdl.nsrf_bestRating;        % total number of measured variables with error (exluding the yields)
modSpec.optim.model     = 1; %
% modSpec.measVarNoError  = modSpec.n_stat_lagged_urf*modSpec.lags;        % total number of measured variables without error
modSpec.measVarNoError  = modSpec.n_stat_lagged_urf;        % total number of measured variables without error
modSpec.measVarFree     = 0;        % total number of measured variables with error (exluding the yields)
modSpec.measVar         = 3;       % total number of measured variables
modSpec.stateVar        = modSpec.n_stat_lagged_urf*modSpec.lags + opt_model.nst;        % total number of state variables
modSpec.untitVar        = opt_model.nst;        % !!!  total number of latent variables with unit root
modSpec.statVar         = 3;    % total number of stationary latent variables
modSpec.rating          = 0;        % number of corporate rating classes
opt_model.nlunsp        =1;   
% opt_model.nlunspmodSpec.measFlex        = 0;
% modSpec.abpower         = 0;
modSpec.n_extra_macro   = opt_model.mdl.nurf;
% modSpec.meas_indicator  = opt_model.meas_macro;
% 
% modSpec.infl.power1         = opt_model.infl.power1;
% modSpec.infl.power2         = opt_model.infl.power2;
% modSpec.infl.power3         = opt_model.infl.power3;
% modSpec.infl.power4         = opt_model.infl.power4;
% modSpec.infl.forHorizon      = opt_model.infl.forHorizon;

% modSpec.tv = opt_model.tv_macro;
modSpec.tv = [1; 1; .1];
%modSpec.tv_estimate = opt_model.tv_macro_estimate;
modSpec.sigmaMeas     = 'full'; % 'parabola','full','beta' ('single' (?))
% Set the units conversion
modSpec.riccatiDiff     = 1e-4;
modSpec.riccatiCount    = 100;
%modSpec.stationary_rFactors    = opt_model.stationary_rFactors_small_macro;
modSpec.block_order    = 'none';
% y2 = y(:,7)-y(:,6);
% y1  =  [y(modSpec.lags:end,1)-movavg(y(modSpec.lags:end,5),'linear',12) y(modSpec.lags:end,2)  y(modSpec.lags:end,3)-movavg(y(modSpec.lags:end,5),'linear',12)-y2(modSpec.lags:end,:) ];
modSpec.lambda1 = 1.0;  % Meaning = the higher is this coefficient, the higher is the shrinkage toward zero for lagged coefficients.
modSpec.lambda  = .5^2;  % Meaning = the lower is this coefficient, the higher is the shrinkage toward zero for all coefficients.
modSpec.xsi     = .25^2;  % Meaning = the lower is this coefficient, the higher is the shrinkage toward zero for off-diagonal coefficients.

% st1 = movavg(y(:,5),'linear',12);

st1 = movavg([y(:,1)/modSpec.tv(1)],'linear',3);
% st2 = movavg( y2,'linear',3);
y1 = y  - (modSpec.tv*[st1]')';
yy1  = mylagmatrix([y(:,1)  y(:,2)  y(:,3)],1);
meanY1 = mean(y1); 
meanY1(2)=0;
yy2 = yy1(:,2:end) -1*repmat(meanY1, size(y1,1)-opt_model.nlunsp+1,opt_model.nlunsp)- (modSpec.tv*[st1(opt_model.nlunsp:end,:)]')';
cutoff = 0; 
opt.lags = 1; 
VAR = varestimateexog_priors(y1,1,x_exogenous,opt); 
myvecmestimateunrestricted(y1(1:end-cutoff,:)-repmat(meanY1,size(y1(1:end-cutoff,:),1),1),yy2(1:end-cutoff,:),opt_model.nlunsp,0,1,opt_model.block_order);
% scale = eye(size(modSpec.varb,2)) + .5*tril(ones(size(modSpec.varb,2)),-1)+ .5*triu(ones(size(modSpec.varb,2)),1);
% scale(1:2,3) = scale(1:2,3)/10;
% modSpec.varb = scale.*(modSpec.varb'*(1./modSpec.varb));

% y1 = yy1(:,2:end)- (opt_model.tv_macro*[st1(opt_model.nlunsp:end,:) st2(opt_model.nlunsp:end,:)]')';

for j = 1:size(y1,2)
    jx = [ones(size(y1,1)-1,1) y1(1:end-1,j)];
    jy = y1(2:end,j);
    jb = inv(jx'*jx)*(jx'*jy);
    S(j,1) = std(jy - jx*jb);
    jRes = regstats(y1(5:end,j),[y1(1:end-4,j) y1(2:end-3,j) y1(3:end-2,j) y1(4:end-1,j)],'linear','r');
    SS(j,1)=var(jRes.r);
    S(j,1) = var(jy);
    
end
modSpec.varb    = sqrt(SS);
modSpec.varb = (modSpec.varb)*(1./(modSpec.varb)');
diagVarB  = diag(diag(modSpec.varb));
trilVarB  = tril(modSpec.varb,-1);
triuVarB  = triu(modSpec.varb,1);
jphi = modSpec.lambda*(diagVarB+modSpec.xsi*trilVarB+modSpec.xsi*triuVarB);
jphi1 = jphi;
for j = 2:opt_model.nlunsp
    if j>13
        jphi1 = [jphi1 ...
            modSpec.lambda*[diagVarB+modSpec.xsi*(trilVarB+triuVarB)]/(j^(2*modSpec.lambda1))];
    else
        jphi1 = [jphi1 ...
            modSpec.lambda*[diagVarB+modSpec.xsi*(trilVarB+triuVarB)]/(j^(2*modSpec.lambda1))];
    end
    jphi = jphi1;
end
modSpec.priorb = jphi; 

% yy2 = [yy1(:,1) yy1(:,2:end) - (opt_model.tv_macro*[st1(opt_model.nlunsp:end,:) st2(opt_model.nlunsp:end,:)]')'];
B = [];
for j = 1:size(y1(1:end-cutoff,:),2)
    xx = yy2(1:end-cutoff-1,:);
    yy = yy2(2:end-cutoff,j);
    Lambda = (diag(1./[modSpec.priorb(j,:)]));
    jb = (inv(xx'*xx/SS(j) + Lambda))*(xx'*yy/SS(j));
    B = [B;jb'];
end


Phi = B;
err = y1(opt_model.nlunsp+1:end-cutoff,:) - yy2(1:end-cutoff-1,:)*Phi'-repmat(meanY1, size(y1(opt_model.nlunsp+1:end-cutoff,:),1),1);
err = err - mean(err); 
Sigma  = chol(cov(err))';


% [modSpec.mu, modSpec.mu_lr,modSpec.phi, modSpec.sig] = ...
%     companionform(VAR.b(:,1), VAR.b(:,2:end), VAR.sigma);
[modSpec.mu, modSpec.mu_lr,modSpec.phi, modSpec.sig] = ...
    companionform(0*Phi(:,1), Phi, Sigma);
% modSpec.sig_2 = sqrt((1./var(diff(y1)))'*var(diff(y1)))*.4;
modSpec.mu_lr = repmat(meanY1',opt_model.nlunsp,1); 
modSpec.mu = (modSpec.phi - eye(size(modSpec.phi,1)))*modSpec.mu_lr; 
% modSpec.mu_lr(1:2,1) = 0;
% modSpec.mu = repmat(modSpec.mu_lr',1,opt_model.nlunsp)';
modSpec.se = VAR.stErrors(:,2:end);
% modSpec.sig_2(eye(modSpec.n_stat_lagged_urf)==0) = modSpec.sig_2(eye(modSpec.n_stat_lagged_urf)==0)*.2;

% modSpec.xStTrends0 = y(1,[6 8])';

modSpec.xStTrends0 = [st1(1);st1(2)];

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
% modSpec.sigStTrends(1) = nanstd(diff(y(indicator>0,5)))/sqrt(3);
% modSpec.sigStTrends(2) = nanstd(diff(y(indicator>0,8)))/sqrt(3);
modSpec.sigStTrends(1) = std(diff(st1));
modSpec.sigStTrends(2) = std(diff(st2));
y_lag = mylagmatrix(y(:,[1 2 3]),modSpec.lags);
yy = y_lag(:,2:1+modSpec.statStationaryNoLags);
yyy = NaN*yy(:,2);
yyy(end-24:end-21,1) = yy(end-24:end-21,2);
yy(end-24:end-21,2) = NaN;
modSpec.betarr = regstats(y(indicator>0,8),st2(indicator>0,1),'linear','beta');
modSpec.betarr = modSpec.betarr.beta;

y = [yy yyy y(modSpec.lags:end,9) nninfl31(modSpec.lags:end,:)  nnreal2(modSpec.lags:end,:) y(modSpec.lags:end,6) nninfl11(modSpec.lags:end,:)  nninfl21(modSpec.lags:end,:)  y(modSpec.lags:end,7) nnreal1(modSpec.lags:end,:)];

modSpec.posLrInflVar     = 1;
modSpec.posLrIplVar      = 2;
modSpec.posLrRRlVar      = 3;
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

% Inflation, Real activity, Interest rate, CF inflation, ECB forecast 2 y, ECB forecast 5 y,
modSpec.xStationary0 =  [y_lag(:,5:end)'; y_lag(:,end-2:end)'];
par = setpriorsStateEqLongRun(modSpec);
% load resultsCointegration
% par.vec.est  =   results.optXSa;
% par.vec.full(par.vec.est2full)  =   par.vec.est;
%% Simulation

%% Set up the seed
% jobName = ['cointegration'];
% try
%     load (jobName)
% catch
%     job = 0;
% end
job  = 1;
% save([jobName],'job')
% job  = 1;
% jobName = 'test';
% results.Seed = 100*job + 100*sum(clock);
% rand('twister',results.Seed)
% randn('state',results.Seed)
% try opt_model.xOpt1;
%     par.vec.full(par.vec.est2full)  =   opt_model.xOpt1;
%     par.vec.est =   opt_model.xOpt1;
% catch
par.vec.full(par.vec.est2full)  =   par.vec.est;
% end
% ----------- Perform the Sa optimization --------------------------

% 1) Run the simulating annealing n-times to get a good initial value
x0 = par.vec.est;
results.optFSa   = Inf;
results.optXSa   = x0;
for j = 1:1
    for jj = 1:1
%         jjStart = [];
%         jjLnPdf = [];
%         for jjj = 1:1
%             while (lnPostTry > 1e+16)
%                 jXStart        = x0 + .00*max(sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
%                 jXStart((par.vec.bayes(:,1)==5)) = ...
%                     x0(par.vec.bayes(:,1)==5) +  ...
%                     .0*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
%                     ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
%                 %                 tic
%                 lnPdf       = lnposteriorcointegration(x0,par.vec.bayes, par.vec.full, ...
%                     par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y);
%                 %                 toc
%                 lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik);
%             end
%             jjStart = [jjStart jXStart];
%             jjLnPdf = [jjLnPdf lnPostTry];
%             if jjj>1
%                 if lnPostTry < min(jjLnPdf(1:end-1))
%                     x0 = jXStart;
%                 end
%             end
%             lnPostTry= Inf;
%         end
        jXStart = x0; 
        jjXOpt= x0;
        %         optionsGa = optimoptions('ga','InitialPopulation',jXStart','Display','iter','MaxGenerations',numel(jXStart));
        %
        %         optionsPs = optimoptions('patternsearch','Display','iter','MeshContractionFactor',.10,'MeshExpansionFactor',1.025,...
        %             'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',50000*numel(jXStart),'MaxIterations',jj*floor(numel(jXStart)),'InitialMeshSize',1/jj);
        %         [jjXOpt,jjFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
        %             par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
        %             par.vec.lwBd,par.vec.upBd),jXStart,[],[],[],[],[],[],[],optionsPs);
        %         if results.optFSa > jjFSa % Update the best point if necessary
        %             results.optFSa   = jjFSa;
        %             results.optXSa   = jjXOpt;
        %         end
        saOpt.saStep    = 0.01;
        saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
        saOpt.dgYini    = 1; % Initial average variation of the likelihood function
%         saOpt.nMax      = min(10*numel(jXStart)*opt_model.sa_first_vecm,500000);   % Max numer of initial iterations
        saOpt.nMax      = min(10*numel(jXStart)*opt_model.sa_first_vecm,100000);   % Max numer of initial iterations
        saOpt.xTransf   = 1;      % = 1, means: Map the parameters to the [-1,+1] support
        % = 0, means: Perform a simple random walk
        % around the current paremeters values
        saOpt.nTemp1    = 10;      % Adjust the temperature if a lower value of
        % the posterior has been accepted sapt.Temp1*numel(parameter vector)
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
        % optionsPs = optimoptions('patternsearch','Display','iter','Cache','on','MeshContractionFactor',.01/opt_model.nlunsp,'MeshExpansionFactor',1+.025,'MeshRotate','on',...
        %     'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',2*numel(jXStart)^2,'MaxIterations',numel(jXStart)^2,'InitialMeshSize',.1/opt_model.nlunsp,'PlotFcn',{'psplotbestf','psplotbestx'});
        %  optionsPs = optimoptions('patternsearch','Display','iter','Cache','on','MeshContractionFactor',.01/opt_model.nlunsp,'MeshExpansionFactor',1+.025,'MeshRotate','on',...
        %     'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',1,'MaxIterations',1,'InitialMeshSize',.1/opt_model.nlunsp,'PlotFcn',{'psplotbestf','psplotbestx'});
%         optionsPs = optimoptions('patternsearch','Display','iter','Cache','on','MeshContractionFactor',.01/opt_model.nlunsp,'MeshExpansionFactor',1+.025,'MeshRotate','on',...
%             'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',1,'MaxIterations',1,'InitialMeshSize',.1/opt_model.nlunsp,'PlotFcn',{'psplotbestf','psplotbestx'});
        
        [jjXOpt  jjFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
            par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
            jjXOpt,par.vec.lwBd,par.vec.upBd,saOpt);
        if results.optFSa > jjFSa % Update the best point if necessary
            results.optFSa   = jjFSa;
            results.optXSa   = jjXOpt;
        end 
        

        [jjXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
            par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
            par.vec.lwBd,par.vec.upBd),...
            jjXOpt,optimset(...
            'Display','iter',...
            'MaxFunEvals', 100000,...
            'MaxIter',500000,...
            'TolFun', 1.0000e-04,...
            'TolX', 1.0000e-04));
        
        if results.optFSa > jFSa % Update the best point if necessary
            results.optFSa   = jFSa;
            results.optXSa   = jjXOpt;
        end
                [jjXOpt  jFSa] = fminsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
            par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
            par.vec.lwBd,par.vec.upBd),...
            jjXOpt,optimset(...
            'Display','iter',...
            'MaxFunEvals', 100000,...
            'MaxIter', 100000,...
            'TolFun', 1.0000e-04,...
            'TolX', 1.0000e-04,...
            'FunValCheck', 'on',...
            'DiffMaxChange',2e+1,...
            'DiffMinChange',1e-7));
        
        if results.optFSa > jFSa % Update the best point if necessary
            results.optFSa   = jFSa;
            results.optXSa   = jjXOpt;
        end
        
           saOpt.dgYini    = .01;     
        
        [jjXOpt  jjFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
            par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
            jjXOpt,par.vec.lwBd,par.vec.upBd,saOpt);
        if results.optFSa > jjFSa % Update the best point if necessary
            results.optFSa   = jjFSa;
            results.optXSa   = jjXOpt;
        end
%         [jjXOpt,jFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
%             par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
%             par.vec.lwBd,par.vec.upBd),jjXOpt,[],[],[],[],[],[],[],optionsPs);
        



        jj
        jjFSa
        
    end
    jXStart = jjXOpt;
    jXOpt = jXStart;
 
end
jOut = lnposteriorcointegration(jjXOpt,par.vec.bayes, par.vec.full, ...
    par.vec.trsf,par.vec.est2full, par.dim,par.full,modSpec,y);
% jOut.x(:,end-1) = st1(modSpec.lags:end,1);
% jOut.x(:,end) = st2(modSpec.lags:end,1);
 
out.prms = jOut.prms;
out.x = jOut.x;
out.yErr = jOut.yErr;
out.xErr = jOut.xErr;
out.xOpt = jXOpt;
par.vec.est=jXOpt;
out.parVec = par;

%
% outVar = varanalysis(jOut.prms.mu,jOut.prms.phi,jOut.prms.sig,...
%     jOut.prms.sig,jOut.prms.aMeas,jOut.prms.bMeas,[],120,120,[0 1 0],indicator);
% for nn = 1:modSpec.stateVar
%     figure
%     for n = 1:modSpec.stateVar
%         subplot(ceil(modSpec.stateVar/3),3,n)
%         plot(squeeze(permute(outVar.xImpResp(n,nn,:),[3 2 1]))); % see function "riskpremia.m" for details
%         line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
%     end
% end

    %         accept = [];
    %     lnPostTry = Inf;
    %     lnPostTry0 = lnPostTry;
    %     jjStart = [];
    %     jjLnPdf = [];
    %     jjjStart = [];
    %     jjjLnPdf =  [];
    %     for jjj = 1:100000
    %         while (lnPostTry > 1e+16)
    %             if jjj<10001
    %                 jXStart        = x0 + .0001*max(sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
    %                 jXStart((par.vec.bayes(:,1)==5)) = ...
    %                     x0(par.vec.bayes(:,1)==5) +  ...
    %                     .001*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
    %                     ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
    %                 if jjj==10000
    %                     sdtprms0 =  .001*max(sqrt((par.vec.bayes(:,3))),0.001);
    %                     sdtprms = sdtprms0;
    %                     optionsPs = optimoptions('patternsearch','Display','iter','PlotFcn',{@psplotbestf,@psplotbestx},'PollMethod','gpspositivebasis2n','MeshContractionFactor',.001/1,'MeshExpansionFactor',1+.05/1,...
    %                         'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',200*numel(jXStart),'MaxIterations',ceil(1*numel(jXStart)),'InitialMeshSize',.1/1^2);
    %                     [jXStart,jjFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
    %                         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
    %                         par.vec.lwBd,par.vec.upBd),x0,[],[],[],[],[],[],[],optionsPs);
    %
    %                 end
    %             else
    %
    %                 jXStart        = x0 +  sdtprms.*random('T',100,1,size(x0,1),1)';
    %
    %             end%                 tic
    %
    %
    %             lnPdf       = lnposteriorcointegration(jXStart,par.vec.bayes, par.vec.full, ...
    %                 par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y);
    %             %                 toc
    %             lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik);
    %
    %         end
    %         %         jjStart = [jjStart jXStart];
    %         %         jjLnPdf = [jjLnPdf lnPostTry];
    %         %         if jjj>1
    %         if jjj<10001
    %             jAccept = (lnPostTry < lnPostTry0);
    %         else
    %             jAccept = (log(rand) < -lnPostTry + lnPostTry0)|| (lnPostTry < lnPostTry0);
    %             if jjj >20000
    %                 if floor(jjj/100) == jjj/100
    %                 jjjStart = [jjjStart x0];
    %                 jjjLnPdf = [jjjLnPdf lnPostTry0];
    %                 end
    %
    %             end
    %         end
    %         jLuck = rand>1;
    %         accept = [accept  jAccept||jLuck];
    %         if jAccept||jLuck%lnPostTry < min(jjLnPdf(1:end-1))
    %             x0 = jXStart;
    %             lnPostTry0 = lnPostTry;
    %         end
    %         jjStart = [jjStart x0];
    %         jjLnPdf = [jjLnPdf lnPostTry0];
    %         if lnPostTry<=min(jjLnPdf)
    %             lnMode = lnPostTry;
    %             xMode = jXStart;
    %         end
    %         if floor(jjj/10000) == jjj/10000
    %             sum(accept(end-9999:end))/10000
    %             if sum(accept(end-9999:end))/10000<.20
    %                 sdtprms = .01*sdtprms0 + .5*sdtprms +  .49*.01*std(jjStart(:,end-9999:end)')';
    %             elseif sum(accept(end-9999:end))/10000>.40
    %                 sdtprms = .01*sdtprms0 + sdtprms + .15*.01*std(jjStart(:,end-9999:end)')';
    %             end
    %             jjStart = [];
    %             jjLnPdf = [];
    %         end
    %
    %         %         end
    %         lnPostTry= Inf;
    %     end
    %     jXStart= xMode;
    %     jXOpt= xMode;
    
    

    %     load test

