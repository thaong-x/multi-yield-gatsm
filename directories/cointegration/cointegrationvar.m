function out = cointegrationvar(y,jOut,opt_model)
% addpath(genpath('cointegration'));
% load cointtest
% load  resutls12lags
% jOut = out;
% clearvars  -except jOut
% load   cointegratindata
% load dataFullCoint
% y = [data.sp, data.unsp(:,1:end-options.mdl.nst)];
% y(:,4) = zscore(y(:,4))/100;
% y(:,5) = zscore(y(:,5))/100;
% y(13:end,7) = jOut.x(:,2);
% y(:,7) = zscore(y(:,7))/100;


% clear
% clc
% load cointegrationvar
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

% y1  =  [y(opt_model.nlunsp:end,3) y(opt_model.nlunsp:end,4)-y(opt_model.nlunsp:end,9) y(opt_model.nlunsp:end,5)-y(opt_model.nlunsp:end,9)-y2(opt_model.nlunsp:end,:) ];
% y1  =  [y(opt_model.nlunsp:end,1)-modSpec.tv(1,1)*jOut.x(opt_model.nlunsp:end,end-1) y(opt_model.nlunsp:end,2)-modSpec.tv(2,1)*jOut.x(opt_model.nlunsp:end,end-1) y(opt_model.nlunsp:end,3)-modSpec.tv(3,1)*jOut.x(opt_model.nlunsp:end,end-1) y(opt_model.nlunsp:end,4)-jOut.x(opt_model.nlunsp:end,end-1) y(opt_model.nlunsp:end,5) y(opt_model.nlunsp:end,6)-jOut.x(opt_model.nlunsp:end,end-1)-jOut.x(opt_model.nlunsp:end,end) ];
modSpec.tv = opt_model.tv_full;
opt_model.n_stat_lagged_urf = opt_model.nurf  - opt_model.nst;
% Get the priors 

cutoff = 0; 

switch opt_model.block_order
    case 'macro_first'
        yy1  = mylagmatrix(y(:,opt_model.nsrf_bestRating+1:end),opt_model.nlunsp);
        y1 =   [y(opt_model.nlunsp:end,opt_model.nsrf_bestRating+1:end) y(opt_model.nlunsp:end,1:opt_model.nsrf_bestRating)];
        y1 = y1 - (opt_model.tv_full_no_lags*jOut.x(:,end-opt_model.nst+1:end)')';
        uhat = [];
        for j = 1:size(y1,2)
            jx = [ones(size(y1,1)-1,1) y1(1:end-1,j)];
            jy = y1(2:end,j);
            jb = inv(jx'*jx)*(jx'*jy);
            uhat = [uhat jy - jx*jb];
            jRes = regstats(y1(5:end,j),[y1(1:end-4,j) y1(2:end-3,j) y1(3:end-2,j) y1(4:end-1,j)],'linear','r');
            SS(j,1)=var(jRes.r);
            %             SSS(j,1)=std(y1(:,j));
        end
        meanY1 = mean(y1);
        meanY1(1:opt_model.n_extra_macro)=0;
        meanY1(opt_model.n_extra_macro+2)=0;
        yy1 = yy1(:,2:end);
        yy1 = [yy1 y(opt_model.nlunsp:end,1:opt_model.nsrf_bestRating)] -1*[repmat(meanY1(1:end-opt_model.nsrf_bestRating), size(yy1,1),opt_model.nlunsp) repmat(meanY1(end-opt_model.nsrf_bestRating+1:end), size(yy1,1),1)]- (opt_model.tv_full*jOut.x(:,end-opt_model.nst+1:end)')';
        xx = yy1;
        yy = yy1(:,opt_model.stationary_rFactors>0);
        SFull =uhat'*uhat/size(y1,1);
        S = diag(SFull);
        % modSpec.varb = modSpec.varb'*(1./modSpec.varb);
        %
        %         % See Doan (2013) for choices of values of hyperparameters (Minnesota-type prior)
        lambda0=0.5;     %overall confidence in prior
        Lambda=1;       %confidence on higher-order lags (Lambda = 0 gives all lags equal weight)
        lambda2=1;       %confidence in other-than-own lags
        lambda3=100;     %tightness of constant term

        %         % PRIOR COVARIANCE
        v1 = 1:opt_model.nlunsp;
        v1 = [v1'.^(-2*Lambda) ];
        v2 = 1./S(1:end-opt_model.nsrf,1);
        v3 = kron(v1,v2);
        v4 = kron(1,1./S(end-opt_model.nsrf+1:end,1));
        v3 = [v3;v4];
        v3 = lambda0^2*[lambda3^2;v3];
        v3 = 1./v3;
        Pinv = diag(sqrt(v3));
        %         SS(5) = 100*SS(5);
        modSpec.lambda1 = 1.0;  % Meaning = the higher is this coefficient, the higher is the shrinkage toward zero for lagged coefficients.
        modSpec.lambda  = .5^2;  % Meaning = the lower is this coefficient, the higher is the shrinkage toward zero for all coefficients.
        modSpec.xsi     = .25^2;  % Meaning = the lower is this coefficient, the higher is the shrinkage toward zero for off-diagonal coefficients.
        modSpec.varb    = sqrt(SS);
        modSpec.varb = (modSpec.varb)*(1./(modSpec.varb)');
        %         modSpec.varb(1:2,3:end) = .000000001*modSpec.varb(1:2,3:end);
        diagVarB  = diag(diag(modSpec.varb(1:opt_model.n_stat_lagged_urf,1:opt_model.n_stat_lagged_urf)));
        trilVarB  = tril(modSpec.varb(1:opt_model.n_stat_lagged_urf,1:opt_model.n_stat_lagged_urf),-1);
        triuVarB  = triu(modSpec.varb(1:opt_model.n_stat_lagged_urf,1:opt_model.n_stat_lagged_urf),1);
        lowVarB   = modSpec.varb(opt_model.n_stat_lagged_urf+1:end,1:opt_model.n_stat_lagged_urf);
        jphi = [modSpec.lambda*[diagVarB+modSpec.xsi*trilVarB+modSpec.xsi*triuVarB;
            modSpec.xsi*lowVarB]/(1^(2*modSpec.lambda1))];
        jphi1=jphi;
        
        for j = 2:opt_model.nlunsp
            if j>13
                jphi1 = [jphi1 ...
                    modSpec.lambda*[diagVarB+modSpec.xsi*(trilVarB+triuVarB);
                    modSpec.xsi*lowVarB]/(j^(2*modSpec.lambda1))];
            else
                jphi1 = [jphi1 ...
                    modSpec.lambda*[diagVarB+modSpec.xsi*(trilVarB+triuVarB);
                    modSpec.xsi*lowVarB]/(j^(2*modSpec.lambda1))];
            end
            jphi = jphi1;
        end
        B_0 = 0*jphi;
        B_0(1:opt_model.n_stat_lagged_urf,1:opt_model.n_stat_lagged_urf) = .9*eye(opt_model.n_stat_lagged_urf);
        diagVarB  = diag(diag(modSpec.varb(opt_model.n_stat_lagged_urf+1:end,opt_model.n_stat_lagged_urf+1:end)));
        trilVarB  = tril(modSpec.varb(opt_model.n_stat_lagged_urf+1:end,opt_model.n_stat_lagged_urf+1:end),-1);
        triuVarB  = triu(modSpec.varb(opt_model.n_stat_lagged_urf+1:end,opt_model.n_stat_lagged_urf+1:end),1);
        jPhiLow     = modSpec.lambda*diagVarB+modSpec.xsi*(trilVarB+triuVarB)/(1^(2*modSpec.lambda1));
        modSpec.priorb = [jphi [zeros(size(jphi,1)-opt_model.nsrf_bestRating,opt_model.nsrf_bestRating); jPhiLow]];
%         yy2 = [yy1(:,1) [yy1(:,2:end) y(opt_model.nlunsp:end,1:opt_model.nsrf_bestRating)] - (opt_model.tv_full*jOut.x(:,end-opt_model.nst+1:end)')'];
        B = [];
        for j = 1:size(y1(1:end-cutoff,:),2)-opt_model.nsrf
%             xx = yy2(1:end-cutoff-1,1:end-opt_model.nsrf);
%             yy = y1(2:end-cutoff,j);
            xxx = xx(1:end-cutoff-1,1:end-opt_model.nsrf);
            yyy = yy(2:end-cutoff,j);
            Lambda = (diag(1./[modSpec.priorb(j,1:end-opt_model.nsrf)]));
            jb = (inv(xxx'*xxx/SS(j) + Lambda))*(xxx'*yyy/SS(j));
            B = [B;jb'];
        end
        B_00 = zeros(opt_model.nsrf,size(modSpec.priorb,2));
        B_00(:,end-opt_model.nsrf+1:end) = .9*eye(opt_model.nsrf);
        BB = [];
        jj = 1;
        for j = size(y1(1:end-cutoff,:),2)-opt_model.nsrf+1:size(y1(1:end-cutoff,:),2)
            xxx = xx(1:end-cutoff-1,1:end);
            yyy = yy(2:end-cutoff,j);
            Lambda = (diag(1./[ modSpec.priorb(j,:)]));
            jb = (inv(xxx'*xxx/SS(j) + Lambda))*(xxx'*yyy/SS(j)');
            BB = [BB;jb'];
            jj = jj+1;
        end
        Phi = [[B zeros(size(B,1),opt_model.nsrf)];BB];
        err = yy(2:end-cutoff,:) - xx(1:end-cutoff-1,:)*Phi';
        Sigma  = chol(cov(err))';
%         VAR =myvecmestimate(y1(1:end-cutoff,:),yy2(opt_model.nlunsp:end-cutoff,1:end-opt_model.nsrf),opt_model.nlunsp,opt_model.nsrf,opt_model.zero_restrictions,opt_model.intercept,opt_model.block_order);
        [modSpec.mu, modSpec.mu_lr,modSpec.phi, modSpec.sig] = ...
            companionform_asymmetric_macro_first(0*Phi(:,1), Phi, Sigma,opt_model.nstationaryurf);
       modSpec.mu_lr =[repmat(meanY1(1:end-opt_model.nsrf_bestRating), 1,opt_model.nlunsp) meanY1(end-opt_model.nsrf_bestRating+1:end)]';
        modSpec.mu    = (eye(size(modSpec.phi,1))-modSpec.phi)*modSpec.mu_lr; 
        y_lag = mylagmatrix(y(:,opt_model.nsrf+1:opt_model.nfct-opt_model.nst),opt_model.nlunsp);
        y_lag = [y_lag(:,2:end) y(opt_model.nlunsp:end,1:opt_model.nsrf) ];
        %         modSpec.xStationary0 = [y(opt_model.nlunsp-1,opt_model.nsrf+1:opt_model.nfct-opt_model.nst) y(opt_model.nlunsp-1,1:opt_model.nsrf)  ];
        y = [y_lag jOut.x(1:end,end-1:end)];
%         modSpec.se = VAR.stErrors(:,2:end);
%         if opt_model.zero_restrictions
%             modSpec.se(1:opt_model.nstationaryurf,end-opt_model.nsrf+1:end)= 0.0001;
%         end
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
if isempty(opt_model.phi_prev1)==0
    modSpec.phi(1:opt_model.n_extra_macro+opt_model.n_small_macro,:)= 0;
    modSpec.phi(end-opt_model.nsrf-opt_model.nst+1:end,:)= 0;
    modSpec.phi(1:opt_model.n_extra_macro+opt_model.n_small_macro,1:size(opt_model.phi_prev1,1)-opt_model.nsrf-opt_model.nst) = opt_model.phi_prev1(1:opt_model.n_extra_macro+opt_model.n_small_macro,1:size(opt_model.phi_prev1,1)-opt_model.nsrf-opt_model.nst);
    modSpec.phi(1:opt_model.n_extra_macro+opt_model.n_small_macro,end-opt_model.nsrf-opt_model.nst+1:end) = opt_model.phi_prev1(1:opt_model.n_extra_macro+opt_model.n_small_macro,end-opt_model.nsrf-opt_model.nst+1:end);
    modSpec.phi(end-opt_model.nsrf-opt_model.nst+1:end,1:size(opt_model.phi_prev1,1)-opt_model.nsrf-opt_model.nst) = opt_model.phi_prev1(end-opt_model.nsrf-opt_model.nst+1:end,1:size(opt_model.phi_prev1,1)-opt_model.nsrf-opt_model.nst);
    modSpec.phi(end-opt_model.nsrf-opt_model.nst+1:end,end-opt_model.nsrf-opt_model.nst+1:end) = opt_model.phi_prev1(end-opt_model.nsrf-opt_model.nst+1:end,end-opt_model.nsrf-opt_model.nst+1:end);
end
modSpec.n_extra_macro =opt_model.n_extra_macro;
modSpec.phi_constraint = zeros(opt_model.n_extra_macro,opt_model.n_extra_macro+opt_model.n_small_macro);
modSpec.phi_constraint(:,opt_model.n_extra_macro+1:end) = 0;
modSpec.phi_constraint = [repmat(modSpec.phi_constraint,1,opt_model.nlunsp) zeros(opt_model.n_extra_macro,opt_model.nsrf)];
% modSpec.phi(opt_model.n_extra_macro+1:opt_model.n_extra_macro+opt_model.n_small_macro,...
%     modSpec.phi_constraint(1,:)>0) =...
%     jOut.prms.phi(1:opt_model.n_small_macro,1:end-opt_model.nst);
% modSpec.phi(opt_model.n_extra_macro+1:opt_model.n_extra_macro+opt_model.n_small_macro,...
%     modSpec.phi_constraint(1,:)==0) = 0;
modSpec.sigStTrends = diag(jOut.prms.sig(end-1:end,end-1:end));
modSpec.xStTrends0 = jOut.prms.x0(end-1:end);
modSpec.mu = modSpec.mu;
modSpec.mu_lr = modSpec.mu_lr;
modSpec.xStationary0 = y_lag(1,:)';
modSpec.xStationary0(1:end-(opt_model.nurf  - opt_model.nst+opt_model.nsrf),:) = modSpec.xStationary0(opt_model.nurf  - opt_model.nst+1:end-opt_model.nsrf,:);

modSpec.betarr(1) = jOut.prms.aMeas(end,1);
modSpec.betarr(2) = jOut.prms.bMeas(end,end);
%% ------------------- Model specifications -------------------------- %%
modSpec.n_stat_lagged_urf = opt_model.nurf  - opt_model.nst;

modSpec.n_stat_f = opt_model.nurf  - opt_model.nst+opt_model.nsrf;
modSpec.lags      = opt_model.nlunsp;
modSpec.oneLag    = opt_model.nsrf;
modSpec.statStationaryNoLags     = opt_model.nsrf+opt_model.nurf- opt_model.nst;        % total number of measured variables with error (exluding the yields)
modSpec.n_stat_urf      = opt_model.nurf;     % total number of measured variables with error (exluding the yields)
modSpec.optim.model     = 2; %
modSpec.measVarNoError  = opt_model.n_stat_lagged_urf*opt_model.nlunsp + opt_model.nsrf +opt_model.nst;        % total number of measured variables without error
modSpec.measVarFree     = 0;        % total number of measured variables with error (exluding the yields)
% modSpec.measVarFree     = 5;        % total number of measured variables with error (exluding the yields)
modSpec.measVar         = modSpec.measVarFree+modSpec.measVarNoError;       % total number of measured variables
modSpec.stateVar        = opt_model.n_stat_lagged_urf*opt_model.nlunsp + opt_model.nsrf +opt_model.nst;        % total number of state variables
modSpec.untitVar        = opt_model.nst;        % total number of latent variables with unit root
modSpec.statVar         = modSpec.stateVar - modSpec.untitVar;    % total number of stationary latent variables
modSpec.rating          = 0;        % number of corporate rating classes
modSpec.measFlex        = 0;
modSpec.abpower         = 0;
modSpec.riccatiDiff     = 1e-4;
modSpec.riccatiCount    = 1000;
modSpec.stationary_rFactors    = opt_model.stationary_rFactors;
modSpec.block_order    = opt_model.block_order;
modSpec.tv = opt_model.tv_full;
modSpec.tv_estimate = opt_model.tv_full_estimate;
% [out] = testvar(modSpec.mu, modSpec.phi, modSpec.sig, diag(modSpec.sigStTrends), modSpec,modSpec.tv)         ;
% % outVar = varanalysis(jOut.prms.mu,jOut.prms.phi,jOut.prms.sig,...
% %     jOut.prms.sig,[],[],[],120,120,[0 1 0],indicator);
% outVar = varanalysis(out.mu,out.phi,out.sig,...
%     [],[],out.phi,[],120,120,[0 1 0],[]);
% % modSpec.phi
% % for nn = 1:size(out.phi,1)
% %     figure
% %     for n = 1:size(out.sig,1)
% %         subplot(ceil(size(out.phi,1)/3),3,n)
% %         plot(squeeze(permute(outVar.xImpResp(n,nn,:),[3 2 1]))); % see function "riskpremia.m" for details
% %         line('XData', xlim, 'YData', [0 0],'Color',[0.4 0.4 0.4]); % 'Color'=[0.4 0.4 0.4]=grey for line at 0
% %     end
% % end
% close all 
 
% return
%% Data
% mdsp.betarr(1);

par = setpriorsStateEq(modSpec);
x0 = par.vec.est;
jXOpt = x0;
jOut = lnposteriorcointegration(jXOpt,par.vec.bayes, par.vec.full, ...
    par.vec.trsf,par.vec.est2full, par.dim,par.full,modSpec,y);
out.prms = jOut.prms; 
out.parVec = par;
out.prms.mu_lr = modSpec.mu_lr;
out.x = jOut.x;
out.penalty.varb = modSpec.varb;
out.penalty.jphi1 = jphi1;
out.prms.betarr = modSpec.betarr;

% modSpec.varb = modSpec.varb'*(1./modSpec.varb);
out.penalty.lambda = modSpec.lambda;
out.penalty.lambda1 = modSpec.lambda1;
out.penalty.xsi =  modSpec.xsi;
out.penalty.priorb = modSpec.priorb;
out.penalty.Lambda = Lambda;
out.penalty.B_0    = B_0;
out.penalty.B_00   = B_00;
out.penalty.jPhi   = jphi; 
 


return
%% Simulation

%% Set up the seed

job  = 1;
% jobName = 'test';
results.Seed =  100*sum(clock);
rand('twister',results.Seed)
randn('state',results.Seed)

% try opt_model.xOpt2;
%     par.vec.full(par.vec.est2full)  =   opt_model.xOpt2;
%     par.vec.est =   opt_model.xOpt2;
% catch
par.vec.full(par.vec.est2full)  =   par.vec.est;
% end

% load mode
% ----------- Perform the Sa optimization --------------------------

% 1) Run the simulating annealing n-times to get a good initial value
x0 = par.vec.est;
jXOpt = x0;
% % % x0 = xMode;
% % % jXOpt= par.vec.est;
% % results.optFSa   = Inf;
% % results.optXSa   = x0;
% % for j = 1:1
% %     accept = [];
% %     lnPostTry = Inf;
% %     lnPostTry0 = lnPostTry;
% %     %     load test
% %
% %     %     for jj = 1:2
% %     %         kk = 0;
% %     %         if jj == 1
% %     %             while (lnPostTry > 1e+16)
% %     %                 jXStart        = x0 + kk*max(sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
% %     %                 jXStart((par.vec.bayes(:,1)==5)) = ...
% %     %                     x0(par.vec.bayes(:,1)==5) +  ...
% %     %                     kk*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
% %     %                     ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
% %     %                 lnPdf       = lnposteriorcointegration(jXStart,par.vec.bayes, par.vec.full, ...
% %     %                     par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y);
% %     %                 lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik);
% %     %                 if (lnPostTry > 1e+16)
% %     %                     kk = 0.1;
% %     %                 end
% %     %             end
% %     %         end
% %     jjStart = [];
% %     jjLnPdf = [];
% %     jjjStart = [];
% %     jjjLnPdf =  [];
% %     totDraws = 10000;
% %     burnDraws = 10;
% %     storeDraws = 10;
% %     for jjj = 1:totDraws
% %         while (lnPostTry > 1e+16)
% %             if jjj<burnDraws+1
% %                 jXStart        = x0 + .0001*max(sqrt((par.vec.bayes(:,3))),0.001).*randn(numel(x0),1);
% %                 jXStart((par.vec.bayes(:,1)==5)) = ...
% %                     x0(par.vec.bayes(:,1)==5) +  ...
% %                     .001*rand(numel((par.vec.bayes(par.vec.bayes(:,1)==5))),1).* ...
% %                     ((par.vec.bayes((par.vec.bayes(:,1)==5),3))-(par.vec.bayes((par.vec.bayes(:,1)==5),2)))/sqrt(12);
% %                 if jjj==burnDraws
% %                     sdtprms0 =  .001*max(sqrt((par.vec.bayes(:,3))),0.001);
% %                     sdtprms = sdtprms0;
% %                     optionsPs = optimoptions('patternsearch','Display','iter','PlotFcn',{@psplotbestf,@psplotbestx},'PollMethod','gpspositivebasis2n','MeshContractionFactor',.001/1,'MeshExpansionFactor',1+.05/1,...
% %                         'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',1000*numel(jXStart),'MaxIterations',ceil(10*numel(jXStart)),'InitialMeshSize',.1/1^2);
% %                     [jXStart,jjFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %                         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %                         par.vec.lwBd,par.vec.upBd),x0,[],[],[],[],[],[],[],optionsPs);
% %
% %                 end
% %             else
% %
% %                 jXStart        = x0 +  sdtprms.*random('T',100,1,size(x0,1),1)';
% %
% %             end%                 tic
% %
% %
% %             lnPdf       = lnposteriorcointegration(jXStart,par.vec.bayes, par.vec.full, ...
% %                 par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y);
% %             %                 toc
% %             lnPostTry  = (lnPdf.lnPriors + lnPdf.lnLik);
% %
% %         end
% %         %         jjStart = [jjStart jXStart];
% %         %         jjLnPdf = [jjLnPdf lnPostTry];
% %         %         if jjj>1
% %         if jjj<burnDraws+1
% %             jAccept = (lnPostTry < lnPostTry0);
% %         else
% %             jAccept = (log(rand) < -lnPostTry + lnPostTry0)|| (lnPostTry < lnPostTry0);
% %             if jjj >burnDraws
% %                 if floor(jjj/storeDraws) == jjj/storeDraws
% %                     jjjStart = [jjjStart x0];
% %                     jjjLnPdf = [jjjLnPdf lnPostTry0];
% %                 end
% %
% %             end
% %         end
% %         jLuck = rand>1;
% %         accept = [accept  jAccept||jLuck];
% %         if jAccept||jLuck%lnPostTry < min(jjLnPdf(1:end-1))
% %             x0 = jXStart;
% %             lnPostTry0 = lnPostTry;
% %         end
% %         jjStart = [jjStart x0];
% %         jjLnPdf = [jjLnPdf lnPostTry0];
% %         if lnPostTry<=min(jjLnPdf)
% %             lnMode = lnPostTry;
% %             xMode = jXStart;
% %         end
% %         if floor(jjj/burnDraws) == jjj/burnDraws
% %             sum(accept(end-(burnDraws-1):end))/burnDraws
% %             if sum(accept(end-(burnDraws-1):end))/burnDraws<.20
% %                 sdtprms = .01*sdtprms0 + .5*sdtprms +  .49*.01*std(jjStart(:,end-(burnDraws-1):end)')';
% %             elseif sum(accept(end-(burnDraws-1):end))/burnDraws>.40
% %                 sdtprms = .01*sdtprms0 + sdtprms + .15*.01*std(jjStart(:,end-(burnDraws-1):end)')';
% %             end
% %             jjStart = [];
% %             jjLnPdf = [];
% %         end
% %
% %         %         end
% %         lnPostTry= Inf;
% %     end
% %     jXStart= xMode;
% %     jjXOpt= xMode;
% %
% %
% %
% %     % Run the simulating annealing to get a good initial value of the chain
% %     % Most important parameter setting for the SA
% %     %     jXStart = best;
% %     saOpt.saStep    = sdtprms; %max(min(1*std(jjStart(:,end-5000:end)')',.015),.00001);
% %     saOpt.saStep    =  saOpt.saStep./(par.vec.upBd-par.vec.lwBd);
% %     saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
% %     saOpt.dgYini    = 0.1; %min(sqrt(std(jjLnPdf(end-1000:end))),100);     % Initial average variation of the likelihood function
% %     saOpt.nMax      = numel(jXStart)*opt_model.sa_first_vecm;   % Max numer of initial iterations
% %     saOpt.xTransf   = 1;      % = 1, means: Map the parameters to the [-1,+1] support
% %
% %     %     saOpt.saStep    = .01/jj^4;
% %     %     saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
% %     %     saOpt.dgYini    = 10/jj^4;     % Initial average variation of the likelihood function
% %     %     saOpt.nMax      = jj*opt_model.sa_first_vecm*numel(jXStart);  % Max numer of initial iterations
% %     %     saOpt.xTransf   = 1;      % = 1, means: Map the parameters to the [-1,+1] support
% %     % = 0, means: Perform a simple random walk
% %     % around the current paremeters values
% %     saOpt.nTemp1    = 5;      % Adjust the temperature if a lower value of
% %     % the posterior has been accepted saOpt.nTemp1*numel(parameter vector)
% %     saOpt.nTemp2    = 20;      % Adjust the temperature if the number of trials
% %     % have exceeded saOpt.nTemp2*numel
% %     saOpt.extStp    = 2;   % (Up) Step vector adjustment: increase the step size for the
% %     % k-th parameter if the number of accepted movements
% %     % at the current temperature level exceed saOpt.ratMax * numb. Movements
% %     saOpt.shrStp    = .5;    % (Down) Step vector adjustment decrease the step size for the
% %     % k-th parameter if the number of accepted movements
% %     % at the current temperature level is below saOpt.ratMin * numb. Movements
% %     saOpt.ratMax    = .2;
% %     saOpt.ratMin    = .05;
% %     saOpt.xSubs     = .02;   % at each step move only saOpt.xSubs*numel(parameter vector)
% %     saOpt.tempAdjMin = .15;   % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
% %     saOpt.tempAdjMax = .90;   % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
% %     saOpt.Dir       = job;
% %     optionsPs = optimoptions('patternsearch','Display','iter','PlotFcn',{@psplotbestf,@psplotbestx},'PollMethod','gpspositivebasis2n','MeshContractionFactor',.001/1,'MeshExpansionFactor',1+.01/1,...
% %         'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',1000*numel(jXStart),'MaxIterations',ceil(10*numel(jXStart)),'InitialMeshSize',.1/1^2);
% %     [jjXOpt,jjFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %         par.vec.lwBd,par.vec.upBd),jjXOpt,[],[],[],[],[],[],[],optionsPs);
% %     %         [jjXOpt  jjFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %     %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %     %         par.vec.lwBd,par.vec.upBd),...
% %     %         jjXOpt,optimset(...
% %     %         'Display','iter','FinDiffType','central',...
% %     %         'MaxFunEvals', 1000*opt_model.fminunc_second_vecm,...
% %     %         'MaxIter', 100*opt_model.fminunc_second_vecm,...
% %     %         'TolFun', 1.0000e-08,...
% %     %         'TolX', 1.0000e-18,'PlotFcns',{@optimplotx,@optimplotfval}));
% %     [jjXOpt  jjFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
% %         jjXOpt,par.vec.lwBd,par.vec.upBd,saOpt);
% %
% %     %         optionsGa = optimoptions('ga','InitialPopulation',jXStart','Display','iter','MaxGenerations',numel(jXStart));
% %     [jjXOpt  jjFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %         par.vec.lwBd,par.vec.upBd),...
% %         jjXOpt,optimset(...
% %         'Display','iter','FinDiffType','central',...
% %         'MaxFunEvals', 100*opt_model.fminunc_second_vecm,...
% %         'MaxIter', 10*opt_model.fminunc_second_vecm,...
% %         'TolFun', 1.0000e-08,...
% %         'TolX', 1.0000e-18,'PlotFcns',{@optimplotx,@optimplotfval}));
% %     %     [jjXOpt,jjFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %     %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %     %         par.vec.lwBd,par.vec.upBd),jjXOpt,[],[],[],[],[],[],[],optionsPs);
% %     close all
% %     if results.optFSa > jjFSa % Update the best point if necessary
% %         results.optFSa   = jjFSa;
% %         results.optXSa   = jjXOpt;
% %         jXStart = jjXOpt;
% %     end
% %     %     [jjXOpt  jjFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %     %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %     %         par.vec.lwBd,par.vec.upBd),...
% %     %         jjXOpt,optimset(...
% %     %         'Display','iter','FinDiffType','central',...
% %     %         'MaxFunEvals', 1000*opt_model.fminunc_second_vecm,...
% %     %         'MaxIter',  1000*opt_model.fminunc_second_vecm,...
% %     %         'TolFun', 1.0000e-18,...
% %     %         'TolX', 1.0000e-18,'PlotFcns',{@optimplotx,@optimplotfval}));
% %
% %     close all
% %     if results.optFSa > jjFSa % Update the best point if necessary
% %         results.optFSa   = jjFSa;
% %         results.optXSa   = jjXOpt;
% %         jXStart = jjXOpt;
% %     end
% %     jjFSa
% %
% %     %     end
% %     jXStart = jjXOpt;
% %     jXOpt = jXStart;
% %     % Run the simulating annealing to get a good initial value of the chain
% %     % Most important parameter setting for the SA
% %     %     jXStart = best;
% %     saOpt.saStep    = sdtprms;
% %     saOpt.blocks    = [1:numel(par.vec.est)];   % Optimize over all the parameters
% %     saOpt.dgYini    = .001;     % Initial average variation of the likelihood function
% %     saOpt.nMax      = opt_model.sa_first_vecm*numel(jXStart);   % Max numer of initial iterations
% %     saOpt.xTransf   = 0;      % = 1, means: Map the parameters to the [-1,+1] support
% %     % = 0, means: Perform a simple random walk
% %     % around the current paremeters values
% %     saOpt.nTemp1    = 5;      % Adjust the temperature if a lower value of
% %     % the posterior has been accepted saOpt.nTemp1*numel(parameter vector)
% %     saOpt.nTemp2    = 20;      % Adjust the temperature if the number of trials
% %     % have exceeded saOpt.nTemp2*numel
% %     saOpt.extStp    = 2;   % (Up) Step vector adjustment: increase the step size for the
% %     % k-th parameter if the number of accepted movements
% %     % at the current temperature level exceed saOpt.ratMax * numb. Movements
% %     saOpt.shrStp    = .5;    % (Down) Step vector adjustment decrease the step size for the
% %     % k-th parameter if the number of accepted movements
% %     % at the current temperature level is below saOpt.ratMin * numb. Movements
% %     saOpt.ratMax    = .2;
% %     saOpt.ratMin    = .05;
% %     saOpt.xSubs     = .005;   % at each step move only saOpt.xSubs*numel(parameter vector)
% %     saOpt.tempAdjMin = .15;   % Lower bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMin
% %     saOpt.tempAdjMax = .90;   % Upper bound for the temperature adjustment is T-Lb = t(old)*saOpt.tempAdjMax
% %     saOpt.Dir       = job;
% %     %     saOpt.Partial   = SaDirPartial1;
% %     %     Run the SA
% %     %     tic
% %     optionsSa = saoptimset('PlotFcns',{@saplotbestx,...
% %         @saplotbestf,@saplotx,@saplotf},'MaxIter',10*numel(jXStart),'InitialTemperature',1*ones(numel(jXStart),1));
% %     %       ,'ReannealInterval',2*numel(jXStart),'TemperatureFcn',@temperatureboltz,'AnnealingFcn',@annealingboltz
% %     % optionsPs = optimoptions('patternsearch','Display','iter','MeshContractionFactor',.75,'MeshExpansionFactor',1.25,'MeshRotate','on','UseParallel',1,'MaxFunctionEvaluations',50000*numel(jXStart),'MaxIterations',10000*numel(jXStart));
% %     % optionsPs = optimoptions('patternsearch','Display','iter','Cache','on','MeshContractionFactor',.75,'MeshExpansionFactor',1.5,'MeshRotate','on',...
% %     %     'UseCompletePoll',true,'UseCompleteSearch',true,'MaxFunctionEvaluations',100*numel(jXStart),'MaxIterations',10*numel(jXStart),'InitialMeshSize',.1,'PlotFcn',{'psplotbestf','psplotbestx'});
% %
% %     %     [jXOpt,jFSa]  = patternsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %     %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %     %         par.vec.lwBd,par.vec.upBd),jXStart,[],[],[],[],[],[],[],optionsPs);
% %     % close all
% %     [jXOpt,jFSa]  = simulannealbnd(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %         par.vec.lwBd,par.vec.upBd),jXOpt,par.vec.lwBd,par.vec.upBd,optionsSa);
% %     close all
% %     [jXOpt  jFSa stpMSt] = sacoint(@(x)lnposteriorcointegration(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y),...
% %         jXOpt,par.vec.lwBd,par.vec.upBd,saOpt);
% %     %     toc
% %     %     Save the preliminary results
% %     if results.optFSa > jFSa % Update the best point if necessary
% %         results.optFSa   = jFSa;
% %         results.optXSa   = jXOpt;
% %         results.modSpecCoint   = modSpec;
% %     end
% %     results.jOptimum(:,j) = jXOpt;
% %     results.jLnLik(:,j)   = jFSa;
% %     [jXOpt  jFSa] = fminsearch(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %         par.vec.lwBd,par.vec.upBd),...
% %         jXOpt,optimset(...
% %         'Display','iter',...
% %         'MaxFunEvals', 100*opt_model.fminunc_second_vecm,...
% %         'MaxIter', 10*opt_model.fminsearch_second_vecm,...
% %         'TolFun', 1.0000e-04,...
% %         'TolX', 1.0000e-08,...
% %         'FunValCheck', 'on',...
% %         'DiffMaxChange',2e+1,...
% %         'DiffMinChange',1e-7));
% %     results.jOptimum(:,j) = jXOpt;
% %     results.jLnLik(:,j)   = jFSa;
% %     if results.optFSa > jFSa % Update the best point if necessary
% %         results.optFSa   = jFSa;
% %         results.optXSa   = jXOpt;
% %         results.modSpecCoint   = modSpec;
% %     end
% %
% %     [jXOpt  jFSa] = fminunc(@(x)simplexlnlikehoodcoint(x,par.vec.bayes, par.vec.full, ...
% %         par.vec.trsf, par.vec.est2full, par.dim, par.full,modSpec,y,...
% %         par.vec.lwBd,par.vec.upBd),...
% %         jXOpt,optimset(...
% %         'Display','iter',...
% %         'MaxFunEvals', 100*opt_model.fminunc_second_vecm,...
% %         'MaxIter', 10*opt_model.fminunc_second_vecm,...
% %         'TolFun', 1.0000e-04,...
% %         'TolX', 1.0000e-08));
% %     results.jOptimum(:,j) = jXOpt;
% %     results.jLnLik(:,j)   = jFSa;
% %     if results.optFSa > jFSa % Update the best point if necessary
% %         results.optFSa   = jFSa;
% %         results.optXSa   = jXOpt;
% %         results.modSpecCoint   = modSpec;
% %     end
% % end
% jXOpt = jXOpt;


% out.xOpt =  results.optXSa ;
%  out.yErr = jOut.yErr;
% out.xErr = jOut.xErr;
% indicator = [ones(modSpec.n_stat_urf,1);zeros(modSpec.statVar-m odSpec.n_stat_urf,1);ones(modSpec.untitVar,1);];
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
