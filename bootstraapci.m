% function out = bootstraapgraphsandci(in, )
clear
close all
clc
load('countries.mat')
addpath(genpath('estimation'))
addpath(genpath('directories'))


load(['dataYieldsSept2020Full.mat']);
countries = fieldnames(data);
clear data   

countriesSelected = [1:3 5:6 9:13 17 20 22:24]; 
% countriesSelected = [27 28]; 
for cc = countriesSelected 
     cc 
%      Bootstraap1Lasso0
    load([pwd,'/estimation/Bootstraap1Lasso0/',countries{cc},'.mat'])
    %     options.mdl.varDecompHor                  = 1;                 % variance decomposition horizon for graphs
    %     options.mdl.zeroRestrictions              = 0;                  % 0: no zero restrictions; 1: zero restrictions so that country-specific variables do not enter in equations of common and non-fundamental factors; 2: idem as 1 and cross-coefficients of principal components from same dataset is 0
    out.options.simul.wantHistDecomp = 0; % 1: to perform historical decompositions, 0 otherwise
    out.options.simul.wantIRF        = 0; % 1: to simulate impulse response functions, 0 otherwise
    out.options.simul.wantVarDecomp  = 0; % 1: to perform variance decomposition analysis, 0 otherwise
    
    % Options figures (options.fig) -------------------------------------------
    out.options.fig.wantFigures      = 0; % applies to anything but not IRF. 1: to plot figures, 0: otherwise
    out.options.fig.wantFiguresIRF   = 0; % applies only to IRF. 1: to plot IRF figures, 0: otherwise
    out.options.fig.wantFiguresSaved = 0; % 1: to save figures, 0: otherwise
    
     in = out;
    clear out
    in.options.bootstrap.quantilesFull = [0.025 0.165 0.5 0.835 0.975];
    in.options.mdl.IRFHor = 24;
    in.options.simul.wantIRF = 1;
    nDraws = size(in.bootstrap,2);
    % in = in.bootstrap;
    c_p    = zeros([size(in.step2Joint.c_p),nDraws]);
    phi_p  = zeros([size(in.step2Joint.phi_p),nDraws]);
    sig_p  = zeros([size(in.step2Joint.sig_p),nDraws]);
    sig_q  = zeros([size(in.step2Joint.sig_q),nDraws]);
    c_q    = zeros([size(in.step2Joint.c_q),nDraws]);
    phi_q  = zeros([size(in.step2Joint.phi_q),nDraws]);
    rho_0  = zeros([size(in.step2Joint.rho_0),nDraws]);
    rho_1  = zeros([size(in.step2Joint.rho_1),nDraws]);
    riskPremia  = zeros([size(in.analysis.riskPremia),nDraws]); % [Time, Maturities, Holding Period, Term structures, Draws]
    
    
    % Output construction and storing -----------------------------------------
    for j = 1:nDraws
        
        c_p(:,:,j)    = in.bootstrap{1,j}.step2Joint.c_p;
        
        phi_p(:,:,j)  = in.bootstrap{1,j}.step2Joint.phi_p;
        sig_p(:,:,j)  = in.bootstrap{1,j}.step2Joint.sig_p;
        sig_q(:,:,j)  = in.bootstrap{1,j}.step2Joint.sig_q;
        c_q(:,:,j)    = in.bootstrap{1,j}.step2Joint.c_q;
        phi_q(:,:,j)  = in.bootstrap{1,j}.step2Joint.phi_q;
        rho_0(:,:,j)  = in.bootstrap{1,j}.step2Joint.rho_0;
        rho_1(:,:,j)  = in.bootstrap{1,j}.step2Joint.rho_1;
        % Re-defining "bootstrap" for outputconstruction if bootstrap was
        
        % outputconstruction
        [jLoadings, jAnalysis] = outputconstruction([in.bootstrap{1, j}.X(:,end-in.options.mdl.nsrf+1:end) in.bootstrap{1, j}.X(:,1:end-in.options.mdl.nsrf) ],in.bootstrap{1, j}.X(:,end-in.options.mdl.nsrf+1:end) ,in.bootstrap{1,j}.Y,[],[],in.bootstrap{1,j},in.options);
        riskFactorsIRFCum(:,:,:,j) = jAnalysis.varAnalysis.lev{1}.riskFactorsIRFCum;     % storing "bootstrapped" IRF for factors
        riskFactorsIRF(:,:,:,j) = jAnalysis.varAnalysis.lev{1}.riskFactorsIRF;     % storing "bootstrapped" IRF for factors
         
        for nn = 1:in.options.mdl.nfct
            for n = 1:in.options.mdl.nmat
                yieldsIRFCum.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.lev{1}.yieldsIRFCum(n,nn,:);          % storing "bootstrapped" IRF for yields
                TPIRFCum.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.TP.lev{1,1}.yieldsIRFCum(n,nn,:);
                ECIRFCum.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.EC.lev{1,1}.yieldsIRFCum(n,nn,:);
                yieldsIRF.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.lev{1}.yieldsIRF(n,nn,:);          % storing "bootstrapped" IRF for yields
                TPIRF.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.TP.lev{1,1}.yieldsIRF(n,nn,:);
                ECIRF.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.EC.lev{1,1}.yieldsIRF(n,nn,:);
            end
        end
        riskPremia(:,:,j) = jAnalysis.riskPremia; % storing "bootstrapped" risk premia
        for i = 1:size(in.options.riskPremia.holdingPeriod,2)
            for jj = 1:in.options.mdl.nts
                for nn = 1:in.options.mdl.nfct
                    for n = 1:in.options.mdl.nmat
                        if in.options.mdl.mat(n)*in.options.mdl.freq>in.options.riskPremia.holdingPeriod(i)
                            riskPremiaIRFCum.hold{i}.nts{jj}.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.riskPremia.lev{i,jj}.yieldsIRFCum(n,nn,:);
                            riskPremiaIRF.hold{i}.nts{jj}.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.riskPremia.lev{i,jj}.yieldsIRF(n,nn,:);
                        end
                    end
                end
            end
        end
    end
    
    % Compute quantiles -------------------------------------------------------
    % Parameter estimates
    quant.c_p    = quantile(c_p,in.options.bootstrap.quantilesFull,3);
    quant.phi_p  = quantile(phi_p,in.options.bootstrap.quantilesFull,3);
    quant.sig_p  = quantile(sig_p,in.options.bootstrap.quantilesFull,3);
    quant.sig_q  = quantile(sig_q,in.options.bootstrap.quantilesFull,3);
    quant.c_q    = quantile(c_q,in.options.bootstrap.quantilesFull,3);
    quant.phi_q  = quantile(phi_q,in.options.bootstrap.quantilesFull,3);
    quant.rho_0  = quantile(rho_0,in.options.bootstrap.quantilesFull,3);
    quant.rho_1  = quantile(rho_1,in.options.bootstrap.quantilesFull,3);
    
    
    % Risk premia
    if in.options.riskPremia.wantRiskPremia % enter if want to compute risk premia
        %         quant.riskPremia  = quantile(riskPremia,in.options.bootstrap.quantilesFull,5);
        for i = 1:size(in.options.riskPremia.holdingPeriod,2)
            for jj = 1:in.options.mdl.nts
                for nn = 1:in.options.mdl.nfct
                    for n = 1:in.options.mdl.nmat
                        if in.options.mdl.mat(n)*in.options.mdl.freq>in.options.riskPremia.holdingPeriod(i)
                            quant.riskPremiaIRF.hold{i}.nts{jj}.nfct{nn}.nmat{n} = quantile(riskPremiaIRF.hold{i}.nts{jj}.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                            quant.riskPremiaIRFCum.hold{i}.nts{jj}.nfct{nn}.nmat{n} = quantile(riskPremiaIRFCum.hold{i}.nts{jj}.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                        end
                    end
                end
            end
        end
        
        
        for nn = 1:in.options.mdl.nfct
            for n = 1:in.options.mdl.nmat
                if in.options.mdl.mat(n)*in.options.mdl.freq>in.options.riskPremia.holdingPeriod(i)
                    quant.ECIRF.nfct{nn}.nmat{n} = quantile(ECIRF.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                    quant.TPIRF.nfct{nn}.nmat{n} = quantile(TPIRF.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                    quant.yieldsIRF.nfct{nn}.nmat{n} = quantile(yieldsIRF.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                    quant.ECIRFCum.nfct{nn}.nmat{n} = quantile(ECIRFCum.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                    quant.TPIRFCum.nfct{nn}.nmat{n} = quantile(TPIRFCum.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                    quant.yieldsIRFCum.nfct{nn}.nmat{n} = quantile(yieldsIRFCum.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
                end
            end
        end
    end
    
    % IRF with confidence bands at 16.5-th and 83.5-th quantiles
    for n = 1:in.options.mdl.nts
        quant.riskFactorsIRFCum  = quantile(riskFactorsIRFCum,in.options.bootstrap.quantilesFull,4);
        quant.riskFactorsIRF  = quantile(riskFactorsIRF,in.options.bootstrap.quantilesFull,4);
    end
%     load('noConstrQuantilesMacro','quantiles')
    quantiles.(countries{cc,1}) = quant;
    save('Quantiles24LagsLasso','quantiles')
    clear lev spr riskPremia quant
end



