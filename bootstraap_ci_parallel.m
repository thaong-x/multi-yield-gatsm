% function out = bootstraapgraphsandci(in, )
clear
close all
clc
%load(['dataYieldsSept2020Full.mat']);
%countries = fieldnames(data);
%clear data
addpath(genpath('estimation'))
addpath(genpath('directories'))
%countriesSelected = [1:3 5:6 10:13 17 20:24 27:29 30:31];

load(['dataYields2022Full.mat']);

countries = fieldnames(data);
clear data

% countriesSelected = [20 23 24 1:3 6 10 12 17];
% countriesSelected = [30];
% countriesSelected = [1:3 5:6 9:13 17:19 20:21 22:24 27:31];
% countriesSelected = [30 12 13 17 28];
% countriesSelected = [1:3 5:6 10:13 17 20:24 27:31];
countriesSelected = [1:3 5:6 9:12 20:24 36 39];
% countriesSelected = [30:31];
% model = 'Block_BootstraapFixed_to_1PC_0'; 
% model = 'Block_BootstraapFixed_to_1PC_1'; 
% model = 'Block_BootstraapOptimalPC_1'; 
model = 'Block_BootstraapOptimalPC_1'; 

boot_ind = 0;   
for jhp = [1 3 12] 
    for cc = countriesSelected
        cc
%         modelName = '/Block_BootstraapOptimalLags_12'; 
%         load([pwd,'/estimation/Bootstraap0Lags_12/',countries{cc},'.mat'])
%         inNoBoot = out;
%         load([pwd,'/estimation/Bootstraap1Lags_12/',countries{cc},'.mat'])
%         inNoBoot = out;
        load([pwd,'/estimation/',model,'/',countries{cc},'.mat'])
        
        %       load([pwd,'/estimation/Bootstraap1/',countries{cc},'.mat'])
        %      load([pwd,'/estimation/Bootstraap1Lasso0/',countries{cc},'.mat'])
        %     load([pwd,'/estimation/Bootstraap1Lasso0/Boot2000/',countries{cc},'.mat'])
        %     load([pwd,'/estimation/StructuralOilNewData/Latent/24Lags0/',countries{cc},'.mat'])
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
        in.options.mdl.IRFHor = 18;
        in.options.simul.wantIRF = 1;
        in.options.riskPremia.holdingPeriod = [jhp];
        in.options.riskPremia.wantRiskPremia = 1;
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
%         riskPremia  = zeros([size(inNoBoot.analysis.riskPremia),nDraws]); % [Time, Maturities, Holding Period, Term structures, Draws]
        
        jBootstraap = in.bootstrap;
        % Output construction and storing -----------------------------------------
                
%         if boot_ind == 1
%             for j = 1:nDraws
%                 jBootstraap{1, j}.X = jBootstraap{1, j}.X_indp;
%                 jBootstraap{1, j}.Y = jBootstraap{1, j}.Y_indp;
%                 jBootstraap{1, j}.step2Joint = jBootstraap{1, j}.step2Joint_indp;
%             end
%         end
        parfor j = 1:nDraws
            c_p(:,:,j)    = jBootstraap{1,j}.step2Joint.c_p;
            phi_p(:,:,j)  = jBootstraap{1,j}.step2Joint.phi_p;
            sig_p(:,:,j)  = jBootstraap{1,j}.step2Joint.sig_p;
            sig_q(:,:,j)  = jBootstraap{1,j}.step2Joint.sig_q;
            c_q(:,:,j)    = jBootstraap{1,j}.step2Joint.c_q;
            phi_q(:,:,j)  = jBootstraap{1,j}.step2Joint.phi_q;
            rho_0(:,:,j)  = jBootstraap{1,j}.step2Joint.rho_0;
            rho_1(:,:,j)  = jBootstraap{1,j}.step2Joint.rho_1;
%             jBootstraap{1,j}.BH = [];
            % Re-defining "bootstrap" for outputconstruction if bootstrap was
            % outputconstruction
            [~, jAnalysis{j}] = outputconstruction([jBootstraap{1, j}.X(:,end-in.options.mdl.nsrf+1:end) jBootstraap{1, j}.X(:,1:end-in.options.mdl.nsrf) ],jBootstraap{1, j}.X(:,end-in.options.mdl.nsrf+1:end) ,jBootstraap{1,j}.Y,[],[],jBootstraap{1,j},in.options);
        end
        clear jBootstraap
                % Parameter estimates
        quant.c_p    = quantile(c_p,in.options.bootstrap.quantilesFull,3);
        quant.phi_p  = quantile(phi_p,in.options.bootstrap.quantilesFull,3);
        quant.sig_p  = quantile(sig_p,in.options.bootstrap.quantilesFull,3);
        quant.sig_q  = quantile(sig_q,in.options.bootstrap.quantilesFull,3);
        quant.c_q    = quantile(c_q,in.options.bootstrap.quantilesFull,3);
        quant.phi_q  = quantile(phi_q,in.options.bootstrap.quantilesFull,3);
        quant.rho_0  = quantile(rho_0,in.options.bootstrap.quantilesFull,3);
        quant.rho_1  = quantile(rho_1,in.options.bootstrap.quantilesFull,3);
        clear c_p phi_p  sig_p c_q phi_q rho_0 rho_1
        tic
        for nn = 1:in.options.mdl.nfct
            for n = 1:in.options.mdl.nmat
                jYieldsIRFCum   = zeros(in.options.mdl.IRFHor,nDraws); 
                jTPIRFCum       = zeros(in.options.mdl.IRFHor,nDraws); 
                jECIRFCum       = zeros(in.options.mdl.IRFHor,nDraws); 
                jYieldsIRF      = zeros(in.options.mdl.IRFHor,nDraws); 
                jTPIRF          = zeros(in.options.mdl.IRFHor,nDraws); 
                jECIRF          = zeros(in.options.mdl.IRFHor,nDraws); 
                for j = 1:nDraws
                    jYieldsIRFCum(:,j)  = permute(jAnalysis{j}.varAnalysis.lev{1}.yieldsIRFCum(n,nn,:),[3 2 1]);          % storing "bootstrapped" IRF for yields
                    jTPIRFCum(:,j)      = permute(jAnalysis{j}.varAnalysis.TP.lev{1,1}.yieldsIRFCum(n,nn,:),[3 2 1]);
                    jECIRFCum(:,j)      = permute(jAnalysis{j}.varAnalysis.EC.lev{1,1}.yieldsIRFCum(n,nn,:),[3 2 1]); 
                    jYieldsIRF(:,j)     = permute(jAnalysis{j}.varAnalysis.lev{1}.yieldsIRF(n,nn,:),[3 2 1]);         % storing "bootstrapped" IRF for yields
                    jTPIRF(:,j)         = permute(jAnalysis{j}.varAnalysis.TP.lev{1,1}.yieldsIRF(n,nn,:),[3 2 1]); 
                    jECIRF(:,j)         = permute(jAnalysis{j}.varAnalysis.EC.lev{1,1}.yieldsIRF(n,nn,:),[3 2 1]);
                end
%                 yieldsIRFCum.nfct{nn}.nmat{n} = jYieldsIRFCum;          % storing "bootstrapped" IRF for yields
%                 TPIRFCum.nfct{nn}.nmat{n} = jTPIRFCum;
%                 ECIRFCum.nfct{nn}.nmat{n} = jECIRFCum;
%                 yieldsIRF.nfct{nn}.nmat{n} = jYieldsIRF;          % storing "bootstrapped" IRF for yields
%                 TPIRF.nfct{nn}.nmat{n} = jTPIRF;
%                 ECIRF.nfct{nn}.nmat{n} = jECIRF;
                if in.options.mdl.mat(n)*in.options.mdl.freq>jhp
                    quant.ECIRF.nfct{nn}.nmat{n} = quantile(jECIRF,in.options.bootstrap.quantilesFull,2);
                    quant.TPIRF.nfct{nn}.nmat{n} = quantile(jTPIRF,in.options.bootstrap.quantilesFull,2);
                    quant.yieldsIRF.nfct{nn}.nmat{n} = quantile(jYieldsIRF,in.options.bootstrap.quantilesFull,2);
                    quant.ECIRFCum.nfct{nn}.nmat{n} = quantile(jECIRFCum,in.options.bootstrap.quantilesFull,2);
                    quant.TPIRFCum.nfct{nn}.nmat{n} = quantile(jTPIRFCum,in.options.bootstrap.quantilesFull,2);
                    quant.yieldsIRFCum.nfct{nn}.nmat{n} = quantile(jYieldsIRFCum,in.options.bootstrap.quantilesFull,2);
                end
                
            end
        end
        toc
        for i = 1:size(in.options.riskPremia.holdingPeriod,2)
            for jj = 1:in.options.mdl.nts
                for nn = 1:in.options.mdl.nfct
                    for n = 1:in.options.mdl.nmat
                        if in.options.mdl.mat(n)*in.options.mdl.freq>in.options.riskPremia.holdingPeriod(i)
                            jRiskPremiaIRFCum  = zeros(in.options.mdl.IRFHor,nDraws); 
                            jRiskPremiaIRF     = zeros(in.options.mdl.IRFHor,nDraws);
                            for j = 1:nDraws
                                jRiskPremiaIRFCum(:,j)  = permute(jAnalysis{j}.varAnalysis.riskPremia.lev{i,jj}.yieldsIRFCum(n,nn,:),[3 2 1]); 
                                jRiskPremiaIRF(:,j)     = permute(jAnalysis{j}.varAnalysis.riskPremia.lev{i,jj}.yieldsIRF(n,nn,:),[3 2 1]);
                            end
                            riskPremiaIRFCum.hold{i}.nts{jj}.nfct{nn}.nmat{n} = jRiskPremiaIRFCum;
                            riskPremiaIRF.hold{i}.nts{jj}.nfct{nn}.nmat{n} = jRiskPremiaIRF;
                        end
                    end
                end
            end
        end
        clear jRiskPremiaIRFCum jRiskPremiaIRF
        for j = 1:nDraws
            jRiskPremia(:,:,j)          = jAnalysis{j}.riskPremia; % storing "bootstrapped" risk premia
            jRiskFactorsIRFCum(:,:,:,j) = jAnalysis{j}.varAnalysis.lev{1}.riskFactorsIRFCum;     % storing "bootstrapped" IRF for factors
            jRiskFactorsIRF(:,:,:,j)    = jAnalysis{j}.varAnalysis.lev{1}.riskFactorsIRF;     % storing "bootstrapped" IRF for factors
        end 
        riskPremia          = jRiskPremia; % storing "bootstrapped" risk premia
        riskFactorsIRFCum   = jRiskFactorsIRFCum;     % storing "bootstrapped" IRF for factors
        riskFactorsIRF      = jRiskFactorsIRF;     % storing "bootstrapped" IRF for factors
        clear jRiskPremia jRiskFactorsIRFCum jRiskFactorsIRF jAnalysis
        % Compute quantiles -------------------------------------------------------

        
        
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
            
            
%             for nn = 1:in.options.mdl.nfct
%                 for n = 1:in.options.mdl.nmat
%                     if in.options.mdl.mat(n)*in.options.mdl.freq>in.options.riskPremia.holdingPeriod(i)
%                         quant.ECIRF.nfct{nn}.nmat{n} = quantile(ECIRF.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
%                         quant.TPIRF.nfct{nn}.nmat{n} = quantile(TPIRF.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
%                         quant.yieldsIRF.nfct{nn}.nmat{n} = quantile(yieldsIRF.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
%                         quant.ECIRFCum.nfct{nn}.nmat{n} = quantile(ECIRFCum.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
%                         quant.TPIRFCum.nfct{nn}.nmat{n} = quantile(TPIRFCum.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
%                         quant.yieldsIRFCum.nfct{nn}.nmat{n} = quantile(yieldsIRFCum.nfct{nn}.nmat{n},in.options.bootstrap.quantilesFull,2);
%                     end
%                 end
%             end
        end
        
        % IRF with confidence bands at 16.5-th and 83.5-th quantiles
        for n = 1:in.options.mdl.nts
            quant.riskFactorsIRFCum  = quantile(riskFactorsIRFCum,in.options.bootstrap.quantilesFull,4);
            quant.riskFactorsIRF  = quantile(riskFactorsIRF,in.options.bootstrap.quantilesFull,4);
        end
        try
            load([model,'_HP_',num2str(jhp)],'quantiles')
        catch
            disp('first_quantiles_saved')
        end
        quantiles.(countries{cc,1}) = quant;
        %     save('QuantilesLatent12Lags_12m_fast','quantiles')
        save([model,'_HP_',num2str(jhp)],'quantiles')

        clear lev spr riskPremia quant
    end
    clear quantiles
end



