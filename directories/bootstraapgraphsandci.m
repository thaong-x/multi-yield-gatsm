% function out = bootstraapgraphsandci(in, )
clear
close all
clc
load('countries.mat')
selectedCountries = [1,2,4,5,6,7,10,11,12,14,15,16,17,18,19];
addpath(genpath('bootstraap'))
  
------------------- 
for cc = [1,2,4,5,6,7,10,11,12,14,15,16,17,18,19]
    load([countries{cc},'.mat'])
    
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
        for n = 1:in.options.mdl.nts
            if in.options.simul.wantIRF
                lev{n}.yieldsIRF(:,:,:,j)      = jAnalysis.varAnalysis.lev{n}.yieldsIRF;          % storing "bootstrapped" IRF for yields
                lev{n}.riskFactorsIRF(:,:,:,j) = jAnalysis.varAnalysis.lev{n}.riskFactorsIRF;     % storing "bootstrapped" IRF for factors
            end
        end
        
        if in.options.riskPremia.wantRiskPremia
            for nn = 1:in.options.mdl.nfct
                for n = 1:in.options.mdl.nmat
                    TPIRF.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.TP.lev{1,1}.yieldsIRF(n,nn);
                    ECIRF.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.EC.lev{1,1}.yieldsIRF(n,nn);
                end
            end
            riskPremia(:,:,j) = jAnalysis.riskPremia; % storing "bootstrapped" risk premia
            for i = 1:size(in.options.riskPremia.holdingPeriod,2)
                for jj = 1:in.options.mdl.nts
                    for nn = 1:in.options.mdl.nfct
                        for n = 1:in.options.mdl.nmat
                            if in.options.mdl.mat(n)*in.options.mdl.freq>in.options.riskPremia.holdingPeriod(i)
                                riskPremiaIRF.hold{i}.nts{jj}.nfct{nn}.nmat{n}(:,j) = jAnalysis.varAnalysis.riskPremia.lev{i,jj}.yieldsIRF(n,nn,:);
                            end
                        end
                    end
                end
            end
        end
        for n = 2:in.options.mdl.nts % idem for other results to be stored for "spreads" (problem that "spr{1}" is empty)
            if in.options.simul.wantIRF
                spr{n}.yieldsIRF(:,:,:,j)      = jAnalysis.varAnalysis.spr{n}.yieldsIRF;
                spr{n}.riskFactorsIRF(:,:,:,j) = jAnalysis.varAnalysis.spr{n}.riskFactorsIRF;
                if ~isempty(in.options.simul.additional_shocks)
                    spr{n}.yieldsIRF_add(:,:,:,j)      = jAnalysis.varAnalysis.spr{n}.yieldsIRF_add;
                    spr{n}.riskFactorsIRF_add(:,:,:,j) = jAnalysis.varAnalysis.spr{n}.riskFactorsIRF_add;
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
                end
            end
        end
    end
    
    % IRF with confidence bands at 16.5-th and 83.5-th quantiles
    if in.options.simul.wantIRF
        for n = 1:in.options.mdl.nts
            quant.lev{n}.yieldsIRF       = quantile(lev{n}.yieldsIRF,in.options.bootstrap.quantilesFull,4);
            quant.lev{n}.riskFactorsIRF  = quantile(lev{n}.riskFactorsIRF,in.options.bootstrap.quantilesFull,4);
        end
        for n = 2:in.options.mdl.nts
            quant.spr{n}.yieldsIRF       = quantile(spr{n}.yieldsIRF,in.options.bootstrap.quantilesFull,4);
            quant.spr{n}.riskFactorsIRF  = quantile(spr{n}.riskFactorsIRF,in.options.bootstrap.quantilesFull,4);
        end
    end
    
    quantiles.(countries{cc,1}) = quant;
    save('quantiles','quantiles')
    clear lev spr riskPremia quant²
end

