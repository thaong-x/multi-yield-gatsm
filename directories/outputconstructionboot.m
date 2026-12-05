function [loadings, analysis] = outputconstructionboot(riskFactors,sp,y,mtrx,options)
% load testvardec
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Computation of the final loadings (corresponding to the MLE)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% System ensuring no-arbitrage: W=latent factors, P=principal components
% Yt = AX + BX*Xt (=>"LdsLat" below)
% Pt = W*Yt
%    = W*AX + W*BX*Xt => Sigma_P = W*BX*Sigma_X
%
% Substituting:
% Yt = AX + BX*((W*BX)\(Pt - W*AX))
%    = (I - BX*((W*BX)\W))*AX + BX*(W*BX)\Pt
%    = AP' + BP'*Pt
% where AP = (I - BX*(W*BX\W))*AX (=>"LdTs.a" below)
%       BP = BX*(W*BX)^(-1)       (=>"LdTs.b" below)
%
% First use of recursions: without using Sigma_X to obtain the correct
% "B" loadings on the latent factors (the "A" loadings will be wrong)
ldsLat0 = loadingsmultirating(mtrx.c_q,mtrx.phi_q,mtrx.sig_q*0,mtrx.rho_0,mtrx.rho_1, options.mdl.mat'*options.mdl.freq,options.mdl.nsrf,options.mdl.freq,options.mdl.nts,'short');
% Second use of recursions: to recover the correct "A" loadings by
% pluging in Sigma_X obtained from the transformation of Sigma_P (known
% after estimaton of the VAR by OLS) using the "B" loadings (known
% after the first use of the recursions).
% Recall that Sigma_X = (W*BX)\Sigma_P, see above.
ldsLat = loadingsmultirating(mtrx.c_q,mtrx.phi_q,inv(options.mdl.w*ldsLat0.b)*mtrx.sig_q,mtrx.rho_0,mtrx.rho_1,options.mdl.mat'*options.mdl.freq,options.mdl.nsrf,options.mdl.freq,options.mdl.nts,'short');
WBXp = options.mdl.w*ldsLat.b;
alpha1_X = ldsLat.a-ldsLat0.a;
a0 = ones(1,options.mdl.nsrf)*(WBXp\(options.mdl.w*ldsLat0.a));
a1 = ones(1,options.mdl.nsrf)*(WBXp\(options.mdl.w*alpha1_X));
kinf = -(a1/a0);
mtrx.c_q(1) = kinf;
ldsLat.a = ldsLat0.a*kinf +alpha1_X;
alpha0_cP = ((eye(size(ldsLat.a,1)) - (ldsLat.b/WBXp)*options.mdl.w)*ldsLat0.a);
alpha1_cP = ((eye(size(ldsLat.a,1)) - (ldsLat.b/WBXp)*options.mdl.w)*alpha1_X);
BcP = ldsLat.b*inv(options.mdl.w*ldsLat.b);
% AcP = (eye(size(ldsLat.a,1))-ldsLat.b*inv(options.mdl.w*ldsLat.b)*options.mdl.w)*ldsLat.a; % 1*J
V = null(options.mdl.w)';
kinf = ((mean(y)' - alpha1_cP - BcP*mean(sp)')'*(V'*V*alpha0_cP)) / (alpha0_cP'*V'*V*alpha0_cP);
mtrx.c_q(1) = kinf;

ldsLat = loadingsmultirating(mtrx.c_q,mtrx.phi_q,mtrx.sig_q*0,mtrx.rho_0,mtrx.rho_1,options.mdl.mat'*options.mdl.freq,options.mdl.nsrf,options.mdl.freq,options.mdl.nts,'full');
% Second use of recursions: to recover the correct "A" loadings by
% pluging in Sigma_X obtained from the transformation of Sigma_P (known
% after estimaton of the VAR by OLS) using the "B" loadings (known
% after the first use of the recursions).
% Recall that Sigma_X = (W*BX)\Sigma_P, see above.
ldsLat = loadingsmultirating(mtrx.c_q,mtrx.phi_q,inv(options.mdl.w*ldsLat.b)*mtrx.sig_q,mtrx.rho_0,mtrx.rho_1,options.mdl.mat'*options.mdl.freq,options.mdl.nsrf,options.mdl.freq,options.mdl.nts,'full');

% Compute the "A" and "B" loadings on the principal components (see passage
% from loadings of yields on latent factors to loadings on principal
% components above)
ldsTs.b = ldsLat.b*inv(options.mdl.w*ldsLat.b);
ldsTs.a = (eye(size(ldsLat.a,1))-ldsLat.b*inv(options.mdl.w*ldsLat.b)*options.mdl.w)*ldsLat.a;

% Do the same but for "full" loadings on the principal components
% ("full" = loadings for all maturities, also those not in the sample)
options.mdl.wFull = zeros(options.mdl.nsrf,max(options.mdl.mat)*options.mdl.freq*options.mdl.nts);
for n = 1:options.mdl.nts
    for i = 1:options.mdl.nmat
        options.mdl.wFull(:,round(options.mdl.mat(i)*options.mdl.freq,0)+(n-1)*max(options.mdl.mat)*options.mdl.freq) = options.mdl.w(:,i+(n-1)*options.mdl.nmat);
    end
end
ldsTs.bFull = ldsLat.bFull*inv(options.mdl.wFull*ldsLat.bFull);
ldsTs.aFull = (eye(size(ldsLat.aFull,1))-ldsLat.bFull*inv(options.mdl.wFull*ldsLat.bFull)*options.mdl.wFull)*ldsLat.aFull;


ldsEC = loadingsmultirating(options.mdl.ord'*mtrx.c_p,...
    options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
    options.mdl.ord'*mtrx.sig_p*options.mdl.ord,ldsTs.aFull(1),...
    [ldsTs.bFull(1,:) zeros(1,options.mdl.nlocalunsp + options.mdl.nlunsp*(options.mdl.nurf-options.mdl.nlocalunsp))],...
    options.mdl.mat'*options.mdl.freq,...
    options.mdl.nsrf+options.mdl.nlocalunsp+options.mdl.nlunsp*(options.mdl.nurf-options.mdl.nlocalunsp),...
    options.mdl.freq,options.mdl.nts,'full');
ldsTP.aFull =ldsTs.aFull - ldsEC.aFull;
ldsTP.bFull = [ldsTs.bFull zeros(size(ldsTs.bFull,1),size(ldsEC.bFull,2)-size(ldsTs.bFull,2) )] - ldsEC.bFull;
ldsTP.a =ldsTs.a - ldsEC.a;
ldsTP.b =[ldsTs.b zeros(size(ldsTs.b,1),size(ldsEC.b,2)-size(ldsTs.b,2) )] - ldsEC.b;


for j = 1:options.mdl.nts % loop over the number of term structures

    % For maturities in the original dataset ------------------------------

    % Selects parameters related to a particular yield curve
    matInd = (1:options.mdl.nmat)+options.mdl.nmat*(j-1);
    % Rearrange loadings for proper presentation in MATLAB output
    % yields in level
    % principal components
    loadings.a = ldsTs.a(matInd,:);
    loadings.b = ldsTs.b(matInd,:);
    loadings.aFw1y = matInd(2:end)'.*ldsTs.a(matInd(2:end))-matInd(1:end-1)'.*ldsTs.a(matInd(1:end-1),:);
    loadings.bFw1y =  repmat(matInd(2:end)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(2:end),:)-repmat(matInd(1:end-1)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(1:end-1),:);
    loadings.aFw1y = [0; loadings.aFw1y];
    loadings.bFw1y =  [zeros(1,size(ldsTs.b,2)); loadings.bFw1y];
    loadings.aFw5y = matInd(6:10)'.*ldsTs.a(matInd(6:10),:)-matInd(1:10-5)'.*ldsTs.a(matInd(1:10-5),:);
    loadings.bFw5y =  repmat(matInd(6:10)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(6:10),:)-repmat(matInd(1:10-5)',1,size(ldsTs.b,2)).*ldsTs.b(matInd(1:10-5),:);
    loadings.aFw5y =  [zeros(5,1); .2*loadings.aFw5y;zeros(numel(matInd)-10,1)];
    loadings.bFw5y =  [zeros(5,size(ldsTs.b,2)); .2*loadings.bFw5y;zeros(numel(matInd)-10,size(ldsTs.b,2))];
    % Expected component
    loadings.aEC = ldsEC.a(matInd,:);
    loadings.bEC = ldsEC.b(matInd,:);
    ldsTs.aEC =loadings.aEC;
    ldsTs.bEC =loadings.bEC;
    loadings.aFw1yEC = matInd(2:end)'.*ldsTs.aEC(matInd(2:end))-matInd(1:end-1)'.*ldsTs.aEC(matInd(1:end-1),:);
    loadings.bFw1yEC =  repmat(matInd(2:end)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(2:end),:)-repmat(matInd(1:end-1)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(1:end-1),:);
    loadings.aFw1yEC = [0; loadings.aFw1yEC];
    loadings.bFw1yEC =  [zeros(1,size(ldsTs.bEC,2)); loadings.bFw1yEC];
    loadings.aFw5yEC = matInd(6:10)'.*ldsTs.aEC(matInd(6:10),:)-matInd(1:10-5)'.*ldsTs.aEC(matInd(1:10-5),:);
    loadings.bFw5yEC =  repmat(matInd(6:10)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(6:10),:)-repmat(matInd(1:10-5)',1,size(ldsTs.bEC,2)).*ldsTs.bEC(matInd(1:10-5),:);
    loadings.aFw5yEC =  [zeros(5,1); .2*loadings.aFw5yEC; zeros(numel(matInd)-10,1) ];
    loadings.bFw5yEC =  [zeros(5,size(loadings.bFw5yEC,2)); .2*loadings.bFw5yEC;zeros(numel(matInd)-10,size(loadings.bFw5yEC,2))];

    % Term premium
    loadings.aTP = ldsTP.a(matInd,:);
    loadings.bTP = ldsTP.b(matInd,:);
    ldsTs.aTP =loadings.aTP;
    ldsTs.bTP =loadings.bTP;
    loadings.aFw1yTP = matInd(2:end)'.*ldsTs.aTP(matInd(2:end))-matInd(1:end-1)'.*ldsTs.aTP(matInd(1:end-1),:);
    loadings.bFw1yTP =  repmat(matInd(2:end)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(2:end),:)-repmat(matInd(1:end-1)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(1:end-1),:);
    loadings.aFw1yTP = [0; loadings.aFw1yTP];
    loadings.bFw1yTP =  [zeros(1,size(loadings.bFw1yTP,2)); loadings.bFw1yTP];
    loadings.aFw5yTP = matInd(6:10)'.*ldsTs.aTP(matInd(6:10),:)-matInd(1:10-5)'.*ldsTs.aTP(matInd(1:10-5),:);
    loadings.bFw5yTP =  repmat(matInd(6:10)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(6:10),:)-repmat(matInd(1:10-5)',1,size(ldsTs.bTP,2)).*ldsTs.bTP(matInd(1:10-5),:);
    loadings.aFw5yTP =  [zeros(5,1); .2*loadings.aFw5yTP; zeros(numel(matInd)-10,1);];
    loadings.bFw5yTP =  [zeros(5,size(loadings.bFw5yTP,2)); .2*loadings.bFw5yTP;zeros(numel(matInd)-10,size(loadings.bFw5yTP,2));];

    % latent factors
    loadings.aLatent = ldsLat.a(matInd,:);
    loadings.bLatent = ldsLat.b(matInd,:);



    % Compare data to in-sample fit
    % yields in level
    analysis.yields_data = y(:,matInd);
    analysis.yields_fit  = (repmat(loadings.a,1,size(sp,1)) + loadings.b*sp')';
    % % spreads
    % analysis.yields_data.spr{j} = y(:,matInd) - y(:,1:options.mdl.nmat);
    % analysis.yields_fit.spr{j}  = (repmat(loadings.spr.a{j},1,size(sp,1)) + loadings.spr.b{j}*sp')';

    % Get EC and TP
    analysis.EC  = (repmat(loadings.aEC,1,size(sp,1)) + loadings.bEC*[riskFactors]')';
    analysis.TP  = (repmat(loadings.aTP,1,size(sp,1)) + loadings.bTP*[riskFactors]')';
    % % spreads
    % analysis.yields_data.spr = y(:,matInd) - y(:,1:options.mdl.nmat);
    % analysis.yields_fit.spr{j}  = (repmat(loadings.spr.a{j},1,size(sp,1)) + loadings.spr.b{j}*sp')';

    % Same but for all maturities (also maturities not observed in the
    % original dataset) ---------------------------------------------------

    % Selects parameters related to a particular yield curve
    matInd = (1:max(options.mdl.mat)*options.mdl.freq)+max(options.mdl.mat)*options.mdl.freq*(j-1);

    % Rearrange loadings for proper presentation in MATLAB output
    % yields in level
    % principal components
    loadings.aFull = ldsTs.aFull(matInd,:);
    loadings.bFull = ldsTs.bFull(matInd,:);
    % latent factors
    loadings.aLatentFull = ldsLat.aFull(matInd,:);
    loadings.bLatentFull = ldsLat.bFull(matInd,:);
    % % spreads
    % % principal components
    % loadings.spr.aFull{j} = ldsTs.aFull(matInd,:)-ldsTs.aFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    % loadings.spr.bFull{j} = ldsTs.bFull(matInd,:)-ldsTs.bFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    % % latent factors
    % loadings.spr.aLatentFull{j} = ldsLat.aFull(matInd,:)-ldsLat.aFull(1:max(options.mdl.mat)*options.mdl.freq,:);
    % loadings.spr.bLatentFull{j} = ldsLat.bFull(matInd,:)-ldsLat.bFull(1:max(options.mdl.mat)*options.mdl.freq,:);

    % In-sample fitted values (for realized risk premia)
    analysis.yields_fit_all  = (repmat(loadings.aFull,1,size(sp,1)) + loadings.bFull*sp')';
end
clear ldsLat ldsTs






if options.riskPremia.wantRiskPremia % enter if want to compute risk premia

    % Computation of forecasted yields
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        for j = 1:options.mdl.nts
            adjAFull = loadings.aFull;
            adjBFull = [loadings.bFull zeros(max(options.mdl.mat)*options.mdl.freq,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
            analysis.yieldforecast(:,i,j) = yieldforecast(adjAFull,adjBFull,options.mdl.ord'*mtrx.c_p,options.mdl.ord'*mtrx.phi_p*options.mdl.ord,options.riskPremia.holdingPeriod(i),round(options.mdl.mat*options.mdl.freq,0),riskFactors);
        end
    end

    % Computation of risk premia
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        adjAFull_rf = loadings.aFull;
        adjBFull_rf = [loadings.bFull zeros(max(options.mdl.mat)*options.mdl.freq,options.mdl.nlocalunsp + (options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
        for j = 1:options.mdl.nts
            adjAFull = loadings.aFull;
            adjBFull = [loadings.bFull zeros(max(options.mdl.mat)*options.mdl.freq,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
            if j==1
                [analysis.riskPremia(:,:,i,j), ~, exp_price(:,:,i,j), known_price(:,:,i,j), a_rp(:,i,j), b_rp(:,:,i,j)] = riskpremia(adjAFull,adjBFull,adjAFull_rf,adjBFull_rf,options.mdl.ord'*mtrx.c_p,options.mdl.ord'*mtrx.phi_p*options.mdl.ord,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,riskFactors,options.mdl.freq,0);
            else
                [analysis.riskPremia(:,:,i,j), ~, exp_price(:,:,i,j), known_price(:,:,i,j), a_rp(:,i,j), b_rp(:,:,i,j)] = riskpremia(adjAFull,adjBFull,adjAFull_rf,adjBFull_rf,options.mdl.ord'*mtrx.c_p,options.mdl.ord'*mtrx.phi_p*options.mdl.ord,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,riskFactors,options.mdl.freq,1);
            end
        end
    end

    % Computation of realized risk premia
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        for j = 1:options.mdl.nts
            if j==1
                analysis.realizedriskPremia(:,:,i,j) = realizedriskpremia(analysis.yields_fit_all,analysis.yields_fit_all,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,0,options.mdl.freq);
            else
                analysis.realizedriskPremia(:,:,i,j) = realizedriskpremia(analysis.yields_fit_all,analysis.yields_fit_all,options.riskPremia.holdingPeriod(i),options.mdl.mat*options.mdl.freq,1,options.mdl.freq);
            end
        end
    end

    % VAR analysis for the risk premia with "Full" loadings
    for i = 1:size(options.riskPremia.holdingPeriod,2)
        for j = 1:options.mdl.nts
            analysis.varAnalysis.riskPremia.lev{i,j} = varanalysis(options.mdl.ord'*mtrx.c_p,...
                options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
                options.mdl.ord'*mtrx.sig_p*options.mdl.ord,a_rp(:,i,j),b_rp(:,:,i,j),...
                options.mdl.ord,options.simul.additional_shocks,...
                options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
                [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Computation and plot of EC/term premia
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




% VAR analysis for the EC with "Full" loadings
for j = 1:options.mdl.nts
    analysis.varAnalysis.EC = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,loadings.aEC,loadings.bEC,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end
% VAR analysis for the EC 1yr FWD with "Full" loadings
for j = 1:options.mdl.nts
    analysis.varAnalysis.Fw1yEC = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,loadings.aFw1yEC,loadings.bFw1yEC,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end
% VAR analysis for the EC 5yr FWD with "Full" loadings
for j = 1:options.mdl.nts
    analysis.varAnalysis.Fw5yEC = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,loadings.aFw5yEC,loadings.bFw5yEC,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end
% VAR analysis for the TP with "Full" loadings
for j = 1:options.mdl.nts
    analysis.varAnalysis.TP = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,loadings.aTP,loadings.bTP,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end
% VAR analysis for the TP 1yr FWD with "Full" loadings
for j = 1:options.mdl.nts
    analysis.varAnalysis.Fw1yTP = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,loadings.aFw1yTP,loadings.bFw1yTP,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end
% VAR analysis for the TP 5yr FWD with "Full" loadings
for j = 1:options.mdl.nts
    analysis.varAnalysis.Fw5yTP = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,loadings.aFw5yTP,loadings.bFw5yTP,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% VAR Analysis
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Perform the analysis ----------------------------------------------------
for j = 1:options.mdl.nts
    % Yields in level
    adjA = loadings.a;
    adjB = [loadings.b zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    adjAFw1y = loadings.aFw1y;
    adjBFw1y = [loadings.bFw1y zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    adjAFw5y = loadings.aFw5y;
    adjBFw5y = [loadings.bFw5y zeros(options.mdl.nmat,options.mdl.nlocalunsp+(options.mdl.nurf-options.mdl.nlocalunsp)*options.mdl.nlunsp)];
    % Changing the ordering of variables in an SVAR(1) model can be done by
    % pre-multiplying by a rotation matrix R containing only one 1 per
    % column: R*X_t+1 = R*A + R*B*X_t + R*sigma*eps_t+1, where sigma is NOT
    % lower triangular. Using the formula: I=R^(-1)*R=R'*R, we have:
    % Y_t+1 = R*X_t+1 = R*A + R*B*R'*Y_t + R*sigma*R'*eta_t+1,
    % where R*sigma*R' is lower triangular. So, you need to undo the
    % rotation by adequately multiplying again by R or R' to recover the
    % initial ordering (before Choleski).
    analysis.varAnalysis.Fw1y = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,adjAFw1y,adjBFw1y,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    analysis.varAnalysis.Fw5y = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,adjAFw5y,adjBFw5y,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
    analysis.varAnalysis.lev = varanalysis(options.mdl.ord'*mtrx.c_p,...
        options.mdl.ord'*mtrx.phi_p*options.mdl.ord,...
        options.mdl.ord'*mtrx.sig_p*options.mdl.ord,adjA,adjB,...
        options.mdl.ord,options.simul.additional_shocks,...
        options.mdl.IRFHor,options.mdl.varDecompHor,options.simul.wantHistDecomp,options.simul.wantIRF,options.simul.wantVarDecomp,...
        [],[],options.ind_scenarPath,options.ind_scenarShock,options.mdl,riskFactors,[]);
end



