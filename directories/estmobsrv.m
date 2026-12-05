function [out, prms] = estmobsrv(data,options)
 
  

% Collect all variables present in the VAR(1). Spanned variables should
% come first (important for the choleski order, see function
% "indicatorsrotationsigma.m")
 
 switch options.est.mthd 
    case 'frequentistMLE' 
        % Indicate specification of parameters related to the spanned
        % factors. Among other things: initial values in (first) maximum
        % likelihood algorithm, lower and upper bounds, and which
        % parameters to estimate when considering the joint likelihood of
        % the two systems of equations. 
        prms = prmsspannedfactorsfrq(options.mdl);
         
        % Take the elements of sig_p that correspond to sig_q
        prms.vec.indSig_q = indicatorsrotationsigma(options.mdl.nsrf,options.mdl.ord);
  
        % Step 1: Estimation of the VAR -----------------------------------
        display(' ')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        display('STEP 1: ESTIMATION OF THE VAR')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        display(' ESTIMATION OF THE A_tilde')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        % Use a general function to estimate VAR with OLS 
        % BHErrors = bh([data.bh.first_sample(1:options.mdl.nlunsp,:);data.bh.first_sample], ...
        %     [data.bh.first_sample(end-options.mdl.nlunsp+1:end,:);data.bh.second_sample],options.mdl.nlunsp,0);
        % data.bh.second_sample_actual = data.bh.second_sample; 
        % data.bh.first_sample_actual = data.bh.first_sample; 
        % data.bh.second_sample(:,end) = (data.bh.second_sample(:,end) - BHErrors.uhat2(:,end))/BHErrors.chi;
        % data.bh.first_sample(:,end) = (data.bh.first_sample(:,end) - BHErrors.uhat1(:,end))/BHErrors.chi;
        % BH = bhNoErrors(data.bh.first_sample,data.bh.second_sample,options.mdl.nlunsp);   
       
        BH = bh(data.bh.first_sample, data.bh.second_sample,options);
              
%        outVarUnps = varestimate(data.bh.second_sample,options.mdl.nlunsp,options.mdl.penalty_complex_eigenvalues,options.mdl,options.est);
%         outVarUnps.b = BH.B(:,[end 1:end-1]);
        VarOil.b = inv(BH.A)*BH.B(:,[end 1:end-1]);
        VarOil.z = BH.xxx2(:,1:end-1); 
        for j=1:size(BH.u2,2)
            BH.d(j,j) = std(BH.u2(:,j));
            BH.u2sdt(:,j) = BH.u2(:,j)/std(BH.u2(:,j)); 
        end 
        
        %         BH.d = diag(std((BH.A*outVarUnps.errors)'));
        % BH.sigmae = sqrt(BH.theta_max(8)*var(outVarUnps.errors(:,3))*BH.theta_max(5));
        VarOil.sigma = inv(BH.A)*BH.d;
        %         outVarUnps.errors = outVarUnps.sigma * BH.err';
        VarOil.errorsStd= BH.u2sdt; 
        VarOil.errors = inv(BH.A)*BH.u2sdt'; % BH errors are multiplied by the standard deviations 
        %         BH.sigmautilde = std((BH.A_tilde*outVarUnps.errors)')';
        %         BH.sigmau = std((BH.A_tilde*outVarUnps.errors)')';
        %         BH.sigmau(3) = sqrt(BH.sigmau(3).^2 -  (BH.sigmae*inv(BH.theta_max(5))).^2);
        %         BH.sigmau(4) = sqrt(BH.sigmau(4).^2 -  BH.sigmae.^2)*inv(BH.theta_max(5));
        %          structural_bh = inv(outVarUnps.sigma)*outVarUnps.errors;
        options.est.lags = options.mdl.nlunsp;
        options.est.nsrf = options.mdl.nsrf; 
        options.est.nurf = options.mdl.nurf; 
        if   options.mdl.lagimpact 
            %             outVar = varestimateexog([data.local data.sp],1,options.mdl.penalty_complex_eigenvalues,options.mdl,[outVarUnps.z(end-size(data.sp,1)+2:end,:) (inv(outVarUnps.sigma)*outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
            outVar = varestimateexog_priors([data.local data.sp],1,[VarOil.z(end-size(data.sp,1)+2:end,:) BH.u2sdt(end-size(data.sp,1)+2:end,:)],options.est);
%             outVar1 = varestimateexog_priors_old([data.local data.sp],1,[outVarUnps.z(end-size(data.sp,1)+2:end,:) BH.err(end-size(data.sp,1)+2:end,:)],options.est);
            
            %                     jlocal = lagmatrix1(data.local(1:end,:),options.mdl.nlunsp);
            %             jlocal = jlocal(:,2:end);
            %             outVar = varestimateexog([data.local(end-size(data.sp,1)+1:end,:) data.sp],1,options.mdl.penalty_complex_eigenvalues,options.mdl,[jlocal(end-size(data.sp,1)+2:end,1:end-options.mdl.nlocalunsp) outVarUnps.z(end-size(data.sp,1)+2:end,:) (inv(outVarUnps.sigma)*outVarUnps.errors(:,end-size(data.sp,1)+2:end))'],options.est);
            
        else
            outVar = varestimateexog([data.local data.sp],1,options.mdl.penalty_complex_eigenvalues,options.mdl,[VarOil.z(end-size(data.sp,1)+2:end,1:options.mdl.nurf) VarOil.errorsStd(:,end-size(data.sp,1)+2:end)],options.est);
        end 
%          [outVar.b, outVar.sigma] = penalizedVARlnlik(outVar.y',outVar.z,outVar.b,outVar.sigma);
        out.BH = BH;   
        out.VarOil = VarOil; 
        out.VarTSF = outVar;
%         cointegrationvarlongrun(data.sp,[outVarUnps.z(end-size(data.sp,1)+2:end,:) BH.err(end-size(data.sp,1)+2:end,:)],options)
        % Pass the output of the general function to our setup
        out.step1VAR.c_p         = [VarOil.b(:,1); zeros((options.mdl.nlunsp -1)*(options.mdl.nurf-options.mdl.nlocalunsp),1);  outVar.b(:,1)];
        if   options.mdl.lagimpact
            out.step1VAR.phi_p       = [VarOil.b(:,2:end) zeros(options.mdl.nurf-options.mdl.nlocalunsp,options.mdl.nsrf+options.mdl.nlocalunsp);...
                eye((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1)) zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
                outVar.b(:,options.mdl.nsrf+options.mdl.nlocalunsp+2:end-options.mdl.nurf+options.mdl.nlocalunsp) outVar.b(:,2:options.mdl.nsrf+options.mdl.nlocalunsp+1)];
        else
            out.step1VAR.phi_p       = [VarOil.b(:,2:end) zeros(options.mdl.nurf,options.mdl.nsrf);...
                eye(options.mdl.nurf*(options.mdl.nlunsp-1)) zeros(options.mdl.nurf*(options.mdl.nlunsp-1),options.mdl.nurf+options.mdl.nsrf);...
                outVar.b(:,options.mdl.nsrf+2:1+options.mdl.nsrf+options.mdl.nurf) zeros(options.mdl.nsrf,options.mdl.nurf*(options.mdl.nlunsp-1))  outVar.b(:,2:options.mdl.nsrf+1)];
        end 
        out.step1VAR.sig_p       = [VarOil.sigma zeros(options.mdl.nurf-options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)+options.mdl.nsrf+options.mdl.nlocalunsp);
             zeros((options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1),(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp)+options.mdl.nsrf+options.mdl.nlocalunsp)
            outVar.b(:,end-(options.mdl.nurf-options.mdl.nlocalunsp)+1:end) zeros(options.mdl.nsrf+options.mdl.nlocalunsp,(options.mdl.nurf-options.mdl.nlocalunsp)*(options.mdl.nlunsp -1)) outVar.sigma];
        out.step1VAR.stdErrC_p   = outVar.stErrors(:,1);
        out.step1VAR.stdErrPhi_p = outVar.stErrors(:,2:end);
%         out.step1VAR.tStatsPhi_p = out.step1VAR.phi_p./out.step1VAR.stdErrPhi_p;
        
        % Transfer the VAR parameters to the parameter vector
         
        [prms.vec.full, prms.vec.est] = var2prms(out.step1VAR.c_p,out.step1VAR.phi_p,out.step1VAR.sig_p,prms,options);
        % data.unsp = lagmatrix1(data.bh.second_sample,options.mdl.nlunsp);

        data.unspNoAdjusmentCovid = data.unsp;
        data.unsp = lagmatrix1(BH.yyy2,options.mdl.nlunsp);
        data.unsp = data.unsp(:,2:end);
        data.unsp   = data.unsp(end-size(data.sp,1)+1:end,:); 
        data.unsp = [BH.yyy2(end-size(data.sp,1)+1:end,:) data.unsp(:,1:end-size(BH.yyy2,2))]; 
        % data.unsp = data.unsp(:,2:end); 
%         data.sp   = data.sp(options.mdl.nlunsp:end,:);
%         data.unsp   = data.unsp(options.mdl.nlunsp:end,:);
        % data.unsp   = data.unsp(end-size(data.sp,1)+1:end,:); 
        data.unsp   =[data.local, data.unsp];
        data_sp_unsp = [data.sp, data.unsp];   
%         data.ylds = data.ylds(options.mdl.nlunsp:end,:);
%         options.fig.timeline = options.fig.timeline(options.mdl.nlunsp:end,:); 
         
        display(' ')
        if options.mdl.penalty_complex_eigenvalues
            display('...estimation of the constrained VAR done (cf. complex eigenvalues)')            
        else 
            display('...estimation of the VAR done')
        end
        
        % Check stationarity of VAR
        display(' ')
        display('Check for stationarity:') 
        out.step1VAR.eigenvalues_phi_p         = eig(out.step1VAR.phi_p); 
        out.step1VAR.eigenvalues_phi_p_modulus = abs(out.step1VAR.eigenvalues_phi_p);
        if out.step1VAR.eigenvalues_phi_p_modulus<1
            display('    OK (the VAR is stationary)')
        else
            display('    Not OK (the VAR is not stationary)')
        end
        display('        -> the eigenvalues of phi_p are (modulus and not modulus):')
        fprintf('%5.4g         %5.4g + %5.4g i \n', [out.step1VAR.eigenvalues_phi_p_modulus real(out.step1VAR.eigenvalues_phi_p) imag(out.step1VAR.eigenvalues_phi_p)].');
        %disp([out.step1VAR.eigenvalues_phi_p_modulus, out.step1VAR.eigenvalues_phi_p])
        
        % Step 2: Joint maximum likelihood estimation ---------------------
        display(' ')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        display('STEP 2: JOINT MAXIMUM LIKELIHOOD ESTIMATION')
        display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        
        if options.estimationAlreadyDone % if estimation has already been done, load the estimates
            load(fullfile([options.estimationAlreadyDoneDirectory],'Results'));
            display(' ')
            display('...estimated parameters of the joint maximum likelihood function loaded from: ')
            display(' ') 
            fprintf('%s \n',options.estimationAlreadyDoneDirectory)
        else % else, do the estimation
            % Specify a starting point for the first algorithm in function "optimix.m"
            x0 = prms.vec.est;    
 
            % Launch the maximum likelihood algorithms
            [estimates_vector_step2Joint, theta, llk] = optimix(data_sp_unsp*options.mdl.ord',data.sp,data.ylds,prms,options,x0);
     
            % Recast estimates into standard matrix presentations
            prms.vec.full(prms.vec.est2full) = estimates_vector_step2Joint;
            prms.vec.full(prms.vec.est2full) = theta; 
            prms.vec.full                    = prmstransf(prms.vec.full,prms.vec.trsf,'trs2origin'); 
            prms.vec.est                     = theta;     
            out.step2Joint                   = prms2mtrx(options.mdl,prms.vec,prms.dim,prms.full);
            out.step2Joint.theta             = theta; % keep params subject to ML search in vector form (for bootstrap)
            out.step2Joint.llk               = llk; % keep globout.step2Joint.rho_1al maximum value of objective function
            out.data                         = data ;
            out.dataName                     = options.nm.rf;  
            display(' ') 
            display('...estimation of the joint maximum likelihood function done')
        end
        
        % Output construction ---------------------------------------------
        if options.bootstrap.wantBootstrap==0
            display(' ')
            display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
            display('OUTPUT CONSTRUCTION')
            display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
        else 
            display(' ')
            display('-> Partial output construction (graphs without confidence bands)')
        end 
        % To obtain final loadings, risk premia, standard VAR analysis, ...
        if options.bootstrap.wantBootstrap == 0

            [out.step2Joint.loadings, out.analysis] = outputconstruction(data_sp_unsp,data.sp,data.ylds,data.scenar.path,data.scenar.shock,out,options);
            display(' ')
            display('...output created')
            if options.fig.wantFiguresSaved
                display(' ')
                display('Figures were saved in:')
                display(' ')
                fprintf('%s \n',options.fig.figureDirectory)
            end

            % Save the estimation results -------------------------------------

            display(' ')
            display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')
            display('SAVE ESTIMATION RESULTS')
            display('%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%')

        end
        
        % Save only c_p, phi_p, sig(_p), and the loadings A and B in Excel
%         xlswrite(fullfile([options.est.resultsDirectory],'Results'),out.step1VAR.c_p,'c_p')
%         xlswrite(fullfile([options.est.resultsDirectory],'Results'),out.step1VAR.phi_p,'phi_p')
%         xlswrite(fullfile([options.est.resultsDirectory],'Results'),out.step2Joint.sig_p,'sig')
%         for i = 1:options.mdl.nts
%             xlswrite(fullfile([options.est.resultsDirectory],'Results'),out.step2Joint.loadings.lev.a{i},[options.nm.ts{i},'_loadings_A'])
%             xlswrite(fullfile([options.est.resultsDirectory],'Results'),out.step2Joint.loadings.lev.b{i},[options.nm.ts{i},'_loadings_B'])
%         end
%         xlswrite(fullfile([options.est.resultsDirectory],'Results'),out.analysis.varAnalysis.lev{1}.structural_shocks_factors,'Structural_shocks_factors','B2')
%         xlswrite(fullfile([options.est.resultsDirectory],'Results'),options.nm.rf,'Structural_shocks_factors','B1')
%         xlswrite(fullfile([options.est.resultsDirectory],'Results'),options.dates,'Structural_shocks_factors','A2')
%         display(' ')
%         display('...main results written in Excel file "Results" in:')
%         display(' ')
%         fprintf('%s \n',options.est.resultsDirectory)

    case 'Bayesian' % UNDER CONSTRUCTION
        prms = prmsspannedfactorsbsn(options.mdl);
        prms.vec.indSig_q = indicatorsrotationsigma(options.mdl.nsrf,options.mdl.ord);
        % step 1: Bayesian VAR
        out.bVar = BVAR_leo(data_sp_unsp*options.mdl.ord',options.est.nsave,options.est.nburn);
        prms.vec.bayes(1:prms.dim.indSig_p,2) = reshape((out.bVar.sig_p.mean(tril(ones(options.mdl.nfct)>0))),[],1);
        prms.vec.bayes(1:prms.dim.indSig_p,2) = prmstransf(prms.vec.bayes(1:prms.dim.indSig_p,2),...
            prms.vec.trsf(1:prms.dim.indSig_p),'origin2trs');
        prms.vec.bayes(1:prms.dim.indSig_p,3) = reshape((out.bVar.sig_p.std(tril(ones(options.mdl.nfct)>0))),[],1);
        [prms.vec.full prms.vec.est] = var2prms(out.bVar.c_p.mean,...
            out.bVar.phi_p.mean, out.bVar.sig_p.mean,  prms, options);
        % step 2: MH
        xPrev       = prms.vec.est; 
        llkAcc      = zeros(options.est.nsave,1); 
        xAcc        = zeros(options.est.nsave,numel(xPrev)); 
        
        llkPrev     = jointlnlik(data_sp_unsp,data.sp,data.ylds, prms,options, xPrev); 
        priorPrev   = mvnpdf(xPrev, prms.vec.bayes(:,2),diag(prms.vec.bayes(:,3))); 
        for j = 1 : options.est.nsave
            % draw sigma_p            
            jsigma_p = mvnrnd(prms.vec.bayes(1:prms.dim.indSig_p,2),diag(prms.vec.bayes(1:prms.dim.indSig_p,3)),1)';
            
            % appply the necessary transformations
            jsigma_p = prmstransf(jsigma_p, prms.vec.trsf(1:prms.dim.indSig_p),'trs2origin');
            
            % evaluate the likelihood
            [prms.vec.full prms.vec.est] = var2prms(out.bVar.c_p.draws(:,:,j),...
                out.bVar.phi_p.draws(:,:,j), out.bVar.sig_p.draws(:,:,j),  prms, options); 
            prms.vec.full(1:prms.dim.indSig_p)  = jsigma_p;
            prms.vec.est(1:prms.dim.indSig_p)   = jsigma_p;
            xProp                               = prms.vec.est;
            
            priorProp   = mvnpdf(xProp, prms.vec.bayes(:,2),diag(prms.vec.bayes(:,3)));
            llkProp     = jointlnlik(data_sp_unsp,data.sp,data.ylds, prms,options, xProp);
            accRatio    = exp((log(priorProp)+llkProp)/(log(priorPrev)+llkPrev));
            xAcc        = (accRatio>=1)*xProp+(accRatio<1)*xPrev;
            xPrev       = xAcc;
            
            % condition on the rest of the parameters
            
        end
        
end
