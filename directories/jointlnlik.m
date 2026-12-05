function llk = jointlnlik(z,sp,y,prms,opt,x)
% Description of the function
%
% Leonardo Iania method

% Check upper and lower bounds and return very bad likelihood if bounds are
% not respected -----------------------------------------------------------
if any(x<prms.vec.lwBd)||any(x>prms.vec.upBd)
    llk = 10e10;
    return
end


% Recast estimates into standard matrix presentations ---------------------
% Put the parameters to be estimated in the general parameter vector
prms.vec.full(prms.vec.est2full) = x;
% Apply the proper transformation if needed
prms.vec.full = prmstransf(prms.vec.full,prms.vec.trsf,'trs2origin');
% Get the matrices needed
mtrx = prms2mtrx(opt.mdl,prms.vec,prms.dim,prms.full);

mtrx.sig_q = chol(mtrx.sig_p(end-size(mtrx.sig_q,1)+1:end,:)*mtrx.sig_p(end-size(mtrx.sig_q,1)+1:end,:)')';
if any(diag(mtrx.phi_q)<0.01)
    llk = 10e10;
    return
end


prmbeta = diag(mtrx.phi_q);

% Compute the "A" and "B" loadings ----------------------------------------
%
% System ensuring no-arbitrage: X=latent factors, P=principal components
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

epsSig = 1e-10 * eye(size(mtrx.sig_q));

%ldsLat0 = loadingsmultirating(mtrx.c_q,mtrx.phi_q,mtrx.sig_q*0,mtrx.rho_0,mtrx.rho_1,opt.mdl.mat'*opt.mdl.freq,opt.mdl.nsrf,opt.mdl.freq,opt.mdl.nts,'short');
ldsLat0 = loadingsmultirating(mtrx.c_q,mtrx.phi_q,mtrx.sig_q*0,mtrx.rho_0,mtrx.rho_1,opt.mdl.mat'*opt.mdl.freq,opt.mdl.nsrf,opt.mdl.freq,opt.mdl.nts,'short');
% Second use of recursions: to recover the correct "A" loadings by
% pluging in Sigma_X obtained from the transformation of Sigma_P (known
% after estimaton of the VAR by OLS) using the "B" loadings (known
% after the first use of the recursions).
% Recall that Sigma_X = (W*BX)\Sigma_P, see above.

WB = opt.mdl.w * ldsLat0.b;
if rcond(WB) < 1e-12
    llk = 1e10;
    return
end

ldsLat = loadingsmultirating(mtrx.c_q,mtrx.phi_q,(pinv(WB) * mtrx.sig_q),mtrx.rho_0,mtrx.rho_1,opt.mdl.mat'*opt.mdl.freq,opt.mdl.nsrf,opt.mdl.freq,opt.mdl.nts,'short');
WBXp = opt.mdl.w*ldsLat.b;
if rank(WBXp) < opt.mdl.nsrf
    llk = 1e10;
    return
end


%invWBXp = WBXp\eye(opt.mdl.nsrf);
invWBXp = pinv(WBXp);

% if rcond(invWBXp)<1.129215e-16
%     invWBXp
%     ldsLat.b
%     mtrx.phi_q
% end
alpha1_X = ldsLat.a-ldsLat0.a;
% a0 = ones(1,opt.mdl.nsrf)*(WBXp\(opt.mdl.w*ldsLat0.a));
% a1 = ones(1,opt.mdl.nsrf)*(WBXp\(opt.mdl.w*alpha1_X));

a0 = ones(1,opt.mdl.nsrf)*(invWBXp*(opt.mdl.w*ldsLat0.a));
a1 = ones(1,opt.mdl.nsrf)*(invWBXp*(opt.mdl.w*alpha1_X));

% a0 - ones(1,opt.mdl.nsrf)*(invWBXp*(opt.mdl.w*ldsLat0.a))
%  a1 - ones(1,opt.mdl.nsrf)*((opt.mdl.w*alpha1_X)*invWBXp)

kinf = -(a1/a0);
mtrx.c_q(1) = kinf;
ldsLat.a = ldsLat0.a*kinf +alpha1_X;
% alpha0_cP = ((eye(size(ldsLat.a,1)) - (ldsLat.b/WBXp)*opt.mdl.w)*ldsLat0.a);
% alpha1_cP = ((eye(size(ldsLat.a,1)) - (ldsLat.b/WBXp)*opt.mdl.w)*alpha1_X);
% alpha0_cP - (((eye(size(ldsLat.a,1)) - (ldsLat.b*invWBXp)*opt.mdl.w)*ldsLat0.a))
%
% alpha1_cP - ((eye(size(ldsLat.a,1)) - (ldsLat.b*invWBXp)*opt.mdl.w)*alpha1_X)
alpha0_cP = ((eye(size(ldsLat.a,1)) - (ldsLat.b*invWBXp)*opt.mdl.w)*ldsLat0.a);
alpha1_cP = ((eye(size(ldsLat.a,1)) - (ldsLat.b*invWBXp)*opt.mdl.w)*alpha1_X);


% BcP = ldsLat.b*inv(opt.mdl.w*ldsLat.b);
BcP = ldsLat.b*invWBXp;

% AcP = (eye(size(ldsLat.a,1))-ldsLat.b*inv(opt.mdl.w*ldsLat.b)*opt.mdl.w)*ldsLat.a; % 1*J
V = null(opt.mdl.w)';
kinf = ((mean(y)' - alpha1_cP - BcP*mean(sp)')'*(V'*V*alpha0_cP)) / (alpha0_cP'*V'*V*alpha0_cP);
if kinf<0
    llk = 10e10;
    return
end
if kinf>10*mean(y(:,1))
    llk = 10e10;
    return
end
mtrx.c_q(1) = kinf;
ldsLat0 = loadingsmultirating(mtrx.c_q,mtrx.phi_q,mtrx.sig_q*0,mtrx.rho_0,mtrx.rho_1,opt.mdl.mat'*opt.mdl.freq,opt.mdl.nsrf,opt.mdl.freq,opt.mdl.nts,'short');
% Second use of recursions: to recover the correct "A" loadings by
% pluging in Sigma_X obtained from the transformation of Sigma_P (known
% after estimaton of the VAR by OLS) using the "B" loadings (known
% after the first use of the recursions).
% Recall that Sigma_X = (W*BX)\Sigma_P, see above.
ldsLat = loadingsmultirating(mtrx.c_q,mtrx.phi_q,inv(opt.mdl.w*ldsLat0.b)*mtrx.sig_q,mtrx.rho_0,mtrx.rho_1,opt.mdl.mat'*opt.mdl.freq,opt.mdl.nsrf,opt.mdl.freq,opt.mdl.nts,'short');



% Compute the "A" and "B" loadings on the principal components (see passage
% from loadings of yields on latent factors to loadings on principal
% component s above)
ldsTs.b = ldsLat.b*inv(opt.mdl.w*ldsLat.b);
% if rcond(inv(opt.mdl.w*ldsLat.b)) <10e-18
%     mtrx.phi_q
% end
ldsTs.a = (eye(size(ldsLat.a,1))-ldsLat.b*inv(opt.mdl.w*ldsLat.b)*opt.mdl.w)*ldsLat.a;

% rho_p_0 = mtrx.rho_0 - mtrx.rho_1*inv(opt.mdl.w*ldsLat.b)*opt.mdl.w*ldsLat.a;
% rho_p_1 = mtrx.rho_1*inv(opt.mdl.w*ldsLat.b);

% Compute the likelihood --------------------------------------------------
[llk_p, llk_q] = llkiterfast(z,y,sp,ldsTs,mtrx);
llk            = llk_q+llk_p  ;

% % % Impose that the eigenvalues in phi_q are different (or we have to use a
% % % more refined version of the canonical model in Joslin, Singleton, and Zhu
% % % , 2011)
% x_phi_q = diag(mtrx.phi_q); % extract all elements of phi_q

% llk = llk - log(betapdf(prmbeta(1),500,100)) - log(betapdf(prmbeta(2),500,200))- log(betapdf(prmbeta(3),500,200));
llk = llk - 1*log(betapdf(prmbeta(1),200,3)) - 1*log(betapdf(prmbeta(2),200,3))- 1*log(betapdf(prmbeta(3),200,3));
% if opt.mdl.nsrf_bestRating>1 % check for first term structure if there are multiple eigenvalues
%     x_phi_q_nts1 = x_phi_q(1:opt.mdl.nsrf_bestRating); % extract elements of phi_q related to the first term structure
%     difference = 0;
%     for j = 1: size(x_phi_q_nts1)-1
%         difference = difference + 0000000*exp(-(x_phi_q_nts1(j)-x_phi_q_nts1(j+1)));
%     end
%     llk = llk + difference;
%
% end


% % % Impose that the eigenvalues in phi_q are different (or we have to use a
% % % more refined version of the canonical model in Joslin, Singleton, and Zhu
% % % , 2011)
% % x_phi_q = diag(mtrx.phi_q); % extract all elements of phi_q
% % if opt.mdl.nsrf_bestRating>1 % check for first term structure if there are multiple eigenvalues
% %     x_phi_q_nts1 = x_phi_q(1:opt.mdl.nsrf_bestRating); % extract elements of phi_q related to the first term structure
% %     x_phi_q_nts1 = sort(x_phi_q_nts1); % sort the elements of the first term structure
% %     if any(x_phi_q_nts1(2:end)-x_phi_q_nts1(1:end-1)<0.0001) % state minimum difference between the elements of the first term structure
% %         llk = 10e10;
% %         return
% %     end
% % end
% % x_phi_q_notnts1 = x_phi_q(opt.mdl.nsrf_bestRating+1:end); % check for the other term structures
% % for ii = 1:opt.mdl.nts-1 % loop over the other term structures
% %     x_phi_q_nts = x_phi_q_notnts1(1+(ii-1)*opt.mdl.nsrf_otherRatings:ii*opt.mdl.nsrf_otherRatings);
% %     x_phi_q_nts = sort(x_phi_q_nts);
% %     if any(x_phi_q_nts(2:end)-x_phi_q_nts(1:end-1)<0.001) % state minimum difference between the elements of the other term structure
% %         llk = 10e10;
% %         return
% %     end
% % end



    function [llk_p, llk_q] = llkiter(z,y,sp,ldsTs,mtrx)
        % Description of the function
        %
        % Main authors: Hans Dewachter and Leonardo Iania.
        err = y - ones(size(y,1),1)*ldsTs.a' - sp*ldsTs.b';
        sse =((1/size(err,1))*err'*err);
        % sig_y = sqrt((diag(sse))/size(sse,2));
        sig_y = diag(sqrt(diag(sse)));
        [tZ, nZ] = size(z);
        [tY, nY] = size(y);
        errVar     = zeros(tZ-1, nZ);
        logDetSig  = log(det(mtrx.sig_p*mtrx.sig_p'));
        logDetSigY = log(det(sig_y.^2));
        %invSigSq   = inv(mtrx.sig_p*mtrx.sig_p');
        SigP = mtrx.sig_p*mtrx.sig_p';
        invSigSq = pinv(SigP);

        invSigSqY  = inv((sig_y.^2));
        llk_q = .5*(err(1,:)*invSigSqY*err(1,:)') + nY*.5*log(2*pi) + .5*logDetSigY;
        llk_p = 0;
        for i= 2:tZ;
            errVar(i-1,:) = (z(i,:)' - mtrx.c_p - mtrx.phi_p*z(i-1,:)')';
            llk_p         = llk_p  + .5*(errVar(i-1,:)*invSigSq*errVar(i-1,:)') + nZ*.5*log(2*pi) + .5*logDetSig;
            llk_q         = llk_q  + .5*(err(i,:)*invSigSqY*err(i,:)') + nY*.5*log(2*pi) + .5*logDetSigY;
        end
    end

    function [llk_p, llk_q] = llkiterfast(z,y,sp,ldsTs,mtrx)
        err = y - ones(size(y,1),1)*ldsTs.a' - sp*ldsTs.b';
        sse = ((1/size(err,1))*err'*err);
        % sig_y = sqrt((diag(sse))/size(sse,2));
        sig_y = diag(sqrt(diag(sse)));
        [tZ, nZ] = size(z);
        [tY, nY] = size(y);
        errVar     = (mtrx.indCf*(z(2:end,:)' - (mtrx.c_p*ones(1,tZ-1) + (mtrx.phi_p)*z(1:end-1,:)')))';
        sig_p = mtrx.indCf*mtrx.sig_p*mtrx.indCf';
        logDetSig  = log(det(sig_p*sig_p'));
        logDetSigY = log(det(sig_y.^2));
        invSigSq   = inv(sig_p*sig_p');
        invSigSqY  = inv((sig_y.^2));
        llk_q = sum(sum(.5*err*invSigSqY.*err,2) + nY*.5*log(2*pi) + .5*logDetSigY);
        llk_p = sum(sum(.5*errVar*invSigSq.*errVar,2)+ nZ*.5*log(2*pi)+ .5*logDetSig);
    end
end