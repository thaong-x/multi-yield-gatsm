function llk = jointlnlik(z,sp,y,prms,opt,x)
% Joint negative log-likelihood (P-VAR + yields), JPS 2012 / JSZ 2011 with
% unspanned factors.
%
% Multi-curve version: one k_inf per term structure is concentrated out in
% "concentratekinf.m". With nts = 1 identical to the single-curve code.
%
% Leonardo Iania method.

% Bounds ------------------------------------------------------------------
if any(x<prms.vec.lwBd)||any(x>prms.vec.upBd)
    llk = 10e10;
    return
end

% Recast estimates into matrices ------------------------------------------
prms.vec.full(prms.vec.est2full) = x;
prms.vec.full = prmstransf(prms.vec.full,prms.vec.trsf,'trs2origin');
mtrx = prms2mtrx(opt.mdl,prms.vec,prms.dim,prms.full);

if any(diag(mtrx.phi_q)<0.01)
    llk = 10e10;
    return
end
prmbeta = diag(mtrx.phi_q);

% k_inf's and loadings on the PCs -----------------------------------------
[mtrx.c_q, ~, ldsTs, mtrx.sig_q, ok] = concentratekinf(mtrx, opt.mdl, y, sp);
if ~ok
    llk = 1e10;
    return
end

% Likelihood --------------------------------------------------------------
[llk_p, llk_q] = llkiterfast(z,y,sp,ldsTs,mtrx);
llk            = llk_q + llk_p;

% Beta prior on Q-persistence, over ALL spanned factors (was first 3 only)
for i = 1:opt.mdl.nsrf
    llk = llk - log(betapdf(prmbeta(i),200,3));
end


    function [llk_p, llk_q] = llkiterfast(z,y,sp,ldsTs,mtrx)
        err = y - ones(size(y,1),1)*ldsTs.a' - sp*ldsTs.b';
        sse = ((1/size(err,1))*err'*err);
        sig_y = diag(sqrt(diag(sse)));
        [tZ, nZ] = size(z);
        [~, nY] = size(y);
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
