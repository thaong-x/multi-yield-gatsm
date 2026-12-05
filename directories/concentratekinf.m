function [c_q, kinf, ldsTs, sig_q, ok] = concentratekinf(mtrx, mdl, y, sp)
% Concentrates out one k_inf per term structure and returns the loadings of
% the yields on the principal components (JSZ 2011 / JPS 2012 rotation).
%
%   curve 1 : k_inf on the Q-drift of latent factor 1          -> c_q(1)
%   curve j : k_inf on the Q-drift of the first spread factor  -> c_q(nsrf_best+1+(j-2)*nsrf_other)
%
% Yt = AX + BX*Xt,  Pt = W*Yt
%   => Yt = (I - BX*(W*BX)^-1*W)*AX + BX*(W*BX)^-1*Pt = AcP + BcP*Pt
%
% B does not depend on c_q or Sigma_X. Given B and Sigma_X = (W*BX)^-1*Sigma_P,
% A is LINEAR in c_q, so A = alpha1 + alpha0*kinf exactly (one column of
% alpha0 per curve). kinf solves least squares on the mean pricing errors in
% the null space of W (generalises the single-curve formula).
%
% Used by "jointlnlik.m" (estimation) and "outputconstruction.m" (final
% loadings) so both use exactly the same k_inf and Sigma_Q.
%
% With nts = 1 this reproduces the single-curve code.
%
% Outputs:
%   c_q   : nsrf x 1, zeros except the k_inf positions
%   kinf  : nts x 1
%   ldsTs : .a (J x 1), .b (J x nsrf) loadings on the PCs (observed maturities)
%   sig_q : Cholesky factor of the PC covariance (rows of sig_p of the PCs,
%           including their loadings on the unspanned shocks)
%   ok    : false if the parameter point is not admissible

ok    = true;
nsrf  = mdl.nsrf;
nts   = mdl.nts;
freq  = mdl.freq;
mats  = mdl.mat'*freq;
W     = mdl.w;
J     = size(y,2);
c_q   = zeros(nsrf,1);
kinf  = NaN(nts,1);
ldsTs = struct('a',[],'b',[]);

% Sigma_Q from the PC rows of sig_p (PCs are ordered last)
Sp    = mtrx.sig_p(end-nsrf+1:end,:);
[R,p] = chol(Sp*Sp');
if p > 0
    ok = false; sig_q = []; return
end
sig_q = R';

% Positions in c_q that carry a k_inf
kIdx = [1, mdl.nsrf_bestRating + 1 + (0:nts-2)*mdl.nsrf_otherRatings];
cq0  = zeros(nsrf,1);

% B loadings (zero drift, zero sigma)
lds00 = loadingsmultirating(cq0,mtrx.phi_q,0*sig_q,mtrx.rho_0,mtrx.rho_1,mats,nsrf,freq,nts,'short');
WB    = W*lds00.b;
if rcond(WB) < 1e-12
    ok = false; return
end
SigX  = WB\sig_q;

% alpha1: convexity (+ rho_0 terms) with zero drift
ldsC     = loadingsmultirating(cq0,mtrx.phi_q,SigX,mtrx.rho_0,mtrx.rho_1,mats,nsrf,freq,nts,'short');
alpha1_X = ldsC.a;

% alpha0: loading on a unit drift in each k_inf position
alpha0_X = zeros(J,nts);
for k = 1:nts
    cq            = cq0;
    cq(kIdx(k))   = 1;
    ldsK          = loadingsmultirating(cq,mtrx.phi_q,0*SigX,mtrx.rho_0,mtrx.rho_1,mats,nsrf,freq,nts,'short');
    alpha0_X(:,k) = ldsK.a - lds00.a;
end

% Rotate to PC space
BcP       = lds00.b/WB;
Mrot      = eye(J) - BcP*W;
alpha0_cP = Mrot*alpha0_X;
alpha1_cP = Mrot*alpha1_X;

% Least squares for k_inf in null(W)
V     = null(W)';
resid = mean(y)' - alpha1_cP - BcP*mean(sp)';
G     = V*alpha0_cP;
if rcond(G'*G) < 1e-14
    ok = false; return
end
kinf  = (G'*G)\(G'*(V*resid));

% Plausibility check on curve-1 k_inf only (spread k_inf may be negative)
if kinf(1) < 0 || kinf(1) > 10*mean(y(:,1))
    ok = false; return
end

c_q(kIdx) = kinf;
ldsTs.b   = BcP;
ldsTs.a   = alpha1_cP + alpha0_cP*kinf;
end
