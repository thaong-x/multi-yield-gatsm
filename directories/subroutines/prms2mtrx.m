function subOut  = prms2mtrx(mdl,vec,dim,full)
% Recast the parameter vector into matrices.
%
% Multi-curve changes:
%  (1) rho_1 is defined as an (nsrf x nts) matrix in "prmsspannedfactorsfrq.m"
%      (one COLUMN per curve). It used to be filled directly into an
%      (nts x nsrf) matrix with linear indices, which scrambles it when
%      nts > 1. It is now filled as (nsrf x nts) and transposed.
%  (2) The Q-eigenvalues are ordered (cumulative product) WITHIN each curve
%      block, instead of across all spanned factors. Otherwise all spread
%      factors are forced to be less persistent than the last factor of the
%      safest curve. With nts = 1 nothing changes.

subOut.sig_p                  = zeros(mdl.nfct+(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1));
subOut.sig_p(full.sig_p)      = vec.full(1:dim.indSig_p,1);
subOut.phi_p                  = zeros(mdl.nfct+(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1));
subOut.phi_p(full.phi_p)      = vec.full(dim.indSig_p+1:dim.indPhi_p,1);
subOut.c_p                    = zeros(mdl.nfct+(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1),1);
subOut.c_p(full.c_p)          = vec.full(dim.indPhi_p+1:dim.indC_p,1);
subOut.rho_0                  = zeros(mdl.nts,1);
subOut.rho_0(full.rho_0)      = vec.full(dim.indC_q+1:dim.indRho_0,1);

% rho_1: fill as (nsrf x nts), then transpose to (nts x nsrf)
rho_1                         = zeros(mdl.nsrf,mdl.nts);
rho_1(full.rho_1)             = vec.full(dim.indRho_0+1:dim.indRho_1,1);
subOut.rho_1                  = rho_1';

subOut.c_q                    = zeros((mdl.nsrf),1);
subOut.c_q(full.c_q)          = vec.full(dim.indPhi_q+1:dim.indC_q,1);

% phi_q: ordered eigenvalues within each curve block
blockStart = [1, mdl.nsrf_bestRating + 1 + (0:mdl.nts-2)*mdl.nsrf_otherRatings];
blockEnd   = [blockStart(2:end)-1, mdl.nsrf];
jeig       = vec.full(dim.indSig_q+1:dim.indPhi_q,1);
eigQ       = zeros(mdl.nsrf,1);
for s = 1:numel(blockStart)
    idx = blockStart(s):blockEnd(s);
    for jj = 1:numel(idx)
        eigQ(idx(jj)) = 0.999^jj./(1+jeig(idx(jj)));
        if jj > 1
            eigQ(idx(jj)) = eigQ(idx(jj-1))*eigQ(idx(jj));
        end
    end
end
subOut.phi_q                  = zeros((mdl.nsrf));
subOut.phi_q(full.phi_q)      = eigQ;

subOut.sig_q                  = zeros((mdl.nsrf));
subOut.sig_q(full.sig_q)      = subOut.sig_p(vec.indSig_q);
subOut.indCf = [eye((mdl.nurf-mdl.nlocalunsp)) zeros((mdl.nurf-mdl.nlocalunsp),(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1)+(mdl.nsrf+mdl.nlocalunsp)); zeros((mdl.nsrf+mdl.nlocalunsp),(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp))  eye((mdl.nsrf+mdl.nlocalunsp))] ;
end
