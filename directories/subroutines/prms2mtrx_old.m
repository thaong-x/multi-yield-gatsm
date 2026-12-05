function subOut  = prms2mtrx(mdl,vec,dim,full) 
subOut.sig_p                  = zeros(mdl.nfct+(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1));
subOut.sig_p(full.sig_p)      = vec.full(1:dim.indSig_p,1);
subOut.phi_p                  = zeros(mdl.nfct+(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1));
subOut.phi_p(full.phi_p)      = vec.full(dim.indSig_p+1:dim.indPhi_p,1);
subOut.c_p                    = zeros(mdl.nfct+(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1),1);
subOut.c_p(full.c_p)          = vec.full(dim.indPhi_p+1:dim.indC_p,1);
subOut.rho_0                  = zeros(mdl.nts,1);
subOut.rho_0(full.rho_0)      = vec.full(dim.indC_q+1:dim.indRho_0,1);
subOut.rho_1                  = zeros(mdl.nts,(mdl.nsrf));
subOut.rho_1(full.rho_1)      = vec.full(dim.indRho_0+1:dim.indRho_1,1);
subOut.c_q                    = zeros((mdl.nsrf),1);
subOut.c_q(full.c_q)          = vec.full(dim.indPhi_q+1:dim.indC_q,1);
subOut.phi_q                  = zeros((mdl.nsrf));
jeig = vec.full(dim.indSig_q+1:dim.indPhi_q,1); 
% jeig = 0.999./(1+vec.full(dim.indSig_q+1:dim.indPhi_q,1)); 
for j = 1: size(subOut.phi_q,1) 
    jeig(j)      = 0.999^j./(1+jeig(j));
end  
subOut.phi_q(full.phi_q)      = jeig;
for j = 1: size(subOut.phi_q,1)-1 
    subOut.phi_q(j+1,j+1)      = subOut.phi_q(j,j)*subOut.phi_q(j+1,j+1);
end   

% jeig = 1./(1+vec.full(dim.indSig_q+1:dim.indPhi_q,1)); 
% subOut.phi_q(full.phi_q)      = jeig;
% for j = 1: size(subOut.phi_q,1)-1 
%     subOut.phi_q(j+1,j+1)      = subOut.phi_q(j,j)*subOut.phi_q(j+1,j+1)-.001;
% end  

% for j = 1: size(subOut.phi_q,1)-1 
%     subOut.phi_q(j+1,j+1)      = subOut.phi_q(j,j)-subOut.phi_q(j+1,j+1);
% end  
subOut.sig_q                  = zeros((mdl.nsrf));
subOut.sig_q(full.sig_q)      = subOut.sig_p(vec.indSig_q);
subOut.indCf = [eye((mdl.nurf-mdl.nlocalunsp)) zeros((mdl.nurf-mdl.nlocalunsp),(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp-1)+(mdl.nsrf+mdl.nlocalunsp)); zeros((mdl.nsrf+mdl.nlocalunsp),(mdl.nurf-mdl.nlocalunsp)*(mdl.nlunsp))  eye((mdl.nsrf+mdl.nlocalunsp))] ;
 
% the part realated to sigma_y need to be added. 
end
