function [full, est] = var2prms(c_p, phi_p, sig_p, prms, opt)
% Description of the function
%
% Authors: Hans Dewachter and Leonardo Iania.
prms.vec.full(prms.vec.est2full) = prms.vec.est; 
full  = prms.vec.full; 
mdsp = opt.mdl; 
indSig = [(ones((mdsp.nurf-mdsp.nlocalunsp))) zeros((mdsp.nurf-mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)+(mdsp.nsrf+mdsp.nlocalunsp));
             zeros((mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp)+(mdsp.nsrf+mdsp.nlocalunsp)); 
            ones((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)) zeros((mdsp.nsrf+mdsp.nlocalunsp),(mdsp.nurf-mdsp.nlocalunsp)*(mdsp.nlunsp -1)) tril(ones((mdsp.nsrf+mdsp.nlocalunsp)),0)];     
full(1:prms.dim.indSig_p) = reshape((sig_p((indSig>0))),[],1);
full(prms.dim.indSig_p+1:prms.dim.indPhi_p) = reshape(phi_p,[],1); 
full(prms.dim.indPhi_p+1:prms.dim.indC_p) = reshape(c_p,[],1);
% Transform the parameters that need to be transformed
full(1:prms.dim.indC_p)  = prmstransf(full(1:prms.dim.indC_p),...
    prms.vec.trsf(1:prms.dim.indC_p),'origin2trs');
% est(1:prms.dim.indSig_p) = full(1:prms.dim.indSig_p);
est = full(prms.vec.est2full); 

