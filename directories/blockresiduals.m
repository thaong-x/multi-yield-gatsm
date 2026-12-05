function out = blockresiduals(r,l)
%% this function creates the matrix of block of residuals, with block size b
% see: 
% (i) Kilian and Luptekol, Structural Vector Autoregressive Analysis, p355
% (ii) Bruggemann, Jentsch, Trenkler (2016)
% out: Matrix of block residuals
% r: residuals
% l: block lenght
% n: number of samples
out = []; 
for j = 1:l
    out = [out r(j:end-(l-j+1),:)]; 
end
% rLags = lagmatrix(r,[1:b]); 
% out   = rLags(b+1:end,:); 
out     = out - repmat(mean(out),size(out,1),1);
% s       = ceil(size(r,1)/l); % number of blocks
