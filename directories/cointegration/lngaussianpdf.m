function out = lngaussianpdf(x,mu,sigma)
% -------------------- Description ----------------------------------------
% Probability density function of a gaussian random variable
% -------------------- Inputs  --------------------------------------------
% x             : can be a scalar, or a column vector
% mu            : can be a scalar, or a column vector  
% sigma         : can be a scalar, a column vector or a matrix
% multivariate  : if a fourth input is added, out is the pdf of a
%                   multivariate gaussian random variable and sigma is a 
%                   variance covariance matrix
% -------------------- Output  --------------------------------------------
% out           :  Probability density function
if (nargin == 1)
    out = -.5*(log(2*pi)+(x).^(2));
end
if (nargin == 2)
    out = -.5*(log(2*pi)+(x-mu).^(2));
end
if (nargin == 3)
    [r c] = size(sigma);
    if r == c
        xInvSigma = (sigma\eye(r))*(x-mu);
        out = -log(prod(diag(sigma)))-.5*(r*log(2*pi)+xInvSigma'*xInvSigma);
    else
        out = -log(sigma)-0.5*(log(2*pi)+((x-mu)./sigma).^(2));
    end
end
