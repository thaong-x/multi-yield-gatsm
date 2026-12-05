function [b_prior] = priors_minnesota(sigma,lags)
[row, col] = size(sigma);   
b_prior = diag(sigma)*diag(sigma)';


