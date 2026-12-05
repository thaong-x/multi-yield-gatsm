function [Mu Sigma] = onlinecov(x,MuOld, SigmaOld, n,Sd,Epsilon,Id) 
% INPUTS: 
% x             : New data point
% MuOld         : Old Mean 
% SigmaOld      : Old Covariance 
% n             : number of elements in the sequence before the addition of x
% D            = (x-MuOld); 
% Mu           =  MuOld + D./(n+1);
% Sigma        =  (n-1)*SigmaOld/n + Sd*(n*MuOld*MuOld'-(n+1)*Mu*Mu'+x*x'+Epsilon*Id)/n;  
% Sigma        =  (Sigma + Sigma')/2;
n            =  n+1; 
D            = (x-MuOld); 
Mu           =  MuOld + D./n;
Sigma        =  (n-1)*SigmaOld/n +MuOld*MuOld'-(n/(n-1))*Mu*Mu'+x*x'/(n-1);  
Sigma        =  (Sigma + Sigma')/2; % make sure that the matrix is simmetric
end
