function [Mu SigmaSquared] = onlinevar(x,MuOld, SigmaSquaredOld,n) 
% INPUTS: 
% x             : New data point
% MuOld         : Old Mean 
% SigmaSquareOld: Old Variance 
% n             : number of elements in the sequence before the addition of x
D            = (x-MuOld); 
Mu           =  MuOld + D./(n+1); 
% SigmaSquared = ((n-1) * SigmaSquaredOld + D .* (x-Mu)) / n;  
SigmaSquared = (n * SigmaSquaredOld + D .* (x-Mu)) / (n+1);  
end

% function [SSD Mu Var] = onlinevar(SSDOld, MuOld VarOld, n)
%%%%  Algorithm of Knuth 
%%%% x      : new data point
%%%% SSDOld : old sum of squared difference 
%%%% MuOld  : old Mean 
%%%% VarOld : old Variance 
%%%% n      : number of elements in the sequence before the addition of x

% n     = n + 1; 
% D     = x - MuOld; 
% Mu    = MuOld - D/n; 
% SSD   = SSDOld + D .* (x - Mu); 
% Var   = SSD/n; 
%%%% Var   = SSD/(n-1);    