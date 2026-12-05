function OUT = varestimate_unbalanced_macro_first(y,l,d)
% clear 
% clc
% y = randn(1000000,10); 
% l = 3; 
% d = 3; 
% GOAL: VAR Estimation, references Shummway and Stoffer pag 302 (note that
%       in this code y=y' and z=z)
% INPUT: 
%   y =   economic data
%   l1 =   number of lags first block
%   l2 =   number of lags second block

% OUTPUT:
%   OUT.error           =  Errors in the VAR estimaion
%   OUT.b               =  Var estimation of the coefficients
%   OUT.standardErros   =  Standard errors of coefficients
%   OUT.variance  =  Variance covariance matrix of the error terms
%   OUT.sigma           =  Choleski decomposition of the Variance
%   Covariance matrix. 
% SHORT DESCRIPTION:
%   Transform the inputs in the form:
%               y   =  Beta*z,
%   Where:
%              y    =  Matrix of depentent variables
%              z    =  Matrix of  lagvariables puls the constant
%              Beta =  Matrix of coefficients
% AUTHORS: Hans Dewachter and Leonardo Iania
[N,T]   =   size(y);
if N>T, y=y'; end
[N,T]=size(y);% Number of row and columns of y
z = mylagmatrix(y(1:end-d,:),l)';
z = [z(1,:);z(2:end,:); y(end-d+1:end,l:end)]';
z = z(1:end-1,:); 
OUT.y0  = y(:,1);
OUT.yMean  = mean(y,2);
OUT.y   =   y(:,(l+1:end));
OUT.b   =   OUT.y * z * inv(z'*z);% Estimate coefficients
OUT.varianceSum   =   zeros(N);% Preallocate variance
for j=1:(T-l),% Estimate variance and errors
    OUT.errors(:,j)=OUT.y(:,j)-OUT.b*z(j,:)';
    OUT.varianceSum   =   OUT.varianceSum + OUT.errors(:,j) * OUT.errors(:,j)';
end
OUT.variance  =   ((T-l)^(-1)) * OUT.varianceSum;
zzsum           =   zeros(l*(N-d)+d + 1);
for j=1:(T-l),% Estimate Standard Errors
    zzsum   =   zzsum + z(j,:)' * z(j,:);
end
[e, OUT.sigma] = checkcov(OUT.variance,'sqrt');
OUT.stErrors       =    sqrt(diag(OUT.variance)*diag(inv(zzsum))');
% OUT.stErrorMatrix  =    diag(reshape(OUT.stErrors',[(N*l+1) * N 1]));
% OUT.stErrors       =    sqrt(diag(OUT.variance)*diag(inv(zzsum))');
% OUT.stErrMatrixNo1 =    diag(reshape(OUT.stErrors(:,2:end)',[(N*l) * N 1]));



