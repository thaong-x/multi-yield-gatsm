function out = indicatorsrotationsigma(nsrf,rotationMatrix)
% This function selects the parameters that refer to the spanned factors in
% the rotated (after cholesky) impact matrix.
%
% Inputs:
%     - nsrf: number of spanned factors (ordered first);
%     - rotationMatrix: contains only 0's and 1's. Only one 1 per line. The
%       ith line indicates the new position of the column with a 1 entry.
%
% Output: 
%     - out: indicators of parameters belonging to the spanned factors in
%            the rotated impact matrix.
%
% ATTENTION THERE IS 1 RULE NOT TO BREAK:
%     The block of spanned factors must remain ordered as in the
%     original dataset.
%
% Example:
% nsrf = 3;  
% rotationMatrix = [0 0 0 0 1;
%                   0 0 0 1 0;
%                   1 0 0 0 0; => 1st spanned factor will be 3d variable
%                   0 1 0 0 0; => 2nd spanned factor will be 4th variable
%                   0 0 1 0 0];
% (In the function "main_sp_uns", this corresponds to order=[5 4 1 2 3].)
%
% Author: Leonardo Iania.
% Modifications: Bruno De Backer.

dim        = size(rotationMatrix,1); 
indicators = find(tril(ones(dim))>0);
sigma      = zeros(dim); 
initial    = 1; 
for j=1:dim
    sigma(j:dim,j) = indicators(initial:initial+dim-j);
    initial        = initial+dim-j+1;
end

% Rearrange the elements of sigma (from the SVAR with choleski
% decomposition) corresponding to the spanned factors in the upper left
% corner.
% Changing the ordering of variables in an SVAR(1) model can be done by
% pre-multiplying by a rotation matrix R containing only one 1 per column:
% R*X_t+1 = R*A + R*B*X_t + R*sigma*eps_t+1,
% where sigma is NOT lower triangular. Using the formula: I=R^(-1)*R=R'*R, 
% we have:
% Y_t+1 = R*X_t+1 = R*A + R*B*R'*Y_t + R*sigma*R'*eta_t+1,
% where R*sigma*R' is lower triangular.
% Note also that R*R=R'*R'=R*R'=I.
outInterm = rotationMatrix'*sigma*rotationMatrix;

% Get the figures of sigma that correspond to the spanned factors
out = tril(outInterm(1:nsrf,1:nsrf));
out = out(out>0);
