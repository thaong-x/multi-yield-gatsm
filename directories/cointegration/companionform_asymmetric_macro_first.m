function [a, a_lr, b, c] = companionform_asymmetric_macro_first(a, b, c, d)
[row, col] = size(b);   
a = [a(1:d,:);zeros(col-row,1);a(end-(row-d)+1:end,:)];         
b = [b(1:d,:); [eye(col-row) zeros(col-row,d)  zeros(col-row,row-d)];b(d+1:end,:)]; 
c = [[c(1:d,1:d) zeros(d,col-d)];zeros(col-row,col);[c(d+1:end,1:d) zeros(row-d,col-row) c(d+1:end,d+1:end)]];  
a_lr = inv(eye(size(a,1))-b)* a; 
% a_lr = a_lr(end-d+1:end,1); 