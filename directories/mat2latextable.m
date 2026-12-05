function varargout=mat2latextable(A,varargin)
%mat2latextable converts Matrix A to LaTex table. 
%   A formated string is generated. 
% 
%   Copy table string to clipboard     
%       mat2latextable(A)
% 
%   Store table string to variable strg
%       strg=mat2latextable(A)
%
%   mat2latextable(A,format)  
%       format optional; default '%0.3f'  
if nargin >1
    format=varargin{1};
else
    format='%0.2f';    
end
[N,M]=size(A);
cr=13; tab =9; % Used control characters
%Compose string: write table header
str=['\begin{table}',cr,tab,'\centering',cr,tab,tab,'\begin{tabular}{',repmat('l',1,M),'}',cr,tab,tab,tab]; %'l' ie. left aligned columns
%Work through matrix elements
for n = 1:N
    for m = 1:M-1
       str =[str,'$',num2str(A(n,m),format),'$ & '] ;
    end
       str =[str,'$',num2str(A(n,M),format),'$ \\',cr,tab,tab,tab];
end
%When entries are generated, remove obsolote last '\\',cr,tab,tab,tab'
str =str(1:end-6);
%Close table 
str=[str,cr,tab,tab '\end{tabular}',cr,'\end{table}'];
if nargout==0
    clipboard('copy', str); %Write to clipboard
else
    varargout{1}=str; %Write to output argument
end