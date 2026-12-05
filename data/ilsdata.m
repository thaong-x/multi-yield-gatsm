function [out] = ilsdata(options)
% Inputs:  dataILS_all_adj
%   Detailed explanation goes here
% end_data
load dataILS_all_adj  

% jdate = find(data.(options.country).month.timenum==datenum(options.end_date));  
for j = 1:numel(options.model.maturities)
    out.maturities(:,j) = data.(options.country).maturities(data.ea.maturities == options.model.maturities(j));
    out.ils(:,j) = data.(options.country).month.ils(:,data.ea.maturities == options.model.maturities(j))/100; 
end 
% jdata.date = jdate;
out.date = [year(data.ea.month.timestr) month(data.ea.month.timestr)];
[coeff,score,latent] = pca(out.ils);
out.pc = out.ils*coeff(:,1:options.model.n_srf);
out.w  = coeff(:,1:options.model.n_srf)';
% year(bh.time_first_sample)
% jdata.(options.nm.ts{1}).dates = data.(options.nm.ts{1}).month.timenum(1:j,:);
% if length(jdata.(options.nm.ts{1}).dates) > 520
%     jdata.(options.nm.ts{1}).zcy  = jdata.(options.nm.ts{1}).zcy(end-520:end,:);
%     jdata.(options.nm.ts{1}).dates =jdata.(options.nm.ts{1}).dates(end-520:end,1);
% end
% jdata.(options.nm.ts{1}).zcy  =  jdata.(options.nm.ts{1}).zcy*100;         
% 
% 
% end
% 
% (data.ea.maturities == [1 2 5])