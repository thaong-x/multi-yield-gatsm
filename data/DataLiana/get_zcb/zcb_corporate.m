% Country yields

% BBB
data.bbb.maturities = [0.25,0.5,1:5,7,10];
data.bbb.zcy = xlsread('US_INDUSTRIALS.xls','BBB_par','B3:J397'); 
data.bbb.zcy = parToZero(data.bbb.maturities,data.bbb.zcy(:,2:end))/100;
data.bbb.dates = xlsread('US_INDUSTRIALS.xls','BBB_par','A3:A397');
data.bbb.dates = data.bbb.dates(:,1); 
data.bbb.datesTxt = datestr(data.bbb.dates ,'dd/mm/yyyy');

writematrix(data.bbb.zcy, 'US_INDUSTRIALS.xlsx', 'Sheet', 'BBB_zero', 'Range', 'B3');
%xlswrite('US_INDUSTRIALS.xls',data.bbb.zcy,'BBB_zero','B3:J397')
%% 


% A
data.a.maturities = [0.25,0.5,1:5,7:10];
data.a.zcy = xlsread('US_INDUSTRIALS.xls','A_par','B3:J397'); 
data.a.zcy = parToZero(data.a.maturities,data.a.zcy(:,2:end))/100;
data.a.dates = xlsread('US_INDUSTRIALS.xls','A_par','A3:A397');
data.a.dates = data.a.dates(:,1); 
data.a.datesTxt = datestr(data.a.dates ,'dd/mm/yyyy');

writematrix(data.a.zcy, 'US_INDUSTRIALS.xlsx', 'Sheet', 'A_zero', 'Range', 'B3');
% xlswrite('US_INDUSTRIALS.xls',data.a.zcy,'A_zero','B3:J397')
corporate = data;
save('US_zcb_corporate','data')
%  
%  indicator = us.gov.dates(:,1)*0;
%   for j = 1:numel(corporate.a.dates)
%       indicator = indicator + (us.gov.dates==corporate.a.dates(j,:));
%   end
%    us.gov.zcb = yc(indicator==1,3:end); 
%   
 % countries = {'Brazil_USD','Russia','Brazil_USD','Turkey','Mexico','Italy',...
%     'Belgium','Germany','Germany','US','UK','Japan','Canada'...
%     ,'Australia','New_Zealand','Norway','Thailand','South_Korea'};
% for j = 1:size(countries)
%     switch countries
%         case 'Turkey'
%             initialNum = 3619; 
%             finalNum   = 7439; 
%             initialTxt = 3619; 
%             finalTxt   = 7439; 
%            data.(countries(j)).maturities = [0.25,0.5,1:5,7:10];
%         otherwise
%            data.(countries(j)).maturities = [0.25,0.5,1:5];
%     end
%            data.(countries(j)).zcy = parToZero([0.25,0.5,1:5,7:10], xlsread('BVAL_SOVEREIGN',countries(j),[initialTxt,num2Str(initialNum)]'B1812:L7439'))/100;
%            data.(countries(j)).maturities_txt = [0.25,0.5,1:5,7:10];
%            data.(countries(j)).maturities_txt = [0.25,0.5,1:5,7:10];
%            data.(countries(j)).maturities_txt = [0.25,0.5,1:5,7:10];
% end

% exceldate = m2xdate(dates.weekly);
