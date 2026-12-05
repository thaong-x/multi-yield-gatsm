% Wolfgang Lemke, 13 Jan 2010
% my warning identifier
function iswarn=WL_WarnCount;
[LASTMSG, LASTID] = lastwarn;
if isempty(LASTID);
    iswarn=0;
else;
    iswarn=1;
end;
lastwarn('');

%     [LASTMSG, LASTID] = LASTWARN returns two strings, the first containing the
%     last warning message issued by MATLAB and the second containing the last
%     warning message's corresponding message identifier (see HELP WARNING for
%     more information on message identifiers).
%  
%     LASTWARN('') resets the LASTWARN function so that it will return an empty
%     string matrix for both LASTMSG and LASTID until the next warning is
%     encountered.