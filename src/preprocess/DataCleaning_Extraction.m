%import noaadata.csv, and mokd2w.txt as tables with same name as file
%import as table



%convert noaa data to mm, ft -> mm
noaadata.verifiedmm = noaadata.Verifiedft*304.8;

%prepare data
mokd2w_Smooth.d2wmm = smoothdata(mokd2w.d2wmm);
mokd2w_Smooth.time = mokd2w.Time;

noaaheight_Smooth.noaaheight = smoothdata(noaadata.verifiedmm);
noaaheight_Smooth.time = noaadata.VarName3;

[~, ind] = unique(mokd2w_Smooth.time);

starttime = noaaheight_Smooth.time(1);
endtime = noaaheight_Smooth.time(end);

resolution = minutes(5);
daterval = starttime:resolution:endtime;


%run interpolation
[Lokoia_data.mokmm, Lokoia_data.noaamm, daterval] = dateMInterp1(mokd2w_Smooth.d2wmm(ind), mokd2w_Smooth.time(ind), noaaheight_Smooth.noaaheight, noaaheight_Smooth.time , daterval);


%plot data
plot(daterval, Lokoia_data.mokmm)
hold on
plot(daterval, Lokoia_data.noaamm)