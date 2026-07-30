argoData = SontekArgonautFlow1;
sontekTime = datetime(argoData.Year, argoData.Month, argoData.Day, argoData.Hour, argoData.Minute, argoData.Second);

d2wTime = datetime(ReceptionTime, 'ConvertFrom', 'posixtime');

positiveHeight = logical(positiveMatch(argoData.WaterLevelm));
%Data Cleaning Process-------------------------------------------
negativeHeight = logical(negativeMatch(argoData.WaterLevelm));
argoData.WaterLevelm(negativeHeight) = 0.06;

sontekLvl = smoothdata(argoData.WaterLevelm);
sontekVel = smoothdata(argoData.VelocityXcms);

d2wM = smoothdata(d2w/1000);
%----------------------------------------------------------------

%Interpolation Setup---------------------------------------------
%Interval of interpolation setup
startTime = sontekTime(1);
endTime = sontekTime(end);

%resolution = minutes(1);
%daterval = startTime:resolution:endTime;
%Test--------------------------------------------------------

[~, sonVelFmat, daterval] = dateMInterp1(d2w, d2wTime, sontekVel, sontekTime, startTime, endTime);
[d2wFmat, sonLvlFmat, daterval] = dateMInterp1(d2w, d2wTime, sontekLvl, sontekTime, startTime, endTime);

[inflowD, outflowD] = splitData(d2wFmat_adj, sonVelFmat);
[inflow, outflow] = splitData(sonLvlFmat, sonVelFmat);
%interpolation is complete

%some more cleaning
%gives actual height approx.
d2wFmat_adj = 1.5 - d2wFmat/1000;

%Total discharge calculation (no negative velocity consideration)  (5000:10000)

totalDischargeCalc = discharge(sontekVel, sontekLvl, 2);
totalDischargeEqn = openChannel(d2wFmat_adj, 2, 0.8);

plot(daterval(5000:10000), totalDischargeCalc(5000:10000));
hold on
plot(daterval(5000:10000), totalDischargeEqn(5000:10000));



%discharge out calculations
dischargeOutCalc = abs(discharge(outflow.vel, outflow.height, 2));
dischargeOutEqn = openChannel(outflowD.height, 2, 0.8);

dischargeOutEqn = smoothdata(dischargeOutEqn);
%RMSE (0.2533)
out_rmse = rmse(dischargeOutEqn(1:40000), dischargeOutCalc(1:40000));

plot(daterval(5000:10000), dischargeOutCalc(5000:10000));
hold on
plot(daterval(5000:10000), dischargeOutEqn(5000:10000));

%discharge in calculations ----------------------------------(5000:10000)
dischargeInCalc = discharge(inflow.vel, inflow.height, 2);
dischargeInEqn = openChannel(inflowD.height, 2, 0.8);

dischargeInEqn = smoothdata(dischargeInEqn);
%RMSE (1:40000)
in_rmse = rmse(dischargeInEqn, dischargeInCalc);

plot(daterval(5000:10000), dischargeInCalc(5000:10000));
hold on
plot(daterval(5000:10000), dischargeInEqn(5000:10000));
