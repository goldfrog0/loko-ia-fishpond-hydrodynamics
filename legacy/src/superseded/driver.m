%driver code
argoData = SontekArgonautFlow1;
sontekTime = datetime(argoData.Year, argoData.Month, argoData.Day, argoData.Hour, argoData.Minute, argoData.Second);
%Smooth Data From sontek argonaut
%argoData.WaterLevelm = smoothdata(argoData.WaterLevelm);
%argoData.VelocityXcms = smoothdata(argoData.VelocityXcms);


%%d2wTime = datetime(ReceptionTime, 'ConvertFrom', 'posixtime')
%
%%positiveHeight = logical(positiveMatch(argoData.WaterLevelm));
%%negativeHeight = logical(negativeMatch(argoData.WaterLevelm));


%argoData.WaterLevelm(negativeHeight) = 0.06;

argoData.WaterLevelm = smoothdata(argoData.WaterLevelm);
argoData.VelocityXcms = smoothdata(argoData.VelocityXcms);

argoData.totalDischargeCalc = discharge(argoData.VelocityXcms, argoData.WaterLevelm, 2);
argoData.totalDischargeEqn = openChannel(argoData.WaterLevelm, 2);
%plot Discharge
clf
plot(argoData.totalDischargeCalc)
hold on
plot(argoData.totalDischargeEqn)

%OutFlow  -----------------------------
negativeVelocity = logical(negativeMatch(argoData.VelocityXcms));
heightOut = argoData.WaterLevelm(negativeVelocity);
velocityOut = argoData.VelocityXcms(negativeVelocity);
%
DischargeOutCalc = discharge(velocityOut, heightOut, 2);
DischargeOutEqn = openChannel(heightOut, 2);
%plot
clf
plot(DischargeOutCalc)
hold on
plot(-DischargeOutEqn)

%calculate rmse for outflow
subt = -DischargeOutEqn - DischargeOutCalc;
square = subt.^2;
means = mean(square);
In_rmse = means^(0.5)
%%====================================================
%%====================================================


%Inflow-----------------------------------------------------------
positiveVelocity = logical(positiveMatch(argoData.VelocityXcms));
heightIn = argoData.WaterLevelm(positiveVelocity);
velocityIn = argoData.VelocityXcms(positiveVelocity);
%
DischargeInCalc = discharge(velocityIn, heightIn, 2);
DischargeInEqn = openChannel(heightIn, 2);
%plot
clf
plot(DischargeInCalc)
hold on
plot(DischargeInEqn)

%calculate rmse for outflow
subt = DischargeInEqn - DischargeInCalc;
square = subt.^2;
means = mean(square);
Out_rmse = means^(0.5)
%%====================================================
%%====================================================
%--------------------

[inflow, outflow] = splitData(argoData.WaterLevelm, argoData.VelocityXcms);

%outflow comparison
dischargeOutCalc = abs(discharge(outflow.vel, outflow.height, 2));
dischargeOutEqn = openChannel(outflow.height, 2);
%RMSE
out_rmse = rmse(dischargeOutEqn, dischargeOutCalc)
%plot^^^^^
clf
plot(dischargeOutCalc)
hold on
plot(dischargeOutEqn)

%inflow comparison
dischargeInCalc = discharge(inflow.vel, inflow.height, 2);
dischargeInEqn = openChannel(inflow.height, 2);
%RMSE
in_rmse = rmse(dischargeInEqn, dischargeInCalc)
%plot^^^^^
clf
plot(dischargeInCalc)
hold on
plot(dischargeInEqn)
%plotBoth overlayed
clf
plot(dischargeInCalc -dischargeOutCalc)
hold on
plot(dischargeInEqn -dischargeOutEqn)

