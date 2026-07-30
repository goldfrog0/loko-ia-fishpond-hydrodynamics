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

argoData.totalDischargeCalc = discharge(argoData.VelocityXcms, argoData.WaterLevelm, 1.65);



argoDischarge = argoData.totalDischargeCalc;

argoTime = sontekTime;

[DischargeArgo, Lokoia_data.noaamm, daterval] = dateMInterp1(argoDischarge, argoTime, noaaheight_Smooth.noaaheight, noaaheight_Smooth.time , daterval);

shift = -99;

clf
grid on
%plot(datetime('06/26/2019 04:05')  ,51.4426, 'o')
hold on
grid on
%plot(daterval(2593 :7500 ), Q(2593 + 0 :7500 + 0),'k')
%plot(daterval(2593 :7500), data(2593 :7500), '-.')

%og is 1000:2200  ----3500

%shift is 111
shft = 111;

title('Discharge Over Time Comparison: NOAA Data')
ylabel('Discharge (cubic mm per second)')
xlabel('Time')
plot(daterval(2000:3500), Q(2000 - shft :3500- shft),'b', 'DisplayName', 'Estimated Discharge')
plot(daterval(2000:3500), SontekNew(2000:3500), 'r', 'DisplayName', 'Measured Discharge')
legend 

R_mse = rmse(Q(2000 - shft :3500- shft), SontekNew(2000:3500))/ std(SontekNew(2000:3500))

WillmotSkill = willmot(Q(2000 - shft :3500- shft), SontekNew(2000:3500))

Qnew = Q(2000 - shft :3500- shft);

%HH_is = HH_measure(Qnew, SontekNew(2000:3500))

residuals = SontekNew(2000:3500) - Q(2000 - shft :3500- shft);


%clf
%grid on
%hold on
%title('Residuals of Numeric Estimation and Measurement')
%ylabel('Variance')
%xlabel('Sample Time')
%plot(daterval(2000:3500), residuals, 'k')
%RMSE = 74.7793