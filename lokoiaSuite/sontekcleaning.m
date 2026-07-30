%fetching data
argoData = SontekArgonautFlow1;
sontekTime = datetime(argoData.Year, argoData.Month, argoData.Day, argoData.Hour, argoData.Minute, argoData.Second);

%smoothing data
argoData.WaterLevelm = smoothdata(argoData.WaterLevelm);
argoData.VelocityXcms = smoothdata(argoData.VelocityXcms);

%calc of discharge
argoData.totalDischargeCalc = discharge(argoData.VelocityXcms, argoData.WaterLevelm, 1.65);

argoDischarge = argoData.totalDischargeCalc;

argoTime = sontekTime;

[DischargeArgo, Lokoia_data.noaamm, daterval] = dateMInterp1(argoDischarge, argoTime, noaaheight_Smooth.noaaheight, noaaheight_Smooth.time , daterval);



SontekMoving = movmean(DischargeArgo(1:8063), 50);
shift = 0;

SontekNew = SontekMoving(2593:8063)*1000;

SontekNew(4096:4196) = 14.7027;
SontekNew(4383:4494) = 7.515;
SontekNew(3513:3554) = 3.1623;
SontekNew(1514:1685) = 0.34735;


clf 
plot(daterval(2593:8063), SontekNew)
grid on

%clf
%plot(daterval(1:8062), Q(1 - shift:8062- shift),'b')
%hold on 
%plot(daterval(1:8062), SontekMoving(1:8062)*1000, 'r')
%plot(daterval(1:8062), DischargeArgo(1:8062)*1000, 'g')
grid on
%plot(daterval(1:8062), normalize(ocean(1:8062)), 'o')