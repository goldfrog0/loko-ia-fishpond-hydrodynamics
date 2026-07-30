ocean = Lokoia_data.noaamm;
mokauea = normalize(lokoiaD.mokmm);
areaBasin = 5.6236e+03;

data = mokauea;

interpRes = 60*5;

tindex = 1:length(data);
t = interpRes*tindex;

Q = [];
for i = 1:8062
    dh = data(i+1) - data(i);
    dt = t(i+1) - t(i);
    Q = [Q, areaBasin*dh/dt];
end

clf
plot(daterval(1000:2200), Q(1000:2200),'b')
hold on 
plot(daterval(1000:2200), normalize(data(1000:2200)), 'r')
plot(daterval(1000:2200),normalize(mokauea(1000:2200)), 'g')
legend('Discharge mm^3/s', 'NOAA', 'Mokauea')