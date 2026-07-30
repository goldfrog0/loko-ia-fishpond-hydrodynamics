ocean = Lokoia_data.noaamm;
mokauea = lokoiaD.mokmm;
areaBasin = 5.6236e+03;
shift = 99;
data = mokauea(2593- shift:7500 - shift);

interpRes = 60*5;

tindex = 1:length(data);
t = interpRes*tindex;

Q = [];
for i = 1:length(data) - 1
    dh = data(i+1) - data(i);
    dt = t(i+1) - t(i);
    Q = [Q, areaBasin*dh/dt];
end

%clf
%plot(daterval(1000:2200), Q(1000:2200),'b')
%hold on 
%plot(daterval(1000:2200), normalize(data(1000:2200)), 'r')
normmok = normalize(data);

%plot((0:282), areaBasin*normalize(data(1581:1863)), 'r')

%sum(normmok(1581:1581+112)))
