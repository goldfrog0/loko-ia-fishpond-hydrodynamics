
%our interval of test
%plot(daterval(1220:1360), loiData.Vel(1220:1360))

%parameters

Ab = 5623.55;    %112.471*50 Kumu Lelemia presentation (meters)

Ac = 11; %2.2*length approx 5m (meters)

g = 9.8; %m/s


%sin func
% %General model Sin1:
%      f(x) =  a1*sin(b1*x+c1)
% Coefficients (with 95% confidence bounds):
%        a1 =    0.004455  (0.004259, 0.004651)
%        b1 =     0.02609  (0.02396, 0.02822)
%        c1 =       1.456  (1.309, 1.604)

w = 0.02609;

seaAmp = 0.004455;

gamma = (8/3*pi)*.5*(Ab/Ac)^2*(w^2/g)*seaAmp;

fxshift = 0.004455*cos(0.02609*timeminutes + 1.456 - (pi/2));

r = 1/(sqrt(2)*gamma)*(sqrt(-1 + sqrt(1+4*gamma^2)));

%in this example, r = 0.9518
% now we can find,
basinAmp = r*seaAmp; % basinAmp = 0.0042
phaseshift = acos(r); % = 0.3119

%data to test
%Given:
seaTheo = seaAmp*cos(w*timeminutes); %height
basinTheo = basinAmp*cos(w*timeminutes - phaseshift); %height


