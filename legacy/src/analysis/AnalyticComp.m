%hold on 
%plot(daterval(2000:3500),lokoiaNorm.mokmm(2000:3500))
%plot(daterval(2000:3500), lokoiaNorm.noaamm(2000:3500))

oceanSeed = lokoiaNorm.noaamm(2000:3500)/1000;
tempL = length(oceanSeed) - 1;

linearTime = linspace(0, tempL, tempL+1);

%mokauea basin approximation coefficeints
%    a1 =      0.1608  ;
%       b1 =     0.02127;  
%       c1 =     -0.0777; 

%       a2 =     0.07459;  
%       b2 =     0.04242;  
%       c2 =     -0.3905;  

%       a3 =      0.0456;
%       b3 =    0.002043;  
%       c3 =        2.52; 
%--------------------------

%noaa tide approx coefficients
 a1 =     0.06106  ;
       b1 =     0.02009;  
       c1 =       1.073;  
       
       a2 =      0.1051; 
       b2 =     0.04225;  
       c2 =     0.06202; 
       
       a3 =      0.1685; 
       b3 =     0.02176; 
       c3 =      0.3084;


VaR = linearTime;
OceanApprox = a1*sin(b1*VaR+c1) + a2*sin(b2*VaR+c2) + a3*sin(b3*VaR+c3);

%Coefficients (with 95% confidence bounds):
%Goodness of fit:
  %SSE: 4.761e+05
  %R-square: 0.9813
  %Adjusted R-square: 0.9812
  %RMSE: 17.86
  
%other parameters
channel_len = 37.5;
channel_width = 1.65;

Ab = 50*112.471; %from kumu Lelemia cfd presentation
%Ac is the channel CROSS-SECTION (width x depth), not the plan area.
%This previously read channel_width*channel_len, which is the channel's
%surface footprint (61.9 m^2) rather than its cross-section (~0.27 m^2).
%tau goes as 1/Ac^2, so that was a factor of ~52,000. Depth is the mean of
%the Sontek WaterLevel record; it is tidal, so this is an approximation.
channel_depth = 0.165;
Ac = channel_width*channel_depth;
g = 9.81;

ALPHA = (channel_len/g)*(Ab/Ac)

chi = 0.5 + 0.75* (channel_len/1);
Qh = 1;
TAU = (8/(3*pi))*(chi)*(Ab/(g*Ac^2)*Qh)


base = [Ab, Ac, channel_len, 1];
r1 = rcalc(base, b1, a1);
r2 = rcalc(base, b2, a2);
r3 = rcalc(base, b3, a3);

r1phase = phasecalc(base, b1, a1);
r2phase = phasecalc(base, b2, a2);
r3phase = phasecalc(base, b3, a3);

BasinApprox = r1*a1*sin(b1*VaR+c1+r1phase) + r2*a2*sin(b2*VaR+c2+r2phase) + r3*a3*sin(b3*VaR+c3+r3phase);

clf
hold on 
%title: water level comparison
plot(daterval(2000:3500), OceanApprox,'b')  %ocean height
plot(daterval(2000:3500), BasinApprox,'r')  %basin height 2nd order model solution
%plot(daterval(2000:3500), SontekNew(2000:3500)/1000,'k')
%plot(daterval(2000:3500), lokoiaNorm.mokmm(2000:3500)/1000,'k')