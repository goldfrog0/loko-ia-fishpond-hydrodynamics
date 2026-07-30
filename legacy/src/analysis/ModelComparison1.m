%after running DataCleaning_Extraction

lokoiaD = struct2table(Lokoia_data);

heightofsensor = 700;
lokoiaD.mokmm =  heightofsensor - lokoiaD.mokmm;

lokoiaNorm.mokmm = normalize(lokoiaD.mokmm);
lokoiaNorm.noaamm = normalize(lokoiaD.noaamm);

plot(daterval, lokoiaNorm.mokmm)
hold on
plot(daterval, lokoiaNorm.noaamm)

%find # of peaks
[Npeaks, Nind_peaks] = findpeaks(lokoiaNorm.noaamm);
[Mpeaks, Mind_peaks] = findpeaks(lokoiaNorm.mokmm);

%find length of daterval in seconds (find omega)
daterlength = length(daterval)*5*60
omega_freq = length(Npeaks)/daterlength

%find amplitude of ocean
%---------avg amp ~ 166 from curve fitting
oceanAmp = 166/1000; %convert to meters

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



Gamma = vpa((8/(3*pi))*(1/2)*((Ab/Ac)^2)*(((omega_freq^2)*oceanAmp)/g));

r = vpa((1/(sqrt(2)*Gamma))*sqrt(-1 + sqrt(1 + 4*(Gamma^2))));
theta = acosd(vpa(r));

%amp of basin in meters -> 165999
basinAmp = vpa(r*oceanAmp);

%how to interpret phase shift???
phaseshift_degrees = theta %make sense of this??

%find time diff

time_diff = vpa(phaseshift_degrees/(omega_freq*360))