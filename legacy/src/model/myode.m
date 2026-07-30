function dydt = myode(t,y)

channel_len = 37.5;
channel_width = 1.65;

Qhat = 0.073;

Ab = 50*112.471; %from kumu Lelemia cfd presentation
%Ac is the channel CROSS-SECTION (width x depth), not the plan area.
%This previously read channel_width*channel_len, which is the channel's
%surface footprint (61.9 m^2) rather than its cross-section (~0.27 m^2).
%tau goes as 1/Ac^2, so that was a factor of ~52,000. Depth is the mean of
%the Sontek WaterLevel record; it is tidal, so this is an approximation.
channel_depth = 0.165;
Ac = channel_width*channel_depth;
g = 9.81;
TAU = (8/(3*pi))*(1/2)*(Ab/(g*Ac^2))*Qhat;


a1 =       166.9; 
b1 =     0.02185;  
c1 =      0.4943;  
a2 =       122.5;  
b2 =     0.04222;  
c2 =      -2.851;  
a3 =       73.44; 
b3 =     0.02031;  
c3 =      -1.823;  
a4 =       33.91;  
b4 =   0.0004795; 
c4 =       4.189; 


oceanF = a1*sin(b1*t+c1) + a2*sin(b2*t+c2) + a3*sin(b3*t+c3) +  a4*sin(b4*t+c4);

dydt = (1/TAU)*(oceanF - y);
end