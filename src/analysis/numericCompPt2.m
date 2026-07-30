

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


oceanF = @(x) a1*sin(b1*x+c1) + a2*sin(b2*x+c2) + a3*sin(b3*x+c3) +  a4*sin(b4*x+c4);

Qhat = 0.073;

TAU = (8/3*pi)*(1/2)*((Ab/g*(Ac^2)))*Qhat;
%Solve for ZetaB

rateZetaB = @(t,y) (1/TAU)*(oceanF(t) - y);

%ode setup

xt = linspace(0, 8063,8063);
ocFunc = oceanF(xt);

%tspan = [0 1e7];
%ic = 391;
%opts = odeset('RelTol', 1e-2, 'AbsTol', 1e-4);
%[t,y] = ode45(@(t,y) myode(t,y), tspan, ic, opts);

%first try
%[t,y] = ode45( @(t,y) (1/TAU)*(oceanF(t) - y) , [0,1e10], 391);