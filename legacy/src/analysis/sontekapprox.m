%coeef
 a1 =     0.06471;
       b1 =       103.1;
       c1 =      -2.184;
       a2 =     0.04471;
       b2 =         156;
       c2 =      0.2244;
       a3 =     0.02536;
       b3 =      0.5529;
       c3 =       -1.97;

Timeargo = 1:length(argoDischarge);

sontekApprox = @(x) a1*sin(b1*x+c1) + a2*sin(b2*x+c2) + a3*sin(b3*x+c3);

clf
plot(Timeargo, argoDischarge)
hold on
plot(Timeargo, sontekApprox(Timeargo))