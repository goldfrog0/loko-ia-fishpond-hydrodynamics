function rvar = rcalc(base, w, amp)

%base is a vector containing the measurements of Ab, Ac, channel length,
%and radius
%
g = 9.81;
Chi = 0.5 + 0.75* (base(3)/base(4));
Gamma = (8/3*pi)*Chi*((base(1)/base(2))^2)*(((w^2)*amp)/g);
natF = sqrt((g/base(3))*(base(2)/base(1)));

inside = (1-((w^2)/(natF)))^2;

rvar = (1/sqrt(2))*(1/Gamma)*(sqrt(-inside + sqrt(inside^4 + 4*Gamma^2)));