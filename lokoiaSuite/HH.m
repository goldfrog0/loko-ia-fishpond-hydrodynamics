function HH = (forecast, observed)
s_minus_o = forecast - observed;
s_o = forecast.*observed;

inside = (sum(s_minus_o.^2))./sum(s_o);

HH = sqrt(inside);