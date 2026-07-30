function HH = HH_measure(forecast, observed)
s_minus_o = forecast - observed;
s_o = forecast.*observed;
numerator = (s_minus_o - s_o).^2;
HH = sqrt(sum(numerator)/ sum(s_o));
