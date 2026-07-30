function dydt = myode(t,y, xt, ocFunc)
ocFunc = interp1(xt,ocFunc,t);
dydt = (1/TAU)*(ocFunc - y)