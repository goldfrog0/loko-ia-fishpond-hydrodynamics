%OCEANFUNCTION  Tidal forcing term interpolated from a sampled ocean signal.
%
%   INCOMPLETE - does not run as written: TAU is never defined in this scope.
%   Kept as a record of the intended interpolated-forcing variant. The working
%   version is myode.m, which hard-codes both TAU and the fitted ocean series.
%   Was previously named `myode` inside this file, colliding with myode.m;
%   renamed to match the filename.
function dydt = oceanfunction(t, y, xt, ocFunc)
ocFunc = interp1(xt,ocFunc,t);
dydt = (1/TAU)*(ocFunc - y)