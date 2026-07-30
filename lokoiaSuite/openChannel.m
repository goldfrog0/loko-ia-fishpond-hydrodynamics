%This function calculates thee discharge of an open channel using only a
%height vector
function Q= openChannel(height, width, angle)
    n = 0.012; %frictional resistance FIXED%
    b = width; %FIXED%
    y = height; %VARIABle influenced pond shape%
    A = b*y; %cross sectional area%
    p = b + 2*y; %wetted perimeter%
    Q = (0.01)*(angle^0.5)*(A.^(5/3))./(n*(p.^(2/3))); %useinput data to calculate discharge%
end