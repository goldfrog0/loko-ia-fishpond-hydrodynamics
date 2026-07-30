function Q= openChannel(height, width)
    n = 0.012; %frictional resistance FIXED%
    b = width; %FIXED%
    y = height; %VARIABle influenced pond shape%
    A = b*y; %cross sectional area%
    p = b + 2*y; %wetted perimeter%
    Q = (1.26)*(A.^(5/3))./(n*(p.^(2/3))); %use sontek data to compare equation%
end