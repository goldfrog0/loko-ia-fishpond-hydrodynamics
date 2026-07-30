%OUTFLOW  Manning discharge with the slope term folded into a fixed constant.
%   Earlier two-argument variant of openChannel, kept because it is the form
%   used to fit against the Sontek record. openChannel takes the slope as a
%   third argument instead. The function was previously named `openChannel`
%   inside this file, which shadowed the real openChannel.m; renamed to match
%   the filename.
function Q = outflow(height, width)
    n = 0.012; %frictional resistance FIXED%
    b = width; %FIXED%
    y = height; %VARIABle influenced pond shape%
    A = b*y; %cross sectional area%
    p = b + 2*y; %wetted perimeter%
    Q = (1.26)*(A.^(5/3))./(n*(p.^(2/3))); %use sontek data to compare equation%
end