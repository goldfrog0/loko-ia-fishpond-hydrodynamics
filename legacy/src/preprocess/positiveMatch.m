%This function creates a logical vector, which tells you where the positive
%values are.
function logicalIn = positiveMatch(seedvec)
    logicalIn= 0;
    for i = 1:length(seedvec)
        logicalIn(i)= 0;
        if seedvec(i) > 0 
            logicalIn(i) = true;
        else
            logicalIn(i) = false;
        end
    end
   % X = seedvec(logicalIn);
    %Y = childvec(logicalIn);
end        