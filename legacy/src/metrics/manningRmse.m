%This fucntion calculates the RMSE between the observed fishpond discharge
%and the prediction via mannings equation using sontek data.
function [inflowRmse, inEqn, inMod, outflowRmse, outEqn, outMod] = manningRmse(SontekData, height)
    argoData = SontekData;
    positiveHeight = logical(positiveMatch(argoData.WaterLevelm));
    negativeHeight = logical(negativeMatch(argoData.WaterLevelm));
    argoData.WaterLevelm(negativeHeight) = 0.06;
    argoData.WaterLevelm = smoothdata(argoData.WaterLevelm);
    argoData.VelocityXcms = smoothdata(argoData.VelocityXcms);
    
    [inflow, outflow] = splitData(argoData.WaterLevelm, argoData.VelocityXcms);
    
    %outlfow
    outEqn = abs(discharge(outflow.vel, outflow.height, 2));
    outMod = openChannel(outflow.height, 2, 0.8);%0.6
    %RMSE
    outflowRmse = rmse(outMod, outEqn);
    
    
    %inflow 
    inEqn = discharge(inflow.vel, inflow.height, 2);
    inMod = openChannel(inflow.height, 2, 0.8);%0.8
    %RMSE
    inflowRmse = rmse(inMod, inEqn);
       
end