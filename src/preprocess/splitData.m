%This function splits data into the positive and negative  sections based
%on the velocity seed. This is primarily used to investigate the inflow and
%outflow of a channel separately.
%The output is a struct for inflow, with velocity and height, and the same
%for outflow.
function [inflow, outflow] = splitData(heightSeed, velocitySeed)
    %Seperates vectors as Inflow and Outflow
    outflowIndex = negativeMatch(velocitySeed);
    
     for i = 1:length(velocitySeed)
        outflow.height(i)= 0;
        inflow.height(i)= 0;
        
        outflow.vel(i)= 0;
        inflow.vel(i)= 0;
        
        if outflowIndex(i) 
            outflow.vel(i) = velocitySeed(i);
            outflow.height(i) = heightSeed(i);
            
            inflow.vel(i) = 0;
            inflow.height(i) = 0;
        else
            outflow.vel(i) = 0;
            outflow.height(i) = 0;
            
            inflow.vel(i) = velocitySeed(i);
            inflow.height(i) = heightSeed(i);
        end
    end
    
end
%replaces negative water height values with average height of water of
%positive values