%This function calculates the RMSE of a prediction and observed data.
function rmse = rmse(forecast, observed)
    sub = forecast - observed;
    square = sub.^2;
     rmse = sqrt(mean(square));
end
