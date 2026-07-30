function [Var1, Var2, daterval] = dateinterp1(data1, date1, data2, date2, initDate, endDate)
    %This function inputs are, two timeseries, a start and end date
    %The function returns interpolated data for both timeseries on the
    %selected interval
    
    %to change resolution change this variable
    resolution = years(0.1);
    %set up the interval of interpolation as a datetime interval
    daterval = datetime(initDate):resolution:datetime(endDate);
    sneaky = datetime('01/01/2009');
    %creates logical vector to index timeseries one
    matcher1 = isbetween(date1, initDate, sneaky);
    adate = date1(matcher1);
    adata = data1(matcher1);
    
    %creates logical vector to index timeseries two
    matcher2 = isbetween(date2, initDate, endDate);
    bdate = date2(matcher2);
    bdata = data2(matcher2);
    
    %interpolates data on the date interval
    Var1 = interp1(adate, adata, daterval, 'makima','extrap');
    Var2 = interp1(bdate, bdata, daterval, 'linear');
    
    %to plot interpolated data, use "daterval" as the x axis
end   