function norm_data = normalize(data)

    mean_data = mean(data);

    norm_data = data - mean_data;
end