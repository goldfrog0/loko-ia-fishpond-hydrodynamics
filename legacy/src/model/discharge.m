function discharge_d = discharge(velvec, heightvec, crossarea)
    %calculate discharge as a function of water height, and measured velocity
    discharge_d = crossarea*heightvec.*(velvec*0.01);
end