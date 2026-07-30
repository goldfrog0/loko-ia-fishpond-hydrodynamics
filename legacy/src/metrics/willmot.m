function willskill = willmot(mod,obs)
numerator = sum(abs(mod - obs).^2)
denomenator = sum((abs(mod - mean(obs)) + abs(obs - mean(obs))).^2)

willskill = 1 - numerator/denomenator;