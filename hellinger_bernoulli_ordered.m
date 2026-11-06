function hellinger = hellinger_bernoulli_ordered(p,q)
hellinger = sum((sqrt(p) - sqrt(q)).^2, 3);
end
