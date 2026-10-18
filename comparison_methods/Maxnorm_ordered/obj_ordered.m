function obj = obj_ordered(y, k, theta, m, f)

obj = 0;
for i=1:k
    mi = m(y == i);
    obj = obj - sum(log(probInterval(theta(i+1)-mi, theta(i)-mi, f)));
    
end
end