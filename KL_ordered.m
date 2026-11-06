function KL = KL_ordered(p,q)
    t = p .* (log(p) - log(q));
    t(p == 0) = 0;                  % 0 log 0 = 0 とする
    KL = sum(t,3);
    KL = KL(:);
end
