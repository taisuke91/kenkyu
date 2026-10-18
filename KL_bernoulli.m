function KL = KL_bernoulli(p,q) %p,qはベクトルの前提
    KL = zeros(size(p));

    idx = (p > 0); %一応p=0でも発散しないように調整
    KL(idx) = KL(idx) + p(idx).*log(p(idx)./q(idx));

    idx = (p < 1); %一応p=1でも発散しないように調整
    KL(idx) = KL(idx) + (1-p(idx)).*log((1-p(idx))./(1-q(idx)));
end
