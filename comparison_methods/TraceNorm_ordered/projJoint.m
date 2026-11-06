function [x, projData] = projJoint(x, d1, d2, radius, delta_xi, projTol, projData)
% x = [vec(M); xi] を「核ノルムの球 × 間隔つきの順序制約」に射影する
% 直積集合なので、M の部分と xi の部分を別々に射影すればよい
pq = d1*d2;
x(1:pq) = projNucnorm(x(1:pq), d1, d2, radius, projTol, projData);
x(pq+1:end) = pava(x(pq+1:end), delta_xi); % M：核ノルムの球へ
% xi：順序制約へ
end