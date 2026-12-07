function [Yobs,W,X] = movielens_activity_panel(fname,min_active)
%
% A real binary panel built from the MovieLens 100K ratings (with
% timestamps): units = users, periods = weeks,
%   Y_it = 1 if user i rated at least one movie in week t, 0 otherwise.
% There is no treatment in these data (W = 0); this panel is used in
% causal_realdata.m to run the placebo check when no panel.csv is given.
%
% Input:
%   fname:       ratings file (user, item, rating, timestamp), e.g. 'movielens100K'
%   min_active:  keep users who are active in at least min_active weeks [2]
%
% Output:
%   Yobs:  binary matrix (users times weeks)
%   W:     zeros (no treatment)
%   X:     [] (no covariates)
%
    if nargin < 2
        min_active = 2;
    end
    movie = dlmread(fname); %fileを読み込む
    user = movie(:,1);
    ts = movie(:,4);
    week = floor((ts-min(ts))/(7*24*3600))+1; %week is a vector that contains 1,2,3,...
    p = max(user);
    q = max(week);
    Yobs = zeros(p,q); %panal dataのmoviedataを作成
    Yobs(sub2ind([p q],user,week)) = 1;
    Yobs = Yobs(sum(Yobs,2) >= min_active,:); %観測している週が少ないアイテムは除外
    W = zeros(size(Yobs));
    X = [];
end
