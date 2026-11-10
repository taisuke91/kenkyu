function [Y0, obs0, info] = netflix_subset(movie, user, rating, opts)
% NETFLIX_SUBSET  Netflix Prize の評価データから、行=映画・列=ユーザー の部分行列を作る
%
%   [Y0, obs0, info] = netflix_subset(movie, user, rating, opts)
%
%   全体（17,770 × 480,189）は密行列にできない（倍精度で約68GB）ので、
%   映画 nMovies 本と、ユーザー nUsers 人を選ぶ。
%
%   opts のフィールド（すべて省略可）
%     nMovies        : 選ぶ映画数（既定 1500）。行数 p
%     movieSelect    : 'top'（既定）… 評価件数の多い順に選ぶ
%                      'random'     … 条件を満たす映画から無作為に選ぶ
%     minMovieRatings: movieSelect = 'random' のとき、全体で何件以上評価されている映画を候補にするか（既定 1000）
%                      小さくすると評価の少ない映画が入り、部分行列がかなり疎になる
%     nUsers         : 選ぶユーザー数（既定 1000）。列数 q
%                      EB 法の Σ は q×q なので、q を大きくすると重くなる。p > q を推奨
%     userSelect     : 'random'（既定）… 条件を満たすユーザーから無作為に選ぶ
%                      'top'          … 評価件数の多い順に選ぶ（密になるが偏る）
%     minUserRatings : userSelect = 'random' のとき、選んだ映画の中で何件以上評価しているユーザーを候補にするか（既定 20）
%     seed           : 映画・ユーザー抽出の乱数シード（既定 0）
%
%   出力
%     Y0   : p×q の評価行列（未評価は 0）。MovieLens のスクリプトの Y0 と同じ形
%     obs0 : p×q の観測の有無（1 = 評価あり）
%     info : 選んだ映画ID・ユーザーID、観測率など

if nargin < 4, opts = struct(); end
def = struct('nMovies', 1500, 'nUsers', 1000, ...
    'movieSelect', 'top', 'minMovieRatings', 1000, ...
    'userSelect', 'random', 'minUserRatings', 20, 'seed', 0);
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opts, fn{k}), opts.(fn{k}) = def.(fn{k}); end
end

% 映画・ユーザーの抽出専用の乱数ストリーム
% （グローバルな乱数を使わないので、後の rng('default') からの学習/テスト分割に影響しない）
s = RandStream('mt19937ar', 'Seed', opts.seed);

% 1. 映画を選ぶ
% movieは評価された映画のidを順に記録したもの
% cntMはmovieのidごとに評価された回数を記録したもの
% isSelMは評価されていたらtrueになる
% inMはそれぞれの評価がMに選ばれているかどうか

cntM = accumarray(double(movie), 1);
switch opts.movieSelect
    case 'top'
        [~, ord] = sort(cntM, 'descend');
        selM = sort(ord(1:min(opts.nMovies, nnz(cntM))));
    case 'random'
        candM = find(cntM >= opts.minMovieRatings);
        if numel(candM) < opts.nMovies
            error('評価が %d 件以上の映画は %d 本しかありません', opts.minMovieRatings, numel(candM));
        end
        selM = sort(candM(randperm(s, numel(candM), opts.nMovies)));
    otherwise
        error('movieSelect は ''top'' か ''random'' です');
end
isSelM = false(numel(cntM), 1);
isSelM(selM) = true;
inM = isSelM(movie);

% 2. ユーザーを選ぶ（選んだ映画の中での評価件数で判定）
cntU = accumarray(double(user(inM)), 1, [double(max(user)), 1]);
switch opts.userSelect
    case 'random'
        cand = find(cntU >= opts.minUserRatings);
        if numel(cand) < opts.nUsers
            error('条件を満たすユーザーが %d 人しかいません', numel(cand));
        end
        selU = sort(cand(randperm(s, numel(cand), opts.nUsers)));
    case 'top'
        [~, ordU] = sort(cntU, 'descend');
        selU = sort(ordU(1:opts.nUsers));
    otherwise
        error('userSelect は ''random'' か ''top'' です');
end
colOf = zeros(numel(cntU), 1); %選ばれたユーザーは1,2,...そうでなければ0
colOf(selU) = 1:numel(selU);
rowOf = zeros(numel(cntM), 1); %選ばれた映画は1,2,...そうでなければ0
rowOf(selM) = 1:numel(selM);

% 3. 部分行列に詰める
keep = inM & colOf(user) > 0; %それぞれの評価で、M,userが選ばれていたらtrueになる
r = rowOf(movie(keep)); %評価されたmovie(評価の個数分ある)のうち、Trueだけ取り出して、その映画が行列では何番目かを入れたベクトル
c = colOf(user(keep));
p = numel(selM); q = numel(selU);
Y0 = zeros(p, q);
Y0(sub2ind([p, q], r, c)) = double(rating(keep)); %sub2indは(行, 列)を通し番号に変換((r,c)がベクトルのため必要)
obs0 = double(Y0 > 0);

info = struct();
info.movieID  = selM;          % Y0 の i 行目 = 映画ID movieID(i)
info.userID   = selU;          % Y0 の j 列目 = ユーザーID userID(j)
info.p = p; info.q = q;
info.nObs = nnz(obs0);
info.density = info.nObs / (p * q);
info.ratingHist = accumarray(Y0(obs0 == 1), 1, [5, 1])' / info.nObs;
info.opts = opts;
fprintf('部分行列: %d 映画 × %d ユーザー, 評価 %d 件, 観測率 %.2f%%\n', ...
    p, q, info.nObs, 100 * info.density);
fprintf('評価値の割合 (1〜5): %s\n', mat2str(round(1000 * info.ratingHist) / 1000));
end
