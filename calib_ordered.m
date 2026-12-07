function C = calib_ordered(pred, Y0, test, nbin, Ptrue)
% 順序データの予測確率の較正（ECE）と交差エントロピーを計算する。
% 定義は movie_ordered.m（122-193 行目）、export_results_ordered.m と同じ。
%
% pred : 予測確率（p×q×k。pred(i,j,c) = P(Y_ij = c)）
% Y0 : 正解（p×q、1..k）
% test : 評価するセル（p×q の logical。シミュレーションでは ~obs ＝ 未観測のセル）
% nbin : ビンの数（MovieLens と同じ 10）
% Ptrue :（省略可）真の確率（p×q×k）。渡すと、真の累積確率で測った ECE も計算する
%
% C.ECE, C.ECE_mean : 閾値ごとの ECE（1×(k-1)）と、その平均
% C.CE : 交差エントロピー
% C.LIK : 正解のカテゴリの予測確率の平均 mean(P(Y = y))
% C.acc : Accuracy（予測確率が最大のカテゴリが正解と一致した割合）
% C.ECEtrue, C.ECEtrue_mean : 真の累積確率で測った ECE（Ptrue を渡したときだけ）
% C.cnt, C.sF, C.sA : ビンごとの件数、予測の和、実際の数（(k-1)×nbin）
k = size(pred, 3);
P = reshape(pred, [], k);
P = P(test(:), :); % 評価するセルだけ（n×k）
y = Y0(test);
y = y(:);
n = numel(y);
F = cumsum(P, 2); % 累積予測確率（n×k）, F(:,c) = P(Y <= c)(n次元)
C.ECE = nan(1, k-1);
C.cnt = zeros(k-1, nbin);
C.sF = zeros(k-1, nbin);
C.sA = zeros(k-1, nbin);
for c = 1:k-1
    bin = min(nbin, max(1, ceil(F(:,c)*nbin))); %各要素が入るbin(n次元)
    C.cnt(c,:) = accumarray(bin, 1, [nbin 1])'; %各binについて、[nbin 1]の行列(ベクトル)について、bin番目の要素に1を足していく
    C.sF(c,:) = accumarray(bin, F(:,c), [nbin 1])'; %各binにFの値を足す
    C.sA(c,:) = accumarray(bin, double(y <= c), [nbin 1])'; %予測値がcとなる確率がbinの時、real valueに応じて、0 or 1を足す
    C.ECE(c) = sum(abs(C.sF(c,:) - C.sA(c,:))) / n;
end
C.ECE_mean = mean(C.ECE);
py = P(sub2ind(size(P), (1:n)', y)); % 正解のカテゴリの予測確率（n次元）
C.CE = mean(-log(py));
C.LIK = mean(py); % 正解のカテゴリの予測確率の平均（大きいほど良い）
[~, yhat] = max(P, [], 2); % 予測確率が最大のカテゴリ（最頻値の予測。同じ値なら小さい番号）
C.acc = mean(yhat == y); % Accuracy（export_results_ordered.m の Accuracy と同じ定義）
if nargin >= 5 && ~isempty(Ptrue)
    T = reshape(Ptrue, [], k);
    T = cumsum(T(test(:), :), 2); % 真の累積確率
    C.ECEtrue = nan(1, k-1);
    for c = 1:k-1
        bin = min(nbin, max(1, ceil(F(:,c)*nbin)));
        sT = accumarray(bin, T(:,c), [nbin 1])';
        C.ECEtrue(c) = sum(abs(C.sF(c,:) - sT)) / n;
    end
    C.ECEtrue_mean = mean(C.ECEtrue);
end
end