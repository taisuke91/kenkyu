function [movie, user, rating] = netflix_read_combined(dataDir, fileIdx, cacheFile)
% NETFLIX_READ_COMBINED  Kaggle版 Netflix Prize の combined_data_*.txt を読み込む
%
%   [movie, user, rating] = netflix_read_combined(dataDir)
%   [movie, user, rating] = netflix_read_combined(dataDir, fileIdx, cacheFile)
%
%   dataDir   : combined_data_1.txt ~ combined_data_4.txt が入っているフォルダ
%   fileIdx   : 読むファイル番号（既定 1:4）。動作確認なら 1 だけにすると速い
%   cacheFile : 読み込み結果の保存先（既定 dataDir/netflix_ratings.mat）
%               2回目以降はこれを読むだけなので数秒で終わる
%
%   出力（評価1件 = 1行の縦ベクトル）
%     movie  : 映画ID   (int32, 1 ~ 17770)
%     user   : ユーザーID (int32, 1 ~ 2649429。番号は飛び飛び)
%     rating : 評価値   (int8, 1 ~ 5)
%
%   ファイル形式：
%     1:                     <- 映画IDの行（末尾がコロン）
%     1488844,3,2005-09-06   <- ユーザーID,評価値,日付
%   1億行を fgetl で1行ずつ読むと遅いので、16MB ずつ fread して
%   「映画IDの行」で区切った塊ごとに sscanf でまとめて数値化する。

if nargin < 2 || isempty(fileIdx),   fileIdx = 1:4; end
if nargin < 3 || isempty(cacheFile), cacheFile = fullfile(dataDir, 'netflix_ratings.mat'); end

if exist(cacheFile, 'file')
    fprintf('キャッシュを読み込みます: %s\n', cacheFile);
    S = load(cacheFile, 'movie', 'user', 'rating', 'fileIdx');
    if isequal(S.fileIdx(:), fileIdx(:))
        movie = S.movie; user = S.user; rating = S.rating;
        return;
    end
    fprintf('キャッシュのファイル番号が違うので読み直します\n');
end

chunkBytes = 16 * 2^20;         % 一度に読むバイト数
nAlloc = 101e6;                 % 全データは 100,480,507 件
movie  = zeros(nAlloc, 1, 'int32');
user   = zeros(nAlloc, 1, 'int32');
rating = zeros(nAlloc, 1, 'int8');
n = 0;

for f = fileIdx(:)'
    fname = fullfile(dataDir, sprintf('combined_data_%d.txt', f));
    fid = fopen(fname, 'r');
    if fid < 0, error('ファイルが開けません: %s', fname); end
    t0 = tic;
    curMovie = int32(0);        % 塊をまたいで「今どの映画の行か」を覚えておく
    rest = zeros(0, 1, 'uint8');% 前の塊の、改行で終わっていない端数
    atEnd = false;
    while ~atEnd
        buf = fread(fid, chunkBytes, '*uint8');
        atEnd = numel(buf) < chunkBytes;
        buf = [rest; buf];
        if ~atEnd
            lastNL = find(buf == 10, 1, 'last');
            if isempty(lastNL), rest = buf; continue; end
            rest = buf(lastNL+1:end);
            buf  = buf(1:lastNL);
        end
        if isempty(buf), continue; end

        % 映画IDの行を探す：コロンの位置から行頭まで戻る（IDは最大5桁なので数文字）
        colon = find(buf == 58);
        nh = numel(colon);
        hs = zeros(nh, 1);              % 映画ID行の先頭位置
        mid = zeros(nh, 1, 'int32');    % その映画ID
        for k = 1:nh
            s = colon(k);
            while s > 1 && buf(s-1) ~= 10, s = s - 1; end
            hs(k) = s;
            mid(k) = int32(sscanf(char(buf(s:colon(k)-1)'), '%d'));
        end

        % 映画ID行で区切った塊ごとに評価の行を数値化する
        segStart = [1; colon + 1];
        segEnd   = [hs - 1; numel(buf)];
        segMovie = [curMovie; mid];
        for k = 1:numel(segStart)
            if segEnd(k) < segStart(k), continue; end
            seg = buf(segStart(k):segEnd(k));
            v = sscanf(char(seg'), '%d,%d,%*d-%*d-%*d');
            m = numel(v) / 2;
            % 行数との照合（読み落としがあれば止める）
            nLines = sum(seg == 10) + (seg(end) ~= 10);
            nBlank = sum(seg(1:end-1) == 10 & seg(2:end) == 10) + double(seg(1) == 10);
            if m ~= nLines - nBlank || segMovie(k) == 0
                error('%s の解析に失敗しました（%d 行中 %d 行しか読めませんでした）', fname, nLines - nBlank, floor(m));
            end
            v = reshape(v, 2, m);
            idx = n + (1:m);
            movie(idx)  = segMovie(k);
            user(idx)   = int32(v(1, :));
            rating(idx) = int8(v(2, :));
            n = n + m;
        end
        if nh > 0, curMovie = mid(end); end
    end
    fclose(fid);
    fprintf('%s: 読み込み完了（累計 %d 件, %.1f 秒）\n', fname, n, toc(t0));
end

movie  = movie(1:n);
user   = user(1:n);
rating = rating(1:n);

fprintf('キャッシュに保存します: %s\n', cacheFile);
save(cacheFile, 'movie', 'user', 'rating', 'fileIdx', '-v7.3');
end
