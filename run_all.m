function run_all(varargin)
% run_all : スクリプトを順番に実行する（放置して回す用）
%
%   例）run_all('movie_ordered', 'jester_ordered')
%       run_all('varying_p_ordered', 'varying_rank_ordered', 'varying_rho_ordered', 'varying_s_ordered')
%
% ・1 つずつ別のワークスペースで動くので、前のスクリプトの変数は残らない（clear は不要）
% ・エラーが出ても、次のスクリプトに進む
% ・各スクリプトの変数は outputs/workspace_<名前>_<日時>.mat に保存する
%   （終わった後、コマンドウィンドウのワークスペースには残らないので、load で読む）
% ・リポジトリのフォルダ（データや comparison_methods がある場所）で実行すること

for k__ = 1:numel(varargin)
  run_one(varargin{k__});
end
fprintf('==== すべて終了 %s\n', char(datetime));
end


function run_one(name__)
% スクリプトはこの関数のワークスペースで動き、関数が終わると変数は消える。
% スクリプトの変数と名前がぶつからないように、ここで使う変数は __ で終わる名前にしている。
fprintf('==== %s 開始 %s\n', name__, char(datetime));
try
  run(name__);
catch err__
  fprintf(2, '==== %s でエラー：\n%s\n', name__, getReport(err__));
end

% エラーで止まった場合も、途中までの変数が残るように保存する
if ~isfolder('outputs')
  mkdir('outputs');
end
file__ = fullfile('outputs', ['workspace_' name__ '_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm')) '.mat']);
save(file__, '-v7.3');
fprintf('==== %s 終了 %s（変数は %s）\n', name__, char(datetime), file__);
end
