% finish.m : MATLAB を終了するときに自動で実行される（userpath のフォルダに置く）
%
% ・今のフォルダ（pwd）に workspace_autosave.mat という名前でワークスペースを保存する
%   （毎回同じ名前なので、前回の分は新しいものに置き換わる）
% ・どのフォルダに保存したかを userpath の last_workspace_folder.txt に記録する
%   （次に起動したとき、startup.m がこれを読んでそのフォルダに戻る）
%
% ここで使う変数は autosave__ で始まる名前にして、保存する変数から外している。

try
    autosave__dir  = pwd;
    autosave__file = fullfile(autosave__dir, 'workspace_autosave.mat');

    % 保存する変数：autosave__ で始まるもの以外
    autosave__vars = who;
    autosave__vars = autosave__vars(~startsWith(autosave__vars, 'autosave__'));

    if isempty(autosave__vars)
        % ワークスペースが空なら、古い保存ファイルは消しておく（前回の分が読み込まれないように）
        if isfile(autosave__file)
            delete(autosave__file);
        end
    else
        % -v7.3：2GB を超える変数も保存できる形式
        save(autosave__file, autosave__vars{:}, '-v7.3');
        fprintf('ワークスペースを保存しました: %s\n', autosave__file);
    end

    % 保存したフォルダを記録する
    autosave__fid = fopen(fullfile(userpath, 'last_workspace_folder.txt'), 'w');
    fprintf(autosave__fid, '%s', autosave__dir);
    fclose(autosave__fid);

catch autosave__err
    % 保存に失敗しても終了はできるようにする。メッセージを 3 秒表示する
    fprintf(2, '自動保存に失敗しました: %s\n', autosave__err.message);
    pause(3);
end
