% startup.m : MATLAB を起動するときに自動で実行される（userpath のフォルダに置く）
%
% 前回の終了時に finish.m が記録したフォルダに移り、
% そこにある workspace_autosave.mat を読み込む。

autosave__rec = fullfile(userpath, 'last_workspace_folder.txt');

if isfile(autosave__rec)
    autosave__dir = strtrim(fileread(autosave__rec));

    if isfolder(autosave__dir)
        cd(autosave__dir);                                   % 前回のフォルダに戻る
        autosave__file = fullfile(autosave__dir, 'workspace_autosave.mat');
        if isfile(autosave__file)
            load(autosave__file);                            % 前回のワークスペースを読み込む
            fprintf('前回のワークスペースを読み込みました: %s\n', autosave__file);
        end
    else
        fprintf('前回のフォルダが見つかりません: %s\n', autosave__dir);
    end
end

clear autosave__*      % ここで使った変数は消す
