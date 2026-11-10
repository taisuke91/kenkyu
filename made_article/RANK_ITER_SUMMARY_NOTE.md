---
title: "選ばれたランクと EM の回数を summary に出す"
subtitle: "varying・MovieLens・Jester の変更手順（.m ファイルはまだ書き換えていません）"
date: "2026-11-10"
header-includes: |
  ```{=latex}
  \usepackage{etoolbox}
  \AtBeginEnvironment{longtable}{\small}
  \usepackage{fvextra}
  \DefineVerbatimEnvironment{Highlighting}{Verbatim}{breaklines,breakanywhere,fontsize=\small,commandchars=\\\{\}}
  ```
---

\newpage

# 0. まとめ

> **要点**
>
> - **やりたいこと：** （1）MMGN・TraceNorm・MaxNorm が選んだランクを、varying の各条件で **mc の回数ぶんすべて** summary.txt に出す。（2）EB1・EB2 が選んだ EM の回数を記録して、varying（`export_sim_results`）と MovieLens・Jester（`export_results_ordered`）の summary に出す。
> - **今はなぜ出ないのか：** varying では、ランク（`rank_MMGN` など）と EM の回数（`cnt1`・`cnt2`）が **ループのたびに上書きされるただの数**になっていて、最後の 1 回ぶんしか残りません。MovieLens・Jester では、ランクは `R.rank` で渡していますが、EM の回数（`cnt1_ordered` など）は計算しているのに `export_results_ordered` に渡していません。
> - **直し方の考え方：** `export_sim_results` は「`<指標>_<手法>` という名前の、条件の数 × nmc の配列」を自動で読みます。そこで、`rank_MMGN`・`rank_Trace`・`rank_Max`・`iter_EB1`・`iter_EB2` という配列を作って毎回入れ、`export_sim_results` には「回数の指標」として `rank` と `iter` を足します。そうすると、平均の表・図・summary.mat は今の仕組みのまま作られます。summary.txt には、条件ごとの **すべての値・度数・中央値・範囲** を書く部分を足します。
> - **注意点は 3 つです。**
>     1. 関数の出力の名前を **`rhat_MMGN` などに変える**必要があります。同じ名前のままだと、配列が毎回ただの数で上書きされます。parfor（varying_rho・varying_s）では、エラーで止まります（§3.4）。
>     2. EM の回数は **0 になることがあります**（初期値がいちばん良かった場合）。`export_sim_results` は「0 = まだ回していない」とみなして捨てるので、回数の配列は **`zeros` ではなく `nan` で用意**し、回数の指標ではこの処理をしないようにします（§4.2）。
>     3. 過去の `outputs/` には、ランクと EM の回数は残っていません。**次に回すときから記録されます。**
> - **変えるファイル：** 必須は 7 つです（varying_*_ordered.m が 4 つ、`export_sim_results.m`、`export_results_ordered.m`、`movie_ordered.m` と `jester_ordered.m` は 1 行ずつ）。ほかに任意の変更が少しあります（§2 の表）。

# 1. 今どうなっているか

## 1.1 ランク（MMGN・TraceNorm・MaxNorm）

3 つの手法は、どれも観測を 80/20 に分けて、ランクの候補 `1:max_rank`（今は 1〜10）の中から検証の対数尤度がいちばん良いものを選びます。選んだランクは、ラッパー関数の 3 番目の出力です。

| ラッパー | 3 番目の出力 | 中で呼んでいる関数 |
|---|---|---|
| `MMGN_ordered.m` | `rank_MMGN` | `MMGN_ordered_auto` の `rhat` |
| `TraceNorm_ordered.m` | `rank_Trace` | `TraceNorm_ordered_auto` の `rhat` |
| `MaxNorm_ordered.m` | `rank_MaxNorm` | `MaxNorm_ordered_auto_modified` の `rhat` |

varying のスクリプトでは、たとえば `varying_p_ordered.m:93` で

```matlab
[pred_MMGN,Mhat_MMGN,rank_MMGN, theta_MMGN] = MMGN_ordered(Y,5,ind_omega,sigma,max_rank);
```

と受け取っています。`rank_MMGN` は 1 つの数で、次の mc で上書きされます。ほかの指標（`time_MMGN(ip,mc)` など）のように配列に入れていないので、**最後の 1 回ぶんしか残りません**。

## 1.2 EM の回数（EB1・EB2）

今の varying・MovieLens・Jester は、どれも `EB1_ordered_auto(Y,100,30,5)` と `EB2_ordered_auto(Y,100,30,5)` を使っています。この関数の 3 番目の出力 `cnt_pred` は、**検証で選んだ EM の回数 $T^*$** です。

- 観測を 80/20 に分け、80% で EM を 1 回ずつ回し、そのたびに 20% の検証の対数尤度を測ります（`EB1_ordered_auto.m:73-97`）。
- 測っているのは「それまでに $0, 1, 2, \dots$ 回更新したパラメータ」の成績なので、$T^*$ は **0 から 29** の値をとります（`cnt_test = cnt - 1`）。
- 最後に、観測すべてを使って EM を $T^*$ 回だけ回し直します（`EB1_ordered(Y,nmc,cnt_pred,k)`、106 行目）。**予測確率は、この $T^*$ 回の EM の結果から作られます。**

つまり、記録したいのは `cnt_pred`（スクリプトでの名前は `cnt1`・`cnt2`、MovieLens・Jester では `cnt1_ordered`・`cnt2_ordered`）です。

- varying：`cnt1`・`cnt2` はループのたびに上書きされます（ランクと同じ問題）。
- MovieLens・Jester：`cnt1_ordered`・`cnt2_ordered` はワークスペースに残っていますが、`R` に入れていないので、summary.txt・table_main.csv・metrics.mat には出てきません。

## 1.3 export_sim_results の仕組み（今回これを利用します）

`export_sim_results.m:74-101` は、呼び出したスクリプトのワークスペースから、`<指標>_<手法>` という名前の変数を **名前で探して** 読みます（`evalin('caller', ...)`）。

- 指標は `metrics`（61 行目）のリスト、手法は `opt.methods`（45 行目）のリストにあるものです。
- 変数の大きさは「条件の数 × nmc」（varying_p なら 5 × 100）でなければ読み飛ばします（84 行目）。
- 読んだ値は `S.<手法>.<指標>.raw / mean / sd / n` に入り、平均の CSV・図・summary.txt・summary.mat が **指標ごとに自動で** 作られます。
- 88 行目の `V(V == 0) = NaN;` で、**0 のままの所は「まだ回していない」とみなして捨てます**。

したがって、`rank_MMGN` などを「条件の数 × nmc」の配列にして `metrics` に `'rank'` と `'iter'` を足せば、大部分は今の仕組みで動きます。足りないのは、（a）0 を捨てる処理を回数では止めること、（b）summary.txt に「すべての値」を書くこと、の 2 つです。

# 2. 変更する場所の一覧

| ファイル | 変更 | 必須／任意 | 節 |
|---|---|---|---|
| `varying_p_ordered.m` | 配列を用意、出力の名前を変えて配列に入れる | 必須 | §3 |
| `varying_rank_ordered.m` | 同上 | 必須 | §3 |
| `varying_rho_ordered.m` | 同上（parfor） | 必須 | §3 |
| `varying_s_ordered.m` | 同上（parfor） | 必須 | §3 |
| `export_sim_results.m` | 指標を足す、0 の扱い、summary にすべての値 | 必須 | §4.1-4.4 |
| `export_sim_results.m` | Table 1 の形の表に列を足す、度数の CSV | 任意 | §4.5-4.6 |
| `export_results_ordered.m` | `R.iter` を受け取り、表と summary に出す | 必須 | §5 |
| `movie_ordered.m`・`jester_ordered.m` | `R.iter = ...` を 1 行足す | 必須 | §6.1 |
| `movie_ob_test.m`・`movie_test2.m` | `R.iter = ...` を 1 行足す | 任意 | §6.2 |
| varying と `export_sim_results.m` | 検証の段階で回した回数 `nrun` も記録 | 任意 | §9 |

`export_results_ordered.m` は `R.iter` がなくても動くように書くので、任意の 2 ファイルを直さなくてもエラーにはなりません。

# 3. varying のスクリプト（4 本とも同じ変更）

4 本の構造は同じです。ここでは `varying_p_ordered.m` で書き、ほかの 3 本の行番号と変数名は §3.3 の表にまとめます。

**行番号はすべて今のファイル（変更前）のものです。** 上から順に行を足すと下の行番号がずれるので、**下から**（EB2 → EB1 → MaxNorm → TraceNorm → MMGN → 配列の用意）の順に直すと、表の行番号のまま作業できます。

## 3.1 配列を用意する

`CE_unobs_TrueProb = zeros(...)`（varying_p では 65 行目）の次、`nbin = 10;` の前に足します。

```matlab
% 選ばれたランク（MMGN・TraceNorm・MaxNorm）と、検証で選んだ EM の回数 T*（EB1・EB2）
% EM の回数は 0 になることがあるので、zeros ではなく nan で用意する
% （export_sim_results は「0 = まだ回していない」とみなして捨てるため）
rank_MMGN  = nan(length(ps),nmc);
rank_Trace = nan(length(ps),nmc);
rank_Max   = nan(length(ps),nmc);
iter_EB1   = nan(length(ps),nmc);
iter_EB2   = nan(length(ps),nmc);
```

ランクは 1 以上なので `zeros` でも困りませんが、同じ扱いにするため `nan` にそろえます。途中で止めた場合も、まだ回していない所は `NaN` のまま残るので、平均や度数から自然に外れます。

## 3.2 出力の名前を変えて、配列に入れる

5 か所とも「呼び出しの行の出力の名前を変える」「`time_...` の次に 1 行足す」の 2 つです。

**MMGN**（varying_p の 93-94 行目）

```matlab
        [pred_MMGN,Mhat_MMGN,rhat_MMGN, theta_MMGN] = MMGN_ordered(Y,5,ind_omega,sigma,max_rank);
        time_MMGN(ip,mc) = toc(t0);
        rank_MMGN(ip,mc) = rhat_MMGN;   % 選ばれたランク
```

**TraceNorm**（110-111 行目）

```matlab
        [pred_Trace,Mhat_Trace,rhat_Trace, theta_Trace] = ...
            TraceNorm_ordered(Y,5,ind_omega,sigma,max_rank);
        time_Trace(ip,mc) = toc(t0);
        rank_Trace(ip,mc) = rhat_Trace;   % 選ばれたランク
```

**MaxNorm**（127-128 行目）

```matlab
        [pred_Max,Mhat_Max,rhat_Max, theta_Max] = MaxNorm_ordered(Y,5,ind_omega,sigma,max_rank);
        time_Max(ip,mc) = toc(t0);
        rank_Max(ip,mc) = rhat_Max;   % 選ばれたランク
```

**EB1**（144-145 行目）。呼び出しの行はそのままで、1 行足すだけです。

```matlab
        [SIGMA1,pred_EB1,cnt1, theta_EB1, Mhat_EB1] = EB1_ordered_auto(Y,100,30,5);
        time_EB1(ip,mc) = toc(t0);
        iter_EB1(ip,mc) = cnt1;   % 検証で選んだ EM の回数 T*（0 もありうる）
```

**EB2**（161-162 行目）

```matlab
        [mu2,SIGMA2,pred_EB2,cnt2, theta_EB2, Mhat_EB2] = EB2_ordered_auto(Y,100,30,5);
        time_EB2(ip,mc) = toc(t0);
        iter_EB2(ip,mc) = cnt2;   % 検証で選んだ EM の回数 T*（0 もありうる）
```

最後の `export_sim_results(...)` の行は **変えなくてよい**です（§4 の変更で、`rank_*` と `iter_*` を自動で読むようになります）。

## 3.3 4 本の行番号と変数名

表 A：ループと、配列を用意する場所

| スクリプト                 | ループ   | 添字・横軸の変数 | 用意を足す所 |
|----------------------------|----------|------------------|--------------|
| `varying_p_ordered.m`      | `for`    | `ip`・`ps`       | 65 行目の次  |
| `varying_rank_ordered.m`   | `for`    | `ir`・`rs`       | 60 行目の次  |
| `varying_rho_ordered.m`    | `parfor` | `ir`・`rhos`     | 60 行目の次  |
| `varying_s_ordered.m`      | `parfor` | `is`・`ss`       | 59 行目の次  |

表 B：直す行（呼び出しの行と、その次の `time_...` の行）

| スクリプト                 | MMGN   | TraceNorm | MaxNorm | EB1     | EB2     |
|----------------------------|--------|-----------|---------|---------|---------|
| `varying_p_ordered.m`      | 93-94  | 110-111   | 127-128 | 144-145 | 161-162 |
| `varying_rank_ordered.m`   | 89-90  | 106-107   | 123-124 | 140-141 | 157-158 |
| `varying_rho_ordered.m`    | 88-89  | 105-106   | 122-123 | 139-140 | 156-157 |
| `varying_s_ordered.m`      | 88-89  | 105-106   | 122-123 | 139-140 | 156-157 |

各スクリプトでは、§3.1 の `length(ps)` を横軸の変数（`rs`・`rhos`・`ss`）に、§3.2 の `(ip,mc)` をループの変数（`(ir,mc)`・`(is,mc)`）に置き換えてください。たとえば varying_s_ordered では `rank_MMGN = nan(length(ss),nmc);` と `rank_MMGN(is,mc) = rhat_MMGN;` です。

## 3.4 なぜ出力の名前を変えるのか

出力を `rank_MMGN` のまま受け取ると、次のことが起きます。

- **for のスクリプト（varying_p・varying_rank）：** `MMGN_ordered` を呼んだ時点で、用意した 5 × 100 の配列 `rank_MMGN` が、ただの数（たとえば 5）で **丸ごと上書き**されます。そのあと `rank_MMGN(ip,mc) = rank_MMGN;` を実行すると、その数を `(ip,mc)` の位置まで広げた配列ができます。これが毎回くり返されるので、最後に残るのは「最後の 1 回の値が `(1,1)` と `(5,100)` に入り、ほかは 0」の配列です。大きさは合っているので `export_sim_results` は読んでしまい、**エラーは出ずに、まちがった平均が出ます**。
- **parfor のスクリプト（varying_rho・varying_s）：** parfor は、ループの中の変数を「各回に 1 か所ずつ書き込む配列（スライス変数）」か「その回だけで使う一時変数」かに分けて、作業を複数のワーカーに分けます。同じ名前を両方の使い方にすると分けられないので、実行の前に **「parfor の変数 rank_MMGN を分類できません」というエラー**で止まります。

`rhat_MMGN` のように別の名前で受け取れば、どちらも起きません。`varying_rank_ordered.m` ではループの変数 `r`（真のランク）がすでにあるので、`r_MMGN` のような名前より `rhat_...` のほうが紛らわしくありません。EB の `cnt1`・`cnt2` は配列の名前（`iter_EB1`・`iter_EB2`）と違うので、そのままでかまいません。

# 4. export_sim_results.m

## 4.1 指標のリストに rank と iter を足す（61-66 行目を置き換え）

```matlab
metrics = {'hellinger_unobs', 'KL_unobs', 'MSE', 'time', 'hellinger', 'KL', ...
           'CE_unobs', 'ECE_unobs', 'ECEtrue_unobs', 'rank', 'iter'};
mlabel  = {'Hellinger (unobserved)', 'KL (unobserved)', 'Relative MSE of M', 'Time [s]', ...
           'Hellinger (all entries)', 'KL (all entries)', ...
           'Cross-entropy (unobserved)', 'ECE (unobserved, vs labels)', ...
           'ECE (unobserved, vs true prob.)', ...
           'Selected rank', 'Selected number of EM iterations'};
% 回数の指標：0 も正しい値になりうる（EM の回数 T* = 0）ので、「0 = 回していない」の扱いをしない
cmetrics = {'rank', 'iter'};
clabel   = {'選ばれたランク', '検証で選んだ EM の回数 T*'};
```

`mlabel` は `metrics` と同じ順に 2 つ足しています（図の縦軸の名前に使われます）。

これだけで、次のものが **今の仕組みのまま自動で** 作られます。

- `table_mean_rank.csv`・`table_sd_rank.csv`・`table_n_rank.csv`（`iter` も同じ）：行が手法、列が条件。
- `fig_rank_vs_p`・`fig_iter_vs_p`（png・pdf・fig）：条件ごとの平均の折れ線。`rank_*` を持つのは 3 手法、`iter_*` を持つのは EB1・EB2 だけなので、それぞれの図にはその手法だけが描かれます。
- summary.txt の `[rank] 平均（件数）`・`[iter] 平均（件数）` のブロック。
- `summary.mat` の `S.MMGN.rank.raw` など（条件の数 × nmc。**すべての値**がここに入るので、あとで Python や MATLAB から読めます）。

## 4.2 0 を捨てる処理を、回数の指標では行わない（88 行目を置き換え）

今の 88 行目：

```matlab
        V(V == 0) = NaN;                       % 回していない所（zeros のまま）は除く
```

を次の 3 行にします。

```matlab
        if ~any(strcmp(metrics{b}, cmetrics))
            V(V == 0) = NaN;                   % 回していない所（zeros のまま）は除く
        end
```

回数の指標では、§3.1 で `nan` で用意しているので、回していない所は最初から `NaN` です。すぐ下の 89 行目 `if all(isnan(V(:))), continue; end` も、そのまま「コメントアウトして回さなかった手法を除く」働きをします。

## 4.3 summary.txt に、条件ごとのすべての値を書く（198 行目の前に足す）

今の summary.txt を書く部分（184-198 行目）の、`fclose(fid);`（198 行目）の **直前** に足します。

```matlab
% 回数の指標（選ばれたランク・EM の回数）は、条件ごとにすべての値も書く
for b = 1:numel(cmetrics)
    cm = cmetrics{b};
    if ~any(cellfun(@(m) isfield(S.(m), cm), S.methods)), continue; end
    fprintf(fid, '\n[%s] %s：中央値・範囲・度数（値:回数）と、すべての値（mc の順）\n', ...
            cm, clabel{b});
    for j = 1:J
        if ~isfield(S.(S.methods{j}), cm), continue; end
        V = S.(S.methods{j}).(cm).raw;                % 条件の数 × nmc
        fprintf(fid, '%s\n', names{j});
        for ix = 1:nx
            v = V(ix, :);
            w = v(~isnan(v));                          % 回した所だけ
            if isempty(w), continue; end
            fprintf(fid, '  %-9s 中央値 %g, 範囲 [%g, %g], 度数 %s\n', xhdr{ix}, ...
                    median(w), min(w), max(w), countStr(w));
            for a = 1:25:numel(v)                      % 25 個ずつ改行して、すべての値を書く
                fprintf(fid, '  %-9s%s\n', '', sprintf(' %g', v(a:min(a+24, end))));
            end
        end
    end
end
```

- `xhdr` は 110 行目で作っている `'p=200'` などの文字列（条件の名前）をそのまま使っています。
- 値は mc = 1, 2, ... の順に並びます。まだ回していない所は `NaN` と書かれます。
- `v(a:min(a+24, end))` の `end` は、`min` の中にあっても `v` の長さを指します（MATLAB の決まり）。

## 4.4 度数の文字列を作る小さい関数（ファイルの最後に足す）

`writeTeX`（324-346 行目）の後ろ、ファイルの最後に足します。

```matlab
function s = countStr(w)
% 値ごとの回数を「値:回数」の形で並べた文字列にする（例 '4:3  5:94  6:3'）
u = unique(w(:))';                                     % 出てきた値（小さい順、横ベクトル）
c = arrayfun(@(a) sum(w == a), u);                     % それぞれの回数
s = strjoin(arrayfun(@(a, n) sprintf('%g:%d', a, n), u, c, 'UniformOutput', false), '  ');
end
```

## 4.5 （任意）Table 1 の形の表に、平均ランクと平均 EM 回数の列を足す（134-137 行目）

`table_at_p=1000.csv/.tex` にも出したい場合だけです。ランクを持たない手法（EB）や、EM の回数を持たない手法（MMGN など）は、CSV では `NaN`、TeX では `--` になります。

```matlab
tm   = {'KL_unobs', 'hellinger_unobs', 'CE_unobs', 'ECE_unobs', 'ECEtrue_unobs', 'time', ...
        'rank', 'iter'};
thdr = {'KL_unobs', 'Hellinger_unobs', 'CE_unobs', 'ECE_unobs', 'ECEtrue_unobs', 'Time_sec', ...
        'Rank_mean', 'EMiter_mean'};
ttex = {'KL', 'Hellinger', 'CE', 'ECE', 'ECE (true)', 'time', 'rank', 'EM iter.'};
tfmt = {'%.3f', '%.3f', '%.3f', '%.4f', '%.4f', '%.2f', '%.1f', '%.1f'};
```

## 4.6 （任意）度数の表を CSV にも出す（150 行目の次に足す）

論文用に「条件ごとに、どのランクが何回選ばれたか」の表がほしい場合です。手法ごとに `table_count_rank_MMGN.csv` などができます（行：条件、列：出てきた値、中身：回数）。

```matlab
% 回数の指標の度数表（行：条件、列：出てきた値）
for b = 1:numel(cmetrics)
    cm = cmetrics{b};
    for j = 1:J
        if ~isfield(S.(S.methods{j}), cm), continue; end
        V = S.(S.methods{j}).(cm).raw;
        u = unique(V(~isnan(V)))';                     % すべての条件をまとめて、出てきた値
        cntTab = zeros(nx, numel(u));
        for ix = 1:nx
            cntTab(ix, :) = arrayfun(@(a) sum(V(ix, :) == a), u);
        end
        writeCSV(fullfile(outdir, sprintf('table_count_%s_%s.csv', cm, S.methods{j})), ...
                 [{xname}, arrayfun(@(a) sprintf('%s=%g', cm, a), u, 'UniformOutput', false)], ...
                 xhdr, cntTab);
    end
end
```

`writeCSV` は 313 行目の既存の関数です（1 列目に `xhdr` の条件名、2 列目からが回数）。

# 5. export_results_ordered.m（MovieLens・Jester）

## 5.1 入力の説明に 1 行足す（11 行目の次）

```matlab
%     iter    : EM の回数（1×J。ない手法は NaN。省略してよい）
```

## 5.2 R.iter を受け取る（95 行目 `S.rank = R.rank(:);` の次に足す）

```matlab
if isfield(R, 'iter')
    S.iter = R.iter(:);          % EB で使った EM の回数（ない手法は NaN）
else
    S.iter = nan(J, 1);          % iter を渡さないスクリプトでも動くように
end
```

`isfield` で確かめているので、`R.iter` を足していない `movie_test2.m`・`movie_ob_test.m` もこのまま動きます。`S` は最後に `metrics.mat` に保存されるので、`S.iter` もそこに残ります。

## 5.3 table_main.csv に列を足す（161-163 行目を置き換え）

```matlab
hdr  = {'Method','Rank','EM_iter','Accuracy','Accuracy_pm1','Prob_pm1', ...
        'CrossEntropy_test','CrossEntropy_train','ECE_mean','MAE','RMSE','Time_sec','nInf_test'};
data = [S.rank S.iter S.accuracy S.accuracy1 S.prob_pm1 S.CE_test S.CE_train ...
        S.ECE_mean S.MAE S.RMSE S.time S.nInf];
```

`Rank` の隣に `EM_iter` を入れたので、3 列目より右は 1 つずつずれます。CSV を **列の名前で** 読んでいれば影響はありませんが、**列の番号で** 読んでいるものがあれば直してください。ずらしたくなければ、`'EM_iter'` と `S.iter` をそれぞれ一番最後（`'nInf_test'` と `S.nInf` の後ろ）に置いてもかまいません。

## 5.4 summary.txt に列を足す（419-425 行目を置き換え）

```matlab
fprintf(fid, '%-10s %5s %6s %9s %9s %9s %10s %10s %8s %7s %7s %9s\n', ...
        'Method', 'Rank', 'EMiter', 'Accuracy', ...
        'Acc(+-1)', 'P(+-1)', 'CE_test', 'CE_train', 'ECE', 'MAE', 'RMSE', 'Time[s]');
for j = 1:J
    fprintf(fid, '%-10s %5g %6g %9.4f %9.4f %9.4f %10.4f %10.4f %8.4f %7.4f %7.4f %9.2f\n', ...
            names{j}, S.rank(j), S.iter(j), ...
            S.accuracy(j), S.accuracy1(j), S.prob_pm1(j), S.CE_test(j), S.CE_train(j), ...
            S.ECE_mean(j), S.MAE(j), S.RMSE(j), S.time(j));
end
fprintf(fid, '(Rank = 選ばれたランク, EMiter = EB で使った EM の回数。ない手法は NaN)\n');
```

変えたのは、見出しに `%6s` と `'EMiter'`、各行に `%6g` と `S.iter(j)` を足したことと、最後の説明の 1 行だけです。

# 6. MovieLens・Jester のスクリプト

## 6.1 movie_ordered.m・jester_ordered.m（必須）

`R.rank = ...` の行（`movie_ordered.m:156`、`jester_ordered.m:145`）の次に 1 行足します。

```matlab
% EB で選んだ EM の回数 T*（比較手法は NaN）
R.iter    = [NaN, NaN, NaN, cnt1_ordered, cnt2_ordered];
```

`R.names = {'MaxNorm','TraceNorm','MMGN','EB1','EB2'}` と同じ順です。`cnt1_ordered`・`cnt2_ordered` は、すでに 44・49 行目（Jester は 38・43 行目）で `EB*_ordered_auto` から受け取っている $T^*$ なので、ほかの所は変えなくてよいです。

## 6.2 movie_ob_test.m・movie_test2.m（任意）

§5.2 のおかげで、直さなくても動きます。表に出したい場合だけ、`R.rank = ...` の次に足します。

```matlab
% movie_ob_test.m（139 行目の次）：names = {'MMGN','EB1','EB2','EB2_l'}
R.iter    = [NaN, cnt1_ordered, cnt2_ordered, cnt2_ordered_l];

% movie_test2.m（118 行目の次）：names = {'MMGN','EB1','EB2'}
R.iter    = [NaN, cnt1_ordered, cnt2_ordered];
```

ただし、**`_auto` ではない `EB*_ordered` の `cnt` は意味が少し違います**。`EB1_ordered(Y,100,20,5)` の `cnt` は「実際に回した EM の回数」で、止まる条件（`EPS_*`）の既定値が 0 なので、ふつうは `max_iter` と同じ値（20 や 10）になります。`movie_ob_test` の EB2_l と `movie_test2` の EB1・EB2 がこれにあたります。どちらも「最終の推定に使った EM の回数」なので、同じ列に並べてかまいません。

# 7. 確かめ方（数秒で終わります）

シミュレーションは回さずに、`export_sim_results` の変更（§4）だけを確かめる方法です。次の関数を `test_export_counts.m` という名前で保存して、コマンドウィンドウで `test_export_counts` と打ちます。関数の中で変数を作るので、**今のワークスペースは変わりません**（`startup.m`・`finish.m` の自動保存にも影響しません）。

```matlab
function test_export_counts
% export_sim_results の rank・iter の表示を、架空の小さいデータで確かめる
ps  = [200 400];
nmc = 4;
hellinger_unobs_MMGN = rand(2,4);  hellinger_unobs_EB1 = rand(2,4);
time_MMGN = rand(2,4);             time_EB1 = rand(2,4);
rank_MMGN = [5 5 4 5; 5 6 5 5];
iter_EB1  = [0 3 2 3; 4 4 NaN NaN];   % 0 が数えられ、NaN（回していない）が除かれるか
export_sim_results(ps, 'p', 'test_export', 'outdir', fullfile(tempdir, 'test_export'));
end
```

コマンドウィンドウに表示される summary.txt の最後が、次のようになっていれば正しく動いています（`hellinger_unobs` などの値は乱数なので毎回変わります）。

```text
[rank] 平均（件数）
MMGN             4.75(4)        5.25(4)

[iter] 平均（件数）
EB1                 2(4)           4(2)

[rank] 選ばれたランク：中央値・範囲・度数（値:回数）と、すべての値（mc の順）
MMGN
  p=200     中央値 5, 範囲 [4, 5], 度数 4:1  5:3
            5 5 4 5
  p=400     中央値 5, 範囲 [5, 6], 度数 5:3  6:1
            5 6 5 5

[iter] 検証で選んだ EM の回数 T*：中央値・範囲・度数（値:回数）と、すべての値（mc の順）
EB1
  p=200     中央値 2.5, 範囲 [0, 3], 度数 0:1  2:1  3:2
            0 3 2 3
  p=400     中央値 4, 範囲 [4, 4], 度数 4:2
            4 4 NaN NaN
```

確かめる点は 2 つです。

1. `[iter]` の p=200 の平均が **2（件数 4）** になっていること。0 を捨てていたら 2.67（件数 3）になります（§4.2 の確認）。
2. p=400 の件数が **2** で、すべての値の行に `NaN NaN` が出ていること（回していない所が平均から除かれ、並びには残る）。

`export_results_ordered` の変更（§5）は、MovieLens か Jester を次に回したときに、summary.txt の表に `EMiter` の列が出ていることで確かめられます。

# 8. 結果の読み方

## 8.1 選ばれたランク

> **要点：** 真のランクは varying_p・varying_rho・varying_s では $r=5$ です。度数を見れば、「どの条件で、どのくらいの割合で 5 を選べているか」「小さく選びがちか、大きく選びがちか」がわかります。

- **varying_rank_ordered** では、真のランクが `rs = 1:2:15` まで変わりますが、ランクの候補は `1:max_rank = 1:10` です。**$r = 11, 13, 15$ では、正しいランクはそもそも選べません**（10 以下に張り付くはずです）。この条件の Hellinger や KL を読むときは、この点を書き添えるとよいです。
  - varying_rank では、summary の行の名前 `rank=5` は **真のランク**（横軸の条件）で、並んでいる値が **選ばれたランク** です。
- 観測が少ない（$\rho$ が小さい）・信号が弱い（$s$ が小さい）条件では、検証データで細かい構造を見分けにくいので、**小さいランクが選ばれやすい**のがふつうです。そうなっていれば、成績の悪さの説明の 1 つになります。
- 平均だけでは「5 と 6 が半々」と「1 と 10 が半々」の区別がつかないので、論文などでは平均よりも **度数（§4.3 や §4.6 の表）** を載せるのがおすすめです。

## 8.2 EM の回数 $T^*$

> **要点：** $T^*$ は 0〜29 の値です。$T^*$ が 27 以上のときは、上限（30 回）に当たって止まっています。$T^* = 0$ は「EM を 1 回も回さない初期値がいちばん良かった」という意味です。

- **上限に当たったかどうか：** `EB*_ordered_auto` は、いちばん良い回数から 3 回（`patience = 3`）続けて良くならなければ止まります。$T^* \le 26$ ならこの「3 回続けて良くならない」を確かめてから止まっています。$T^* \ge 27$ のときは、確かめる前に上限の 30 回に達しています。**もっと回せばさらに良い回数があったかもしれない**ので、$T^* \ge 27$ が多い条件があれば、`max_iter` を増やすことを考えます。
- **$T^* = 0$：** 検証の対数尤度が、初期値（$\Sigma = I$、$\theta$ は評価の全体の分布から決めたもの）でいちばん良かった場合です。最終のあてはめでも EM は回さず、初期値のまま予測します。観測が少ない条件（$\rho = 0.1$ など）で多ければ、「その条件では EM を回すとすぐ学習データに合わせすぎてしまう」ことを示しています。
- **計算時間との関係：** EB の時間の大部分は EM です。`_auto` は、検証の段階で約 $T^* + 4$ 回（上限は 30 回）、あてはめ直しで $T^*$ 回、合わせて **約 $2T^* + 4$ 回**の EM を回します。条件ごとの EB の時間の違いは、$T^*$ の違いでかなり説明できるはずです。
- **MovieLens・Jester：** 1 回の実行なので、手法ごとに 1 つの数です。以前の固定の回数（10 回や 20 回）と比べると、検証で選ぶ前の設定がどのくらい良かったかがわかります。

# 9. （任意）検証の段階で回した EM の回数も記録する

§8.2 の「約 $T^* + 4$ 回」を推測ではなく実際の数で出したい場合です。`EB*_ordered_auto` の最後の出力 `outs` の `outs.nupdate`（$0, 1, \dots$ の並び）の長さが、検証の段階で回した EM の回数 `nrun` です。

**varying（EB1 の例、varying_p の 144-145 行目）**

```matlab
        [SIGMA1,pred_EB1,cnt1, theta_EB1, Mhat_EB1, outs1] = EB1_ordered_auto(Y,100,30,5);
        time_EB1(ip,mc) = toc(t0);
        iter_EB1(ip,mc) = cnt1;                    % 検証で選んだ EM の回数 T*
        nrun_EB1(ip,mc) = numel(outs1.nupdate);    % 検証の段階で回した EM の回数
```

EB2 は出力が 1 つ多いので、`[mu2,SIGMA2,pred_EB2,cnt2, theta_EB2, Mhat_EB2, outs2] = ...` として `nrun_EB2(ip,mc) = numel(outs2.nupdate);` です。§3.1 に `nrun_EB1 = nan(length(ps),nmc);` と `nrun_EB2` を足します。

**export_sim_results.m**（§4.1 のリストに 1 つずつ足すだけ）

```matlab
metrics  = { ..., 'rank', 'iter', 'nrun'};
mlabel   = { ..., 'Selected rank', 'Selected number of EM iterations', ...
            'EM iterations in validation'};
cmetrics = {'rank', 'iter', 'nrun'};
clabel   = {'選ばれたランク', '検証で選んだ EM の回数 T*', '検証の段階で回した EM の回数'};
```

EB で実際に回した EM の合計は `nrun + iter` です。`nrun = 30` かつ `iter >= 27` なら上限に当たっています（§8.2）。
