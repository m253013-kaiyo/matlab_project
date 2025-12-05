clear; clc; close all;

%% 1. データの読み込みと設定
% ディレクトリ設定 (適宜変更してください)
 cd D:\mdata\SLP\monthly\

filename = 'slp.mon.mean.nc'; % ファイル名

% データの読み込み
lon = ncread(filename, 'lon'); 
lat = ncread(filename, 'lat'); 
slp_raw = ncread(filename, 'slp'); % 変数名を sst3d0 -> slp_raw に変更
time = ncread(filename, 'time'); 

% 時間軸の作成 (1800-1-1 00:00:00 基準と仮定)
time_datenum = double(time)/24 + datenum(1800,1,1,0,0,0);
[YY, MM, DD, HH, MI, SS] = datevec(time_datenum);
date_vec = time_datenum; 

% グリッドの作成
[lon_grid, lat_grid] = ndgrid(lon, lat);
[nLon, nLat, nTime] = size(slp_raw); 

%% 2. 前処理 (トレンド除去・季節変動除去)
fprintf('前処理を実行中...\n');

% 2-1. トレンド除去 (detrend3関数が必要)
% ※ detrend3がない場合は、MATLAB標準の detrend を工夫して使う必要があります
if exist('detrend3', 'file')
    slp_detrended = detrend3(slp_raw, time);
else
    warning('detrend3関数が見つかりません。標準のdetrendで代用します(簡易処理)');
    slp_detrended = detrend(slp_raw, 'linear', 3); 
end

% 2-2. 季節変動の除去 (月別平均の除去)
slp_anom = nan(size(slp_detrended));
monthly_means = nan(nLon, nLat, 12);
[~, month_idx, ~] = datevec(date_vec);

for k = 1:12
    ind = (month_idx == k);
    % 月ごとの平均を計算
    monthly_means(:,:,k) = mean(slp_detrended(:,:,ind), 3, 'omitmissing');
    % 平均を引く
    slp_anom(:,:,ind) = slp_detrended(:,:,ind) - monthly_means(:,:,k);
end

% 2-3. 全期間平均(直流成分)の除去
overall_mean = mean(slp_anom, 3, 'omitmissing');
slp_anom = slp_anom - repmat(overall_mean, [1, 1, nTime]);

%% 3. 解析領域の切り出しと緯度重み付け
fprintf('データの切り出しと重み付け...\n');

% 対象領域: 北緯20度以北、全球
target_mask = (lat_grid >= 20);
idx_target = find(target_mask);

% インデックスから範囲を特定 (矩形切り出し)
[ii, jj] = ind2sub(size(lon_grid), idx_target);
i_min = min(ii); i_max = max(ii);
j_min = min(jj); j_max = max(jj);

% データの切り出し
slp_subset = slp_anom(i_min:i_max, j_min:j_max, :);
lon_subset = lon_grid(i_min:i_max, j_min:j_max);
lat_subset = lat_grid(i_min:i_max, j_min:j_max);
[nLonSub, nLatSub, nTimeSub] = size(slp_subset);

% --- 緯度重み付け (Latitude Weighting) ---
% 高緯度ほど面積が狭くなるため、sqrt(cos(lat)) を掛ける
lat_weight_map = sqrt(cos(lat_subset * pi / 180));

% ★重要: 異常値による複素数化を防ぐため real() を適用
lat_weight_map = real(lat_weight_map); 

% 3次元に拡張してデータを重み付け
weights_3d = repmat(lat_weight_map, [1, 1, nTimeSub]);
slp_weighted = slp_subset .* weights_3d;

%% 4. EOF解析 (主成分分析)
fprintf('EOF解析を実行中...\n');

% 行列の整形: (Time x Space)
X = permute(slp_weighted, [3, 1, 2]); 
X = reshape(X, nTimeSub, nLonSub * nLatSub);

% 欠損値(NaN)の処理
land_mask = ~any(isnan(X), 1); % 常に値がある地点のみ採用
X_valid = X(:, land_mask);

% 共分散行列の計算 (Dual formalism: 時間方向の共分散を使うと高速)
% (SpaceがTimeより多い場合、X*X' (Time x Time) の方が小さい)
if nTimeSub < sum(land_mask)
    C = (X_valid * X_valid') / (nTimeSub - 1); % 共分散行列
    [E_time, D] = eigs(C, 5); % 上位5モード
    
    % 固有値・固有ベクトルの実数化 (計算誤差除去)
    E_time = real(E_time);
    D = real(D);
    
    % 空間パターン(EOF)の復元: EOF = X' * E_time * D^-0.5
    % (特異値分解の数学的関係を利用)
    inv_sqrt_lambda = diag(1 ./ sqrt(diag(D) * (nTimeSub - 1)));
    EOFs_valid = X_valid' * E_time * inv_sqrt_lambda;
    
    % PCスコア: PC = X * EOF
    PCs = E_time * sqrt(D * (nTimeSub - 1)); % 規格化の定義によるが、標準的にはこれでOK
else
    % 空間方向が少ない場合は通常通り
    C = (X_valid' * X_valid) / (nTimeSub - 1);
    [EOFs_valid, D] = eigs(C, 5);
    EOFs_valid = real(EOFs_valid);
    D = real(D);
    PCs = X_valid * EOFs_valid;
end

% PCの標準化 (平均0, 分散1)
PCs = normalize(PCs); 

% 符号の統一 (EOF1が特定の極性を持つように調整、任意)
% ここではPC1の最大値が正になるように合わせる
if max(PCs(:,2)) < abs(min(PCs(:,1)))
    PCs = PCs * -1;
    EOFs_valid = EOFs_valid * -1;
end

% 空間パターンの再配置 (1次元 -> 2次元マップ)
EOF_maps = nan(nLonSub * nLatSub, 5);
EOF_maps(land_mask, :) = EOFs_valid;
EOF_maps = reshape(EOF_maps, nLonSub, nLatSub, 5);

%% 5. 相関・回帰マップの計算 (ベクトル化による高速化)
fprintf('相関・回帰マップを計算中...\n');

target_PC = PCs(:, 2); % 第1主成分

% データの整形 (Time x Space) ※重み付きデータ
Data_2d = reshape(permute(slp_weighted, [3, 1, 2]), nTimeSub, []);

% --- 相関マップ ---
% corr関数で一括計算 (重み付きのままでも相関係数は変わらないためOK)
Corr_vec = corr(Data_2d, target_PC, 'Rows', 'pairwise');
Corr_map = reshape(Corr_vec, nLonSub, nLatSub);

% --- 回帰マップ ---
% 回帰係数 (Regression) = Cov(X, Y) / Var(X)
% ここで X=PC(std=1), Y=Data なので、Reg = Cov(PC, Data)
% Dataは中心化されているので、 Reg = (Data' * PC) / (N-1)
Reg_vec = (Data_2d' * target_PC) / (nTimeSub - 1);
Reg_map_weighted = reshape(Reg_vec, nLonSub, nLatSub);

% ★重要: 回帰マップの重み付け解除★
% 解析データには sqrt(cos) が掛かっているため、物理量(hPa)に戻すには割る必要がある
Reg_map = Reg_map_weighted ./ lat_weight_map;

%% 6. 描画 (M_mapを使用)
fprintf('描画中...\n');

% --- 0度-360度の経度不連続(亀裂)を埋める処理 ---
% M_mapでpcolorを行う際、0度と360度の間に隙間ができるのを防ぐため、
% 第1次元(経度方向)の最初のデータを末尾にコピー(cat)してつなげます。

% 1. 座標データの拡張
% 経度: 最初の列の値に360を足して末尾に追加
lon_plot = cat(1, lon_subset, lon_subset(1,:) + 360);
% 緯度: 最初の列をそのまま末尾に追加
lat_plot = cat(1, lat_subset, lat_subset(1,:));

% 2. 表示用データの拡張
% EOFデータ (まず重みを除去してから拡張)
eof_unweighted = EOF_maps(:,:,2) ./ lat_weight_map;
eof_plot_data = cat(1, eof_unweighted, eof_unweighted(1,:));

% 相関データ
corr_plot_data = cat(1, Corr_map, Corr_map(1,:));

% 回帰データ
reg_plot_data = cat(1, Reg_map, Reg_map(1,:));

% --- 共通プロット設定 ---
% 北緯20度以北を表示 (中心90度、基準経度180度、半径70度)
proj_args = {'stereographic', 'lat', 90, 'long', 180, 'radius', 70};
f_size = 20; % フォントサイズ

% === Figure 1: EOF1 空間パターン ===
figure('Color', 'w'); % Position指定を削除
m_proj(proj_args{:});

m_pcolor(lon_plot, lat_plot, eof_plot_data);
shading flat;
m_coast('color', 'k', 'linewidth', 1.5);
% グリッド線 (0〜360まで60度刻み)
m_grid('box', 'on', 'tickdir', 'in', 'xtick', 0:60:360, 'ytick', 20:20:80, 'fontsize', 12);

colormap('jet');
c = colorbar;
c.Label.String = 'Eigenvector (Scaled)';
clim([-0.05 0.05]); % 必要に応じて調整してください
title('1st EOF mode of SLP', 'FontSize', f_size);
set(gca, 'FontSize', f_size);

% === Figure 2: PC1 時系列 ===
figure('Color', 'w'); % Position指定を削除
bar(date_vec, target_PC, 'FaceColor', [0.2 0.4 0.8]);
datetick('x', 'yyyy', 'keeplimits');
xlim([min(date_vec), max(date_vec)]);
grid on;
title('PC1 Time Series', 'FontSize', f_size);
ylabel('Standardized Index', 'FontSize', f_size);
set(gca, 'FontSize', f_size);

% === Figure 3: 相関マップ (Correlation) ===
figure('Color', 'w'); % Position指定を削除
m_proj(proj_args{:});

m_pcolor(lon_plot, lat_plot, corr_plot_data);
shading flat;
m_coast('color', 'k', 'linewidth', 1.5);
m_grid('box', 'on', 'tickdir', 'in', 'xtick', 0:60:360, 'ytick', 20:20:80, 'fontsize', 12);

colormap('jet');
c = colorbar;
clim([-0.8 0.8]);
title('Correlation (SLP vs PC1)', 'FontSize', f_size);
set(gca, 'FontSize', f_size);

% === Figure 4: 回帰マップ (Regression) ===
figure('Color', 'w'); % Position指定を削除
m_proj(proj_args{:});

m_pcolor(lon_plot, lat_plot, reg_plot_data);
shading flat;
m_coast('color', 'k', 'linewidth', 1.5);
m_grid('box', 'on', 'tickdir', 'in', 'xtick', 0:60:360, 'ytick', 20:20:80, 'fontsize', 12);

colormap('jet');
c = colorbar;
c.Label.String = 'Anomaly (hPa)'; 
clim([-4 4]); % 必要に応じて調整してください
title('Regression (SLP anomaly vs PC1)', 'FontSize', f_size);
set(gca, 'FontSize', f_size);

fprintf('完了。\n');