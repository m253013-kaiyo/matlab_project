clear; clc; close all;

%% 1. データの読み込みと設定
% ディレクトリ設定
 cd D:\mdata\SLP\monthly\ % 必要に応じてコメントアウトを解除してください
filename = 'slp.mon.mean.nc'; 

% データの読み込み
lon = ncread(filename, 'lon'); 
lat = ncread(filename, 'lat'); 
slp_raw = ncread(filename, 'slp'); 
time = ncread(filename, 'time'); 

% 時間軸の作成
time_datenum = double(time)/24 + datenum(1800,1,1,0,0,0);
[YY, MM, DD, HH, MI, SS] = datevec(time_datenum);

% グリッドの作成
[lon_grid, lat_grid] = ndgrid(lon, lat);
[nLon, nLat, ~] = size(slp_raw); 

%% 2. 前処理 (季節平均作成 -> 期間切り出し -> デトレンド)
fprintf('季節平均(ONDJFM)データの作成と期間抽出...\n');

% --- ★設定: 解析期間の指定★ ---
% ここを変更することで対象期間を切り替えます
analysis_start_year = 2008; %2007
analysis_end_year   = 2025; %2008
% ------------------------------

% 1. まず全期間のONDJFM平均を作成
years_unique = unique(YY);
calc_start_year = min(years_unique) + 1;
calc_end_year = max(years_unique);

slp_seasonal_list = []; 
valid_years_all = [];       

for yr = calc_start_year:calc_end_year
    idx_may= find(YY == yr       & MM == 5);
    idx_jun= find(YY == yr       & MM == 6);
    idx_jul= find(YY == yr       & MM == 7);
    idx_aug= find(YY == yr       & MM == 8);
    idx_sep= find(YY == yr       & MM == 9);
    idx_oct= find(YY == (yr-1) & MM == 10);
    idx_nov= find(YY == (yr) & MM == 11);
    idx_dec= find(YY == (yr-1) & MM == 12); 
    idx_jan = find(YY == yr       & MM == 1);  
    idx_feb = find(YY == yr       & MM == 2);  
    idx_mar = find(YY == yr       & MM == 3);
    
    if ~isempty(idx_oct) && ~isempty(idx_nov) && ~isempty(idx_dec) && ~isempty(idx_jan) && ~isempty(idx_feb) && ~isempty(idx_mar)
        data_3mon = cat(3, slp_raw(:,:,idx_dec), slp_raw(:,:,idx_jan), slp_raw(:,:,idx_feb)); % slp_raw(:,:,idx_oct), slp_raw(:,:,idx_nov),
        %data_mean = mean(data_3mon, 3, 'omitmissing');
         data_mean = slp_raw(:,:,idx_nov);
        slp_seasonal_list = cat(3, slp_seasonal_list, data_mean);
        valid_years_all = [valid_years_all; yr];
    end
end

% 2. 指定期間のみ切り出し (Filtering)
period_mask = (valid_years_all >= analysis_start_year) & (valid_years_all <= analysis_end_year);
if sum(period_mask) < 3
    error('指定された期間に含まれるデータが少なすぎます（3年以上必要です）。期間を確認してください。');
end
slp_seasonal_raw = slp_seasonal_list(:, :, period_mask);
valid_years = valid_years_all(period_mask);
[~, ~, nYears] = size(slp_seasonal_raw);
fprintf('解析対象期間: %d年 - %d年 (計%d年)\n', min(valid_years), max(valid_years), nYears);

% 3. トレンド除去 (指定期間内でデトレンド)
if exist('detrend3', 'file')
    slp_seasonal_detrended = detrend3(slp_seasonal_raw, valid_years);
else
    slp_temp = permute(slp_seasonal_raw, [3, 1, 2]); 
    slp_temp = reshape(slp_temp, nYears, []);
    slp_temp = detrend(slp_temp, 'linear');
    slp_temp = reshape(slp_temp, nYears, nLon, nLat);
    slp_seasonal_detrended = permute(slp_temp, [2, 3, 1]);
end

% 4. 平均値(Climatology)の除去 (指定期間の平均を引く)
clim_mean = mean(slp_seasonal_detrended, 3, 'omitmissing');
slp_anom = slp_seasonal_detrended - repmat(clim_mean, [1, 1, nYears]);

% 解析用の時間ベクトルを更新
date_vec = valid_years; 

%% 3. EOF解析用領域の切り出しと緯度重み付け (北緯70度以北)
fprintf('EOF用データの切り出しと重み付け (70N以北)...\n');

% 対象領域: 北緯70度以北
target_mask_eof = (lat_grid >= 60);
idx_target_eof = find(target_mask_eof);
[ii_eof, jj_eof] = ind2sub(size(lon_grid), idx_target_eof);

i_min_eof = min(ii_eof); i_max_eof = max(ii_eof);
j_min_eof = min(jj_eof); j_max_eof = max(jj_eof);

slp_eof_subset = slp_anom(i_min_eof:i_max_eof, j_min_eof:j_max_eof, :);
lon_eof_subset = lon_grid(i_min_eof:i_max_eof, j_min_eof:j_max_eof);
lat_eof_subset = lat_grid(i_min_eof:i_max_eof, j_min_eof:j_max_eof);
[nLonSub_eof, nLatSub_eof, nTimeSub] = size(slp_eof_subset); % nTimeSubは共通

% 緯度重み付け (EOF用)
lat_weight_map_eof = sqrt(cos(lat_eof_subset * pi / 180));
lat_weight_map_eof = real(lat_weight_map_eof); 
weights_3d_eof = repmat(lat_weight_map_eof, [1, 1, nTimeSub]);
slp_eof_weighted = slp_eof_subset .* weights_3d_eof;

%% 4. EOF解析 (主成分分析) - 70N以北
fprintf('EOF解析を実行中...\n');

X = permute(slp_eof_weighted, [3, 1, 2]); 
X = reshape(X, nTimeSub, nLonSub_eof * nLatSub_eof);
land_mask_eof = ~any(isnan(X), 1); 
X_valid = X(:, land_mask_eof);

% 共分散行列と固有値計算
if nTimeSub < sum(land_mask_eof)
    C = (X_valid * X_valid') / (nTimeSub - 1); 
    [E_time, D] = eigs(C, 5); 
    E_time = real(E_time); D = real(D);
    
    inv_sqrt_lambda = diag(1 ./ sqrt(diag(D) * (nTimeSub - 1)));
    EOFs_valid = X_valid' * E_time * inv_sqrt_lambda;
    PCs = E_time * sqrt(D * (nTimeSub - 1)); 
else
    C = (X_valid' * X_valid) / (nTimeSub - 1);
    [EOFs_valid, D] = eigs(C, 5);
    EOFs_valid = real(EOFs_valid); D = real(D);
    PCs = X_valid * EOFs_valid;
end

% PC標準化と符号調整
PCs = normalize(PCs); 
if max(PCs(:,1)) < abs(min(PCs(:,1))) % PC1の符号で判定
    PCs = PCs * -1;
    EOFs_valid = EOFs_valid * -1;
end

EOF_maps = nan(nLonSub_eof * nLatSub_eof, 5);
EOF_maps(land_mask_eof, :) = EOFs_valid;
EOF_maps = reshape(EOF_maps, nLonSub_eof, nLatSub_eof, 5);

% --- 寄与率の表示 ---
eigenvalues = diag(D);
total_variance = trace(C);
contribution_rates = (eigenvalues ./ total_variance) * 100;

fprintf('\n=== 各モードの寄与率 (70N以北) ===\n');
for k = 1:length(contribution_rates)
    fprintf('Mode %d: %.2f %%\n', k, contribution_rates(k));
end
fprintf('=======================\n');

%% 5. 相関・回帰用領域の切り出しと緯度重み付け (北緯20度以北)
fprintf('相関・回帰用データの切り出しと重み付け (20N以北)...\n');

% 対象領域: 北緯20度以北
target_mask_reg = (lat_grid >= 20);
idx_target_reg = find(target_mask_reg);
[ii_reg, jj_reg] = ind2sub(size(lon_grid), idx_target_reg);

i_min_reg = min(ii_reg); i_max_reg = max(ii_reg);
j_min_reg = min(jj_reg); j_max_reg = max(jj_reg);

slp_reg_subset = slp_anom(i_min_reg:i_max_reg, j_min_reg:j_max_reg, :);
lon_reg_subset = lon_grid(i_min_reg:i_max_reg, j_min_reg:j_max_reg);
lat_reg_subset = lat_grid(i_min_reg:i_max_reg, j_min_reg:j_max_reg);
[nLonSub_reg, nLatSub_reg, ~] = size(slp_reg_subset);

% 緯度重み付け (相関・回帰用)
% ※回帰マップを元の単位(hPa)に戻すために、ここでの重み付けマップを保持しておく
lat_weight_map_reg = sqrt(cos(lat_reg_subset * pi / 180));
lat_weight_map_reg = real(lat_weight_map_reg); 
weights_3d_reg = repmat(lat_weight_map_reg, [1, 1, nTimeSub]);
slp_reg_weighted = slp_reg_subset .* weights_3d_reg;

%% 6. 相関・回帰マップの計算と描画 (PC1とPC2のループ処理)
fprintf('PC1とPC2について相関・回帰マップの計算と描画を行います...\n');

proj_args = {'stereographic', 'lat', 90, 'long', 180, 'radius', 70}; % 描画範囲は共通設定
f_size = 20;
period_str = sprintf('%d-%d', min(valid_years), max(valid_years));

% 重み付けされた20N以北のデータを準備 (回帰計算用)
Data_2d_reg = reshape(permute(slp_reg_weighted, [3, 1, 2]), nTimeSub, []);

% 描画用データ準備 (経度0度と360度をつなぐ処理)
% EOF用 (70N以北)
lon_plot_eof = cat(1, lon_eof_subset, lon_eof_subset(1,:) + 360);
lat_plot_eof = cat(1, lat_eof_subset, lat_eof_subset(1,:));
% 相関・回帰用 (20N以北)
lon_plot_reg = cat(1, lon_reg_subset, lon_reg_subset(1,:) + 360);
lat_plot_reg = cat(1, lat_reg_subset, lat_reg_subset(1,:));

% --- PC1とPC2についてのループ ---
for mode_idx = 1:2
    fprintf('--- Mode %d の処理中 ---\n', mode_idx);
    
    target_PC = PCs(:, mode_idx); % 対象のPCを選択
    
    % 序数接尾辞の生成 (1st, 2nd)
    if mode_idx == 1
        ord_suffix = 'st';
    elseif mode_idx == 2
        ord_suffix = 'nd';
    else
        ord_suffix = 'th'; % 3以降に対応する場合
    end
    mode_str = sprintf('%d%s', mode_idx, ord_suffix);

    % === 相関・回帰計算 (20N以北 vs target_PC) ===
    % 相関
    Corr_vec = corr(Data_2d_reg, target_PC, 'Rows', 'pairwise');
    Corr_map = reshape(Corr_vec, nLonSub_reg, nLatSub_reg);

    % 回帰
    Reg_vec_weighted = (Data_2d_reg' * target_PC) / (nTimeSub - 1);
    Reg_map_weighted = reshape(Reg_vec_weighted, nLonSub_reg, nLatSub_reg);
    % 回帰係数を元の単位(hPa/std)に戻すために重み付けを解除
    Reg_map = Reg_map_weighted ./ lat_weight_map_reg;

    % === 描画 ===

    % --- Figure A: EOF空間パターン (70N以北) ---
    % 重み付けを解除して元のスケール感に戻す
    eof_unweighted = EOF_maps(:,:,mode_idx) ./ lat_weight_map_eof; 
    eof_plot_data = cat(1, eof_unweighted, eof_unweighted(1,:));

    figure('Color', 'w', 'Name', sprintf('EOF Mode %d', mode_idx)); 
    m_proj(proj_args{:});
    m_pcolor(lon_plot_eof, lat_plot_eof, eof_plot_data);
    shading flat;
    m_coast('color', 'k', 'linewidth', 1.5);
    m_grid('box', 'on', 'tickdir', 'in', 'xtick', 0:60:360, 'ytick', 20:20:80, 'fontsize', 12);
    colormap('jet');
    c = colorbar;
    c.Label.String = 'Eigenvector (Scaled)';
    clim([-0.05 0.05]); 
    title({[mode_str ' EOF mode of SLP (ONDJFM, >70N)'], ['Period: ', period_str]}, 'FontSize', f_size);
    set(gca, 'FontSize', f_size);

    % --- Figure B: PC時系列 ---
    figure('Color', 'w', 'Name', sprintf('PC%d Time Series', mode_idx)); 
    bar(date_vec, target_PC, 'FaceColor', [0.2 0.4 0.8]);
    xlim([min(date_vec)-1, max(date_vec)+1]);
    xlabel('Year', 'FontSize', f_size);
    grid on;
    title(sprintf('PC%d Time Series (ONDJFM)', mode_idx), 'FontSize', f_size);
    ylabel('Standardized Index', 'FontSize', f_size);
    set(gca, 'FontSize', f_size);

    % --- Figure C: 相関マップ (20N以北 vs target_PC) ---
    corr_plot_data = cat(1, Corr_map, Corr_map(1,:));

    figure('Color', 'w', 'Name', sprintf('Correlation PC%d', mode_idx)); 
    m_proj(proj_args{:}); % 描画範囲は共通設定(radius 70)を使用
    m_pcolor(lon_plot_reg, lat_plot_reg, corr_plot_data);
    shading flat;
    m_coast('color', 'k', 'linewidth', 1.5);
    m_grid('box', 'on', 'tickdir', 'in', 'xtick', 0:60:360, 'ytick', 20:20:80, 'fontsize', 12);
    colormap('jet');
    c = colorbar;
    clim([-0.8 0.8]);
    title(sprintf('Correlation (SLP ONDJFM >20N vs PC%d)', mode_idx), 'FontSize', f_size);
    set(gca, 'FontSize', f_size);

    % --- Figure D: 回帰マップ (20N以北 vs target_PC) ---
    reg_plot_data = cat(1, Reg_map, Reg_map(1,:));

    figure('Color', 'w', 'Name', sprintf('Regression PC%d', mode_idx)); 
    m_proj(proj_args{:}); % 描画範囲は共通設定(radius 70)を使用
    m_pcolor(lon_plot_reg, lat_plot_reg, reg_plot_data);
    shading flat;
    m_coast('color', 'k', 'linewidth', 1.5);
    m_grid('box', 'on', 'tickdir', 'in', 'xtick', 0:60:360, 'ytick', 20:20:80, 'fontsize', 12);
    colormap('jet');
    c = colorbar;
    c.Label.String = 'Anomaly (hPa/std)'; 
    clim([-4 4]); 
    title(sprintf('Regression (SLP ONDJFM anomaly >20N vs PC%d)', mode_idx), 'FontSize', f_size);
    set(gca, 'FontSize', f_size);

end

fprintf('全ての描画が完了しました。\n');