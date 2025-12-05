clear; close all; clc;

%% 1. データの読み込みと設定 (SLP用)
% ファイルパス
%slp_nc_file = "D:\mdata\SLP\monthly\slp.mon.mean.nc";
vwnd_nc_file = 'D:\mdata\SLW\vwnd.10m.mon.mean.nc';
fprintf('SLPデータを読み込んでいます...\n');
try
    % SLP NetCDFファイルの読み込み
    lon_slp_orig = ncread(vwnd_nc_file, 'lon'); % 0-357.5
    lat_slp = ncread(vwnd_nc_file, 'lat');     % -87.5-87.5
    slp_full_timeseries = ncread(vwnd_nc_file, 'vwnd');     % (lon, lat, time)
    time_slp_raw = ncread(vwnd_nc_file, 'time'); % hours since 1800-01-01
catch ME
    error('SLPデータの読み込みに失敗しました。パスやファイル名、変数名を確認してください。\nエラー: %s', ME.message);
end

% 経度ベクトルの末尾に 360 を追加 (元は 0 から 357.5 のため)
lon_slp = [lon_slp_orig; 360];
% SLPデータの1列目（0度）を末尾（360度として）に複製
slp_full_timeseries = cat(1, slp_full_timeseries, slp_full_timeseries(1, :, :));
% slp_full_timeseries の次元は (lon, lat, time) = (193, 94, ~1000) になる

% 時間データをdatetimeに変換
time_datetime_slp = datetime(1800, 1, 1) + hours(time_slp_raw);

[nLon, nLat, nTime] = size(slp_full_timeseries); % SLPデータの最終的な次元

fs = 12; % サンプリング周波数 (月あたり12)

% 解析期間の設定 (SICの期間に合わせて2012.07 - 2025.05)
start_date_analysis = datetime(2012, 7, 1);
end_date_analysis = datetime(2025, 5, 1);

start_idx_slp = find(time_datetime_slp == start_date_analysis);
end_idx_slp = find(time_datetime_slp == end_date_analysis);

if isempty(start_idx_slp) || isempty(end_idx_slp)
    error('指定されたSLP解析期間の開始日または終了日が見つかりません。期間を確認してください。');
end

% 対象期間の月インデックスを作成 (fillmissing/detrending用)
current_analysis_dates = time_datetime_slp(start_idx_slp:end_idx_slp);
target_month_indices_slp = month(current_analysis_dates);

% --- スペクトル解析設定 ---
window_len = 96; % 窓長 (96ヶ月 = 8年)
noverlap = 48;   % オーバーラップ (48ヶ月 = 4年)
nfft = 256;      % FFT点数
% 周期範囲: 13ヶ月 ～ 96ヶ月
period_min = 13;
period_max = 96;

fprintf('データ読み込みと設定が完了しました。\n');

%% 2. 前処理とスペクトル解析 (2ndピーク対応 - SLP用)
% ★parfor用に、結果を一時的に保存するセル配列を用意
total_pixels = nLat * nLon;
results_cell = cell(total_pixels, 1); % 各ピクセル(i)の結果を格納するセル配列

fprintf('SLPデータを整形中...\n');
% (lon, lat, time) -> (lat, lon, time) に permute してreshapeすると、グリッド処理しやすい
slp_perm = permute(slp_full_timeseries, [2 1 3]); % (lat, lon, time)
slp_reshaped = reshape(slp_perm, nLat*nLon, nTime); % (grid_points, time)

fprintf('各グリッドのスペクトル解析を実行中 (13-96 months)...\n');

parfor i = 1:total_pixels
    
    % 初期値設定 (このワーカーでの結果)
    temp_dominant_period = 0;
    temp_significance = 0;
    temp_second_dominant_period = 0;
    temp_second_significance = 0;

    % データ抽出
    full_ts = slp_reshaped(i, :); 
    target_ts = full_ts(start_idx_slp:end_idx_slp)'; 
    
    if all(isnan(target_ts)) || std(target_ts, 'omitnan') == 0
        results_cell{i} = {0,0,0,0}; % NaNまたは定数の場合は0を格納
        continue; 
    end
    if any(isnan(target_ts))
        target_ts = fillmissing(target_ts, 'linear', 'EndValues', 'nearest');
    end
    if std(target_ts) == 0
        results_cell{i} = {0,0,0,0}; % 定数の場合は0を格納
        continue; 
    end
    
    % --- 月別デトレンド・標準化 ---
    processed_series = zeros(size(target_ts));
    for m = 1:12
        idx_m = find(target_month_indices_slp == m);
        if isempty(idx_m), continue; end
        mon_data = target_ts(idx_m);
        if std(mon_data) == 0
            processed_series(idx_m) = 0;
        else
            d_data = detrend(mon_data); 
            processed_series(idx_m) = (d_data - mean(d_data)) / std(d_data);
        end
    end
    if std(processed_series) == 0
        results_cell{i} = {0,0,0,0}; % 定数の場合は0を格納
        continue; 
    end
    
    % --- FFT (pwelch) ---
    [pxx, f] = pwelch(processed_series, window_len, noverlap, nfft, fs);
    
    valid_idx = f > 0;
    f_valid = f(valid_idx);
    pxx_valid = pxx(valid_idx);
    T_months = (1 ./ f_valid) * 12;
    
    % ターゲット範囲 (13 - 96ヶ月)
    target_mask = (T_months >= period_min) & (T_months <= period_max);
    if ~any(target_mask)
        results_cell{i} = {0,0,0,0}; % ターゲット範囲にピークがない場合は0を格納
        continue; 
    end
    
    % --- 分散保存パワー (f * PSD) ---
    variance_preserving_power = f_valid .* pxx_valid;
    target_metric = variance_preserving_power(target_mask);
    T_target = T_months(target_mask);
    target_indices = find(target_mask); 
    
    % findpeaksで上位2つを取得
    [pks, locs] = findpeaks(target_metric, 'SortStr', 'descend', 'NPeaks', 2);
    
    for k = 1:length(pks)
        current_peak_val = pks(k);
        local_idx = locs(k);
        current_period = T_target(local_idx);
        
        global_idx = target_indices(local_idx);
        
        neighbors = [global_idx-3, global_idx-2, global_idx-1, global_idx+1, global_idx+2, global_idx+3];
        neighbors = neighbors(neighbors >= 1 & neighbors <= length(pxx_valid));
        
        if isempty(neighbors)
            noise_level = 0;
        else
            noise_vals = f_valid(neighbors) .* pxx_valid(neighbors);
            noise_level = median(noise_vals);
        end
        
        is_sig = current_peak_val > (2 * noise_level); 
        
        if k == 1
            temp_dominant_period = current_period;
            if is_sig, temp_significance = 1; end
        elseif k == 2
            temp_second_dominant_period = current_period;
            if is_sig, temp_second_significance = 1; end
        end
    end
    % このワーカーで計算された結果をセル配列に格納
    results_cell{i} = {temp_dominant_period, temp_significance, temp_second_dominant_period, temp_second_significance};
end

fprintf('SLP解析完了。結果をマップに統合中...\n');

% ★parforループ終了後、results_cellから最終マップを再構築
DominantPeriodMap_slp = zeros(nLat, nLon); 
SignificanceMap_slp = zeros(nLat, nLon);
SecondDominantPeriodMap_slp = zeros(nLat, nLon); 
SecondSignificanceMap_slp = zeros(nLat, nLon);

for i = 1:total_pixels
    [row, col] = ind2sub([nLat, nLon], i); % リシェイプ前の(lat, lon)インデックスに戻す
    
    result = results_cell{i};
    DominantPeriodMap_slp(row, col) = result{1};
    SignificanceMap_slp(row, col) = result{2};
    SecondDominantPeriodMap_slp(row, col) = result{3};
    SecondSignificanceMap_slp(row, col) = result{4};
end

fprintf('マップ統合完了。描画します。\n');

%% 3. マッピング (M_mapを使用した極座標出力)
% カラーマップ定義 (SICと同じものを使用)
cmap = [
    1.0 1.0 1.0;   % white (0ヶ月用 = ピークなし)
    1.0 0.0 0.0;   % red
    1.0 0.5 0.0;   % orange
    1.0 1.0 0.0;   % yellow
    0.0 1.0 0.0;   % green
    0.0 0.6 0.0;   % dark green
    0.0 0.0 1.0;   % blue
    0.29 0.0 0.51; % indigo
    0.56 0.0 1.0;  % violet
];

% --- Figure 1: 1st Dominant Peak for SLP ---
figure('Visible','on', 'Color', 'w', 'Position', [100, 100, 800, 700]);
m_proj('stereographic','lat',90,'long',-45,'radius',35); % 北極中心のステレオ図法

% SLPデータには陸域NaNがないため、直接m_pcolor
% ピークなしの0値をNaNにして透明にするか、白で表示するか
% ここでは0をNaNにすることで、陸域が背景色になるようにします
PlotMap1_slp = DominantPeriodMap_slp; 
PlotMap1_slp(PlotMap1_slp == 0) = NaN; % ピークなしの海域をNaNにして透明にする

m_pcolor(lon_slp, lat_slp, PlotMap1_slp);
shading flat; % 色を滑らかにする
colormap(gca, cmap);
c1 = colorbar;
c1.Label.String = 'Period (Months)';
c1.FontSize = 25;
clim([0 96]); % カラーバーの範囲は0から96ヶ月
title(sprintf("Vwind 1st Dominant Period (%s-%s)", datestr(start_date_analysis, 'yyyy.mm'), datestr(end_date_analysis, 'yyyy.mm')), 'FontSize', 25);

m_coast('color','k', 'LineWidth', 2.5); % 海岸線
m_grid('box', 'on', 'tickdir', 'in', 'xtick', -180:30:180, 'ytick', 60:10:90); % グリッド線

hold on;
% 有意な領域を等高線で表示
% SignificanceMap_slp は (lat, lon) 次元なので、そのままm_contour
if any(SignificanceMap_slp(:) == 1)
    m_contour(lon_slp, lat_slp, double(SignificanceMap_slp), [0.5 0.5], 'k', 'LineWidth', 1.0);
end
hold off;

% --- Figure 2: 2nd Dominant Peak for SLP ---
figure('Visible','on', 'Color', 'w', 'Position', [950, 100, 800, 700]);
m_proj('stereographic','lat',90,'long',-45,'radius',35);

PlotMap2_slp = SecondDominantPeriodMap_slp;
PlotMap2_slp(PlotMap2_slp == 0) = NaN; % ピークなしの海域をNaNにして透明にする

m_pcolor(lon_slp, lat_slp, PlotMap2_slp);
shading flat;
colormap(gca, cmap);
c2 = colorbar;
c2.Label.String = 'Period (Months)';
c2.FontSize = 25;
clim([0 96]);
title(sprintf("Vwind 2nd Dominant Period (%s-%s)", datestr(start_date_analysis, 'yyyy.mm'), datestr(end_date_analysis, 'yyyy.mm')), 'FontSize', 25);

m_coast('color','k', 'LineWidth', 2.5);
m_grid('box', 'on', 'tickdir', 'in', 'xtick', -180:30:180, 'ytick', 60:10:90);

hold on;
if any(SecondSignificanceMap_slp(:) == 1)
    m_contour(lon_slp, lat_slp, double(SecondSignificanceMap_slp), [0.5 0.5], 'k', 'LineWidth', 1.0);
end
hold off;

fprintf('SLPスペクトル解析マップの描画が完了しました。\n');

%% 4. 任意地点のスペクトル詳細解析 (座標指定またはクリック)
fprintf('詳細解析を開始します...\n');

% --- 1. 座標の指定 (クリック実装も可ですが、ここでは指定値を使用) ---
% ※M_map上でのginputは座標変換が必要で複雑になるため、
%   ここでは指定座標(Lon, Lat)を使用する形にしています。
lon_click = 75; 
lat_click = 75;

% --- 2. 最寄りのグリッドを探す ---
[~, ix] = min(abs(lon_slp - lon_click));
[~, iy] = min(abs(lat_slp - lat_click));

target_lon = lon_slp(ix);
target_lat = lat_slp(iy);
fprintf('選択された座標: Lon=%.2f, Lat=%.2f (Index: ix=%d, iy=%d)\n', target_lon, target_lat, ix, iy);

% --- 3. データの抽出とベクトル化 ---
% slp_full_timeseries は (lon, lat, time) の次元
raw_data_point = squeeze(slp_full_timeseries(ix, iy, :));

% 解析期間(start_idx_slp ~ end_idx_slp)のみを切り出す
data_vec = raw_data_point(start_idx_slp:end_idx_slp);
data_vec = double(data_vec(:)); % 確実に倍精度の列ベクトルにする

% --- 4. 時間ベクトルの作成 ---
% 全期間のtime_datetime_slpから、解析期間分を切り出す
time_vec = time_datetime_slp(start_idx_slp:end_idx_slp);
time_vec = time_vec(:); % 列ベクトルに統一

% 念のためデータ長チェック
if length(data_vec) ~= length(time_vec)
    error('データベクトルと時間ベクトルの長さが一致しません。インデックスを確認してください。');
end

% --- 5. パラメータ設定とスペクトル解析関数の呼び出し ---
period_range = [13, 96]; % 解析したい周期範囲
title_str = sprintf('V-Wind Spectrum: Lon=%.1f, Lat=%.1f', target_lon, target_lat);

% ★作成した共通関数を呼び出し
plot_grid_spectrum2(data_vec, time_vec, period_range, title_str);

% --- 6. 時系列データのプロット (確認用) ---
figure('Color', 'w', 'Position', [100, 100, 800, 400]);
hold on;

% プロット用データ (正規化する場合)
% ※物理量そのものを見たい場合は normalize を外してください
ts_to_plot = normalize(data_vec); 
%ts_to_plot = data_vec; 
% ★追加: 12ヶ月移動平均の計算
ts_mov_avg = movmean(ts_to_plot, 12);

% 1. 生データの領域塗りつぶし (薄い青)
h_area = area(time_vec, ts_to_plot, 0, ...
    'FaceColor', [0 0.2 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'none', ...
    'DisplayName', 'Monthly Data');

% 2. 生データのライン (細い黒または青)
h_raw = plot(time_vec, ts_to_plot, '-', 'Color', [0 0.2 0.8 0.5], ...
    'LineWidth', 0.5, 'HandleVisibility', 'off'); % 凡例には表示しない

% 3. ★追加: 12ヶ月移動平均線 (太い赤線)
h_ma = plot(time_vec, ts_mov_avg, 'r-', 'LineWidth', 2.5, ...
    'DisplayName', '12-mo Moving Avg');

% 装飾
title(sprintf('Time Series: Lon=%.1f, Lat=%.1f', target_lon, target_lat), 'FontSize', 16);
ylabel("VWind (Normalized)", 'FontSize', 14); 
xlabel("Year", 'FontSize', 14);

xlim([min(time_vec), max(time_vec)]); % X軸をデータ期間に合わせる
ylim([min(ts_to_plot)*1.1, max(ts_to_plot)*1.1]); % Y軸調整

set(gca, 'FontSize', 14);
grid on;
legend([h_area, h_ma], 'Location', 'best'); % 凡例を表示
hold off;

fprintf('時系列プロット完了 (移動平均追加)。\n');
clear time_vec ts_to_plot period_range 