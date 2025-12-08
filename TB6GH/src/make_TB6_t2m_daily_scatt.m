%% 海氷成長解析：気温 vs 変換済み輝度温度 散布図解析
clear; close all; clc;

%% 1. 設定セクション
% --- 期間設定 ---
startDate = datetime(2012, 11, 1);
endDate   = datetime(2013, 3, 31);
dateList  = startDate:endDate;

% --- 領域設定 (km) ---
target_x_range = [800, 1300]; 
target_y_range = [600, 1000];

% --- ファイルパス設定 (ユーザー指定) ---
% ERA5 (Processing済み matファイル)
era5Dir = 'E:\Data\Processed\SplitData';
% JAXA Grid
gridFile = 'psgrid.mat'; % パスが異なる場合は修正してください
% JAXA SIC (Raw HDF5)
sicBaseDir = 'E:\Data\Raw\L3.SIC_10\3'; 
% JAXA TB (Raw HDF5)
tbBaseDir = 'E:\Data\Raw\L3.TB6GHz_10\2'; 

%% 2. グリッドとインデックスの特定
fprintf('グリッド情報を読み込み中...\n');
if exist(gridFile, 'file')
    G = load(gridFile);
    % 変数名が x, y であると想定
    x_grid = G.x; 
    y_grid = G.y;
else
    error('グリッドファイルが見つかりません: %s', gridFile);
end

% 指定領域のインデックスを検索
xi = find(x_grid >= target_x_range(1) & x_grid <= target_x_range(2));
yi = find(y_grid >= target_y_range(1) & y_grid <= target_y_range(2));

if isempty(xi) || isempty(yi)
    error('指定された範囲がグリッド外です。');
end

% 切り出し用の範囲
ix1 = xi(1); ix2 = xi(end);
iy1 = yi(1); iy2 = yi(end);

fprintf('解析領域: X[%d:%d], Y[%d:%d] (グリッド数: %d x %d)\n', ...
    ix1, ix2, iy1, iy2, length(xi), length(yi));

%% 3. データ読み込みと抽出ループ
accumulated_data = []; % [気温, 変換後TB, 日付シリアル値] を格納

fprintf('データ処理を開始します (期間: %s ～ %s)\n', datestr(startDate), datestr(endDate));

% プログレスバー表示（任意）
hWait = waitbar(0, 'データ処理中...');

for d = 1:length(dateList)
    targetDate = dateList(d);
    yStr = datestr(targetDate, 'yyyy');
    mStr = datestr(targetDate, 'mm');
    dStr = datestr(targetDate, 'dd');
    ymdStr = datestr(targetDate, 'yyyymmdd');
    
    try
        % --- パス生成 ---
        % 1. ERA5: ERA5_T2M_YYYYMMDD_0000.mat
        era5Name = sprintf('ERA5_T2M_%s_0000.mat', ymdStr);
        era5Path = fullfile(era5Dir, era5Name);
        
        % 2. SIC: GW1AM2_YYYYMMDD_...SIC....h5
        % フォルダ構造: ...\3\YYYY\MM\
        sicDir = fullfile(sicBaseDir, yStr, mStr);
        sicPattern = sprintf('GW1AM2_%s_*_L3SGSICHC3300300.h5', ymdStr);
        sicFiles = dir(fullfile(sicDir, sicPattern));
        
        % 3. TB: GW1AM2_YYYYMMDD_...T06HA....h5
        % フォルダ構造: ...\2\YYYY\MM\
        tbDir = fullfile(tbBaseDir, yStr, mStr);
        tbPattern = sprintf('GW1AM2_%s_*_L3SGT06HA2220220.h5', ymdStr);
        tbFiles = dir(fullfile(tbDir, tbPattern));
        
        % --- ファイル存在確認 ---
        if ~exist(era5Path, 'file') || isempty(sicFiles) || isempty(tbFiles)
            fprintf('データ欠損のためスキップ: %s\n', ymdStr);
            continue;
        end
        
        sicPath = fullfile(sicDir, sicFiles(1).name);
        tbPath = fullfile(tbDir, tbFiles(1).name);
        
        % --- A. ERA5 読み込み ---
        E = load(era5Path, 'T2M_JAXA_step');
        % 領域切り出し
        t2m_region = E.T2M_JAXA_step(iy1:iy2, ix1:ix2);
        
        % --- B. SIC 読み込み ---
        % HDF5は転置が必要な場合が多い (JAXA L3は通常 [Lon, Lat] 順なので転置してMATLABの[Row, Col]に合わせる)
        raw_sic = h5read(sicPath, '/SIC');
        sic_region = double(raw_sic(ix1:ix2, iy1:iy2).'); % 転置して切り出し
        
        % --- C. TB 読み込み ---
        raw_tb = h5read(tbPath, '/Brightness Temperature (V)');
        tb_region = double(raw_tb(ix1:ix2, iy1:iy2).'); % 転置して切り出し
        tb_region = tb_region * 0.01; % スケーリング (0.01倍でKelvinに)
        
        % --- D. フィルタリングと変換 ---
        % 条件1: SIC > 90 (海氷域) かつ SIC <= 100 (フラグ除外)
        % 条件2: データが有効値 (NaNでない、0でない)
        valid_mask = (sic_region > 90) & (sic_region <= 100) & ...
                     (tb_region > 0) & (~isnan(t2m_region));
                 
        if ~any(valid_mask(:))
            continue;
        end
        
        % 有効データのみ抽出 (ベクトル化)
        T_air_vals = t2m_region(valid_mask);
        TB_vals    = tb_region(valid_mask);
        
        % ★重要：変換式の適用
        % Formula: 1.23 * TB(6.9V) - 57.81
        TB_converted = 1.23 * TB_vals - 57.81;
        
        % 保存用配列に追加
        num_points = length(T_air_vals);
        date_vals = repmat(datenum(targetDate), num_points, 1); % 日付情報
        
        accumulated_data = [accumulated_data; T_air_vals, TB_converted, date_vals];
        
    catch ME
        fprintf('エラー発生 (%s): %s\n', ymdStr, ME.message);
    end
    
    waitbar(d/length(dateList), hWait, sprintf('処理中: %s', ymdStr));
end
close(hWait);

%% 4. 散布図の作成
fprintf('プロット作成中... (データ点数: %d)\n', size(accumulated_data, 1));

if isempty(accumulated_data)
    error('有効なデータが抽出できませんでした。パスや変数の確認をしてください。');
end

figure('Name', 'Ice Growth Analysis', 'Color', 'w', 'Position', [100, 100, 800, 600]);

% データ展開
X_ta = accumulated_data(:, 1); % ERA5 気温
Y_tb = accumulated_data(:, 2); % 変換後 TB
C_dt = accumulated_data(:, 3); % 日付

% 散布図描画
% Scatterのサイズは5, 透明度なし(filled)
scatter(X_ta, Y_tb, 10, C_dt, 'filled', 'MarkerFaceAlpha', 0.1); 

% --- 見栄えの調整 ---
colormap(jet); % 時間経過をJetカラーで (青:11月 -> 赤:3月)
c = colorbar;
c.Label.String = 'Date';
datetick(c, 'y', 'mm/dd'); % カラーバーを日付形式に

xlabel('Air Temperature (K)', 'FontSize', 12); % ERA5は通常Kelvin
ylabel('Transformed TB (1.23*TB - 57.81)', 'FontSize', 12);
title({'Sea Ice Growth Process'; ...
       sprintf('Period: %s - %s (SIC > 90%%)', datestr(startDate), datestr(endDate))}, ...
       'FontSize', 14);

grid on;
box on;

% 1:1線（参照用）を描画
hold on;
min_val = min(min(X_ta), min(Y_tb));
max_val = max(max(X_ta), max(Y_tb));
plot([min_val max_val], [min_val max_val], 'k--', 'LineWidth', 1.5); 
legend('Data Points', 'y = x Reference', 'Location', 'northwest');

fprintf('完了。\n');