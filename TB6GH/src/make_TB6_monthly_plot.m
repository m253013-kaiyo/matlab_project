%% 領域指定・任意期間での輝度温度(TB)平均時系列プロット
clear; close all; clc;

% --- 設定：ファイルパス ---
% ★ 前回作成したTBデータのパス
tbDataDir = 'D:\mdata\TB6GH'; 
tbFile = 'TB_Monthly_All_H.mat';

% ★ 比較用データ（海氷面積など）
compareDataFile = 'D:\mdata\SIC\BKSSIA_corrected.mat';
analysis_years=2002:2025;
% === 【重要】解析設定 =======================================
% 1. 解析したい領域 (km単位座標)
%    ※ 前回のコードで x, y は km 単位でした
target_x_range = [730, 1460]; 
target_y_range = [510, 1400]; 

% 2. 平均したい期間 (月)
% 例: 11月～翌3月 (冬期)
start_month = 3; 
end_month = 4;

% 3. 比較データの対象年（プロット用）
% TBデータと同じ期間になるように調整してください
% 例: TBが2012-2023なら、それに合うインデックスを指定
compare_years_idx = 12:22; % 元コードのインデックスを流用例
% =============================================================

%% 1. データ読み込み
fullPath = fullfile(tbDataDir, tbFile);
if ~exist(fullPath, 'file')
    error('TBデータファイルが見つかりません: %s', fullPath);
end

fprintf('TBデータを読み込み中...\n');
% 必要な変数をロード (TB_Database: 年x月xYxX)
load(fullPath, 'TB_Database', 'yearsList', 'x', 'y');

% 比較データのロード
if exist(compareDataFile, 'file')
    load(compareDataFile, 'NKSsiaTS_corrected', 'analysis_years');
    fprintf('比較データを読み込みました。\n');
else
    warning('比較データが見つかりません。右軸プロットはスキップされます。');
    NKSsiaTS_corrected = [];
end

[num_years, num_months, ny, nx] = size(TB_Database); 
% ※保存時の順序に注意: (年, 月, Y, X)

%% 2. 領域インデックス特定
% x, y はベクトル (1xNx, 1xNy)
xi = find(x >= target_x_range(1) & x <= target_x_range(2));
yi = find(y >= target_y_range(1) & y <= target_y_range(2));

if isempty(xi) || isempty(yi)
    error('指定範囲がデータ外です。');
end

ix1 = xi(1); ix2 = xi(end);
iy1 = yi(1); iy2 = yi(end);

fprintf('解析領域: X[%d:%d], Y[%d:%d]\n', ix1, ix2, iy1, iy2);

%% 3. 期間ロジックの判定
if start_month > end_month
    % 年またぎ (例: 11月～翌3月)
    is_cross_year = true;
    months_first_part = start_month:12; % 前年分
    months_second_part = 1:end_month;   % 翌年分
    loop_limit = num_years - 1;         % 最後の年は翌年データがないため除外
    
    period_str = sprintf('%d月 - 翌%d月', start_month, end_month);
    fprintf('期間設定: 年またぎモード (%s)\n', period_str);
else
    % 年内 (例: 6月～9月)
    is_cross_year = false;
    months_target = start_month:end_month;
    loop_limit = num_years;
    
    period_str = sprintf('%d月 - %d月', start_month, end_month);
    fprintf('期間設定: 単年モード (%s)\n', period_str);
end

%% 4. 平均計算ループ
time_series_tb = [];
season_labels = []; 

fprintf('平均計算中...\n');

for i = 1:loop_limit
    target_year = yearsList(i);
    
    if is_cross_year
        % --- 年またぎ処理 ---
        % TB_Databaseは (年, 月, Y, X)
        slice1 = TB_Database(i, months_first_part, iy1:iy2, ix1:ix2);
        slice2 = TB_Database(i+1, months_second_part, iy1:iy2, ix1:ix2);
        
        % 時間方向(次元2)で結合
        data_season = cat(2, slice1, slice2);
    else
        % --- 単年処理 ---
        data_season = TB_Database(i, months_target, iy1:iy2, ix1:ix2);
    end
    
    % --- 平均計算 ---
    % data_season は (1, 月数, Y範囲, X範囲) の4次元、あるいは3次元
    % 全要素の平均をとる ('omitnan'で陸地や欠損を無視)
    avg_val = mean(data_season(:), 'omitnan');
    
    time_series_tb = [time_series_tb; avg_val];
    season_labels = [season_labels; target_year];
end

%% 5. プロット
figure('Name', 'Seasonal TB Analysis', 'Color', 'w');

% --- 左軸: 輝度温度 (TB) ---
yyaxis left
% マーカーや色はお好みで変更してください
plot(season_labels(1:end-2), time_series_tb(1:end-2), '-o', ...
    'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
ylabel('Mean Brightness Temperature (K)'); 
ylim([min(time_series_tb)-6, max(time_series_tb)+6]); % 範囲を適度に調整

% --- 右軸: 比較データ (海氷面積など) ---
if ~isempty(NKSsiaTS_corrected)
    yyaxis right
    
    % データの期間（行数）が合うように調整が必要です
    % ここではユーザーの元コードのインデックス(12:22)を仮定していますが
    % 実際の yearsList と合うか確認してください。
    
    % 簡易的な整合性チェック（あくまで例）
    try
        plot_compare_data = NKSsiaTS_corrected(compare_years_idx, 6);
        
        % X軸(season_labels)とデータ点数が合うか確認
        if length(plot_compare_data) == length(season_labels(2:end-2))
            plot(season_labels(2:end-2), plot_compare_data, '-d', ...
                'LineWidth', 2, 'MarkerSize', 6, 'MarkerFaceColor', 'r');
            ylabel('Sea Ice Area (km^2)');
        else
            warning('TBデータ(%d点)と比較データ(%d点)のサイズが合いません。右軸はプロットしません。', ...
                length(season_labels(2:end-2)), length(plot_compare_data));
        end
    catch
        warning('比較データのプロット中にエラーが発生しました。');
    end
end

% --- 共通設定 ---
grid on;
title({'Seasonal Mean Brightness Temperature (6.9GHz)'; ...
       ['Period: ' period_str]; ...
       sprintf('Region X:[%.0f~%.0f], Y:[%.0f~%.0f] km', ...
       target_x_range(1), target_x_range(2), target_y_range(1), target_y_range(2))});
xlabel('Season Start Year');

% X軸目盛り
xticks(season_labels);
xtickangle(45);

% 左軸の平均線
yyaxis left
overall_mean = mean(time_series_tb);
yline(overall_mean, '--b', sprintf('Mean TB: %.1f K', overall_mean), ...
    'LabelHorizontalAlignment', 'left');

fprintf('完了: %s の期間でTB時系列を作成しました。\n', period_str);