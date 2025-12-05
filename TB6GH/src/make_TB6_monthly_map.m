clear; close all; clc;

%% 設定
% --- ディレクトリとファイル設定 ---
dataDir = 'D:\mdata\TB6GH\monthly_D';    % HDF5データの場所
maskFile = 'D:\mdata\SIMV\landmask10km.mat'; % 陸マスク (1120x760)
gridFile = 'D:\mdata\SIMV\psgrid.mat';       % グリッドデータ (x, y)
outputDir = 'D:\mdata\TB6GH\fig';            % 画像保存先

% ★追加: 統合データの保存名
outputMatFile = fullfile('D:\mdata\TB6GH', 'TB_Monthly_All_H.mat');

% 変数名設定 (HDF5内のデータセット名)
targetDataset = '/Brightness Temperature (H)'; 

% --- 保存先作成 ---
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

%% 1. グリッドとマスクの読み込み
fprintf('グリッドとマスクデータを読み込み中...\n');

% --- グリッド読み込み ---
if exist(gridFile, 'file')
    G = load(gridFile);
    x = G.x_L3; % 1x760
    y = G.y_L3; % 1x1120
else
    error('グリッドファイルが見つかりません: %s', gridFile);
end

% --- 陸マスク読み込み ---
if exist(maskFile, 'file')
    M = load(maskFile);
    if isfield(M, 'landpolemask10km')
        landmask = M.landpolemask10km; % 1120x760
    else
        vars = fieldnames(M);
        landmask = M.(vars{1});
    end
else
    error('陸マスクファイルが見つかりません: %s', maskFile);
end

% マスク整合性チェック
if size(landmask, 1) ~= length(y) || size(landmask, 2) ~= length(x)
    error('マスクサイズ不整合');
end
is_land = (landmask == 1);

%% 2. 年の範囲特定と配列の初期化 (★追加セクション)
files = dir(fullfile(dataDir, '*.h5'));
fprintf('対象ファイル数: %d\n', length(files));

if isempty(files)
    error('指定ディレクトリに.h5ファイルがありません。');
end

% ファイル名から年リストを取得して範囲を決定
fileYears = zeros(length(files), 1);
for k = 1:length(files)
    % ファイル名例: GW1AM2_20120700... -> 8文字目から4文字が年
    fileYears(k) = str2double(files(k).name(8:11));
end
minYear = min(fileYears);
maxYear = max(fileYears);
nYears = maxYear - minYear + 1;

fprintf('データ期間: %d年 ～ %d年 (計 %d 年間)\n', minYear, maxYear, nYears);

% 4次元配列の事前確保 (年, 月, Y, X)
% データがない月は NaN になるように初期化
TB_Database = NaN(nYears, 12, length(y), length(x), 'single'); 
% ※メモリ節約のため 'single' (単精度) にしていますが、必要なら 'double' にしてください

%% 3. データ処理ループ
f = figure('Visible', 'off', 'Color', 'w');

for k = 1:length(files)
    fileName = files(k).name;
    fullPath = fullfile(dataDir, fileName);
    
    try
        % --- 日付の抽出 ---
        yearVal = str2double(fileName(8:11));
        monthVal = str2double(fileName(12:13));
        titleDate = sprintf('%04d-%02d', yearVal, monthVal);
        
        % --- HDF5データの読み込み ---
        raw_data = h5read(fullPath, targetDataset);
        
        % --- データ整形 ---
        tb_data = double(raw_data.'); % 転置 (1120x760)
        tb_data = tb_data * 0.01;      % スケーリング
        tb_data(is_land) = NaN;        % 陸マスク
        tb_data(tb_data == 0) = NaN;   % 欠損値処理
        
        % --- ★追加: 4次元配列への格納 ---
        % 年のインデックスを計算 (例: 2012年開始なら、2012年は 1番目)
        yIdx = yearVal - minYear + 1;
        mIdx = monthVal;
        
        % データを格納 (Y, X の次元に合わせて代入)
        TB_Database(yIdx, mIdx, :, :) = tb_data;
        
        % --- プロット (既存処理) ---
        clf(f);
        ax = axes;
        h = pcolor(x, y, tb_data);
        shading flat;
        colormap(jet);
        cb = colorbar;
        cb.Label.String = 'Brightness Temperature (K)';
        set(ax, 'Color', [0.7 0.7 0.7]);
        axis equal tight;
        title(['AMSR2 TB (6GHz H): ' titleDate]);
        xlabel('x (km)'); ylabel('y (km)');
        clim([160 270]); 
        
        saveName = sprintf('TB6GH_H_%04d%02d.png', yearVal, monthVal);
        saveas(f, fullfile(outputDir, saveName));
        
        fprintf('%d / %d 完了: %s -> 配列に格納\n', k, length(files), saveName);
        
    catch ME
        fprintf('エラー発生 (%s): %s\n', fileName, ME.message);
    end
end
close(f);

%% 4. データの保存 (★追加セクション)
fprintf('全データを .mat ファイルに保存しています...\n');

% 保存する変数を指定
% - TB_Database: 本体 (年 x 12 x 1120 x 760)
% - yearsList: 年のインデックスに対応する実際の西暦 (ベクトル)
% - x, y: 座標情報
yearsList = (minYear:maxYear)';

save(outputMatFile, 'TB_Database', 'yearsList', 'x', 'y', '-v7.3'); 
% ※サイズが大きくなる可能性があるため '-v7.3' オプションを推奨

fprintf('保存完了: %s\n', outputMatFile);