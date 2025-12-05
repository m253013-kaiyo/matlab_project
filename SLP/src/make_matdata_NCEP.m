clear; close all; clc;

% ファイルのあるディレクトリに移動する
% 読み込むファイル名を指定しておく
cd D:\mdata\Oishi_atm
 fname1='sst.mon.mean.nc';
fname2='uwnd.sig995.mon.mean.nc';
 fname3='vwnd.sig995.mon.mean.nc';

% グリッドのデータ読み込み
load psgrid;
load latlon_simv;
load lm50.mat

% 開始年と終了年を指定する。
init_year=1982; fin_year=2023;

% まず、fname1から
info1=ncinfo(fname1);
daten=datenum(1800,1,1)+ncread(fname1,'time');
[iy,~,~]=datevec(daten);
sst0_tmp=double(ncread(fname1,'sst'));
ind=find(iy>=init_year & iy<=fin_year);

sst0=sst0_tmp(:,:,ind);
daten=daten(ind);
date=datevec(daten);

%ついでに、緯度経度情報を抜き出しておく
lat=double(ncread(fname1,'lat'));
lon=double(ncread(fname1,'lon'));

% fname2
% info2=ncinfo(fname2);
% daten=datenum(1800,1,1)+ncread(fname2,'time')./24;
% [iy,~,~]=datevec(daten);
% uwnd0_tmp=double(ncread(fname2,'uwnd'));
% ind=find(iy>=init_year & iy<=fin_year);
% uwnd0=uwnd0_tmp(:,:,ind);

% fname3
% info3=ncinfo(fname3);
% daten=datenum(1800,1,1)+ncread(fname3,'time')./24;
% [iy,~,~]=datevec(daten);
% vwnd0_tmp=double(ncread(fname3,'vwnd'));
% ind=find(iy>=init_year & iy<=fin_year);
% vwnd0=vwnd0_tmp(:,:,ind);

daten=datenum(date);

% 必要な変数のみ残して全て削除
clearvars -except date daten lat lon sst0 uwnd0 vwnd0 lat_simv lon_simv xsim ysim

p=1;
for p=1:length(daten)
    [iy,im,~]=datevec(daten(p));
    if im<10
        FN=[num2str(iy),'0',num2str(im)];
    else
        FN=[num2str(iy),num2str(im)];
    end
    disp(FN)
    
    sst1=sst0(:,:,p);
    % uwnd1=uwnd0(:,:,p);
    % vwnd1=vwnd0(:,:,p);
    
    % PolarStereoに変換
    [LAT,LON]=meshgrid(lat,lon);
    LAT=double(LAT); LON=double(LON);
    
    x=double(xsim.');
    y=double(ysim.'); 
    [Xs,Ys]=meshgrid(x,y);
    Xs=double(Xs); Ys=double(Ys);
    
    EARTHRADIUS=6378.273*1000;
    ECCENTRICITY=0.081816153;
    LAT_TRUE=70;
    LON_POSY=-45;
    [X, Y]=polarstereo_fwd(LAT,LON,EARTHRADIUS,ECCENTRICITY,LAT_TRUE,LON_POSY);
    [Xsimv, Ysimv]=polarstereo_fwd(lat_simv,lon_simv,EARTHRADIUS,ECCENTRICITY,LAT_TRUE,LON_POSY);
    Xs=double(Xsimv);
    Ys=double(Ysimv);
    
    % エラーを吐くが，上手くいっているので無視する
    sst=griddata(X,Y,sst1,Xs,Ys);
   
    
    % 風速・氷速度のようなベクトルは，次の様に回転させる
    theta=pi*(45+lon_simv)/180;
    
    %図示して，テストする
    if p==1
        figure
        contourf(xsim,ysim,sst)
        % hold on
        % fci=20;
        % fcw=fci*2;
        % st=2;
        % quiver(xsim(1:st:end),ysim(1:st:end),fci*uwnd(1:st:end,1:st:end),-fci*vwnd(1:st:end,1:st:end),0,'r')
   end

    %上手くいっているので，保存する
    %save(['D:\mdata\Oishi_atm\mat\atm',FN],'sst')
end

% グリッドのデータは別途保存する
x=double(xsim.'); y=double(ysim.');
%save('D:\mdata\Oishi_atm\griddata_50','x','y')