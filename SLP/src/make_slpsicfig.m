clear; close all; clc;

%%
% ファイルのあるディレクトリに移動する
% 読み込むファイル名を指定しておく
cd D:\mdata\landmask
load landmask25km
landmask25km=lm;
cd D:\mdata\SLP\monthly
load latlon_jaxa.mat;
fname1='slp.mon.mean.nc';


% 開始年と終了年を指定する。
init_year=2013; fin_year=2024;

% まず、fname1から
info1=ncinfo(fname1);
daten=datenum(1800,1,1)+ncread(fname1,'time')./24;
[iy,im,~]=datevec(daten);
slp_tmp=double(ncread(fname1,'slp'));
ind=find(iy>=init_year & iy<=fin_year);
x=double(x/1000);
y=double(y/1000);
plxind=find(-400<=x & x<=400); 
plyind=find(-400<=y & y<=400);

slp0=slp_tmp(:,:,ind);
daten=daten(ind);
date=datevec(daten);

%ついでに、緯度経度情報を抜き出しておく
lat=double(ncread(fname1,'lat'));
lon=double(ncread(fname1,'lon'));

daten=datenum(date);

% 必要な変数のみ残して全て削除
clearvars -except date daten lat lon slp0 lat_simv lon_simv xsim ysim landmask25km x y plxind plyind

p=1;
for p=1:length(daten)
    [iy,im,~]=datevec(daten(p));
    if im<10
        FN=[num2str(iy),'0',num2str(im)];
    else
        FN=[num2str(iy),num2str(im)];
    end
    disp(FN)
    cd D:\mdata\SIC\AMSR\AD\mat
    fname4=['sic',FN,];
    load (fname4,"sicAD")
    slp1=slp0(:,:,p);
    sicAD(plxind,plyind)=1;
    
    % PolarStereoに変換
    cd D:\mdata\Oishi_atm\

    [LAT,LON]=meshgrid(lat,lon);
    LAT=double(LAT); LON=double(LON);

   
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
    slp=griddata(X,Y,slp1,Xs,Ys);

    %図示して，テストする
%if p==1
%         slp=double(slp.*10^-2);
% slp=flip(slp,1);
% lmind=find(landedege==4);
% alphan=zeros(size(landmask50ol));
% alphan(lmind)=1;
%  alphan=flip(alphan,1);

%% 気圧分布を描画
figure('Visible','off')
[C,h]=contourf(x,y,sicAD');
h.LineWidth=1.5; h.LineStyle="none";h.LevelStep=0.05;
clim([0 1]) ;colormap("jet")
hold on
[M,c]=contour(x,y,slp',ShowText="on",LineWidth=1);
 c.LevelStep=5; c.FaceColor="none";
% figure('Visible','off')
% ax1 = axes;
% ax2 = axes;
% [C,h]=contourf(ax2,x,y,sicAD',LevelStep=0.05,LineStyle="none");
%  linkaxes([ax1,ax2])
%  h.LineWidth=1.5;
%  h.FaceAlpha=0.7;
% [M,c]=contour(ax1,x,y,slp',ShowText="on",LineWidth=1);
% c.LevelStep=5;
% c.FaceAlpha=1;
% hold on
% %% 海岸を描画
% map=[1 1 1;0 0 0];
% ax2.Visible = 'off';
% % ax2.XTick = [];
% % ax2.YTick = [];
% colormap(ax1,map)
% colormap(ax2,"jet")
% %colorbar
% clim(ax1,[985 1035]);clim(ax2,[0 1]);
% set(gca,'YDir','normal')
% %set([ax1,ax2],'Position',[.17 .11 .685 .815]);
% 
 saveas(gcf,['D:\mdata\SIC\AMSR\AD\fig\slpsic',FN,'.png'])
 close

end