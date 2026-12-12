function ssp=sonar_woa_profile(longitude,latitude,period,root)
%SONAR_WOA_PROFILE Query WOA temperature/salinity on a shared nearest cell.
    if nargin<4, root=fileparts(mfilename('fullpath')); end
    validateattributes(longitude,{'numeric'},{'scalar','real','finite','>=',-180,'<=',180});
    validateattributes(latitude,{'numeric'},{'scalar','real','finite','>=',-90,'<=',90});
    validateattributes(period,{'numeric'},{'scalar','integer','>=',0,'<=',16});
    ssp=read_profile(root,longitude,latitude,period);
    if period>=1 && period<=12
        seasonal=read_profile(root,longitude,latitude,12+ceil(period/3));
        if ~isempty(ssp.depth)
            deeper=seasonal.depth>ssp.depth(end);
            for field={'depth','temperature','salinity','source_period'}
                key=field{1}; ssp.(key)=[ssp.(key);seasonal.(key)(deeper)];
            end
        end
        ssp.source_files=[ssp.source_files seasonal.source_files];
    end
    if numel(ssp.depth)<2
        error('sonar:EnvironmentNoProfile', ...
            'WOA最近网格 (%.3f, %.3f) 无有效温盐剖面；请检查声呐位置。',ssp.longitude,ssp.latitude);
    end
    ssp.speed=AM_SoundSpeed(ssp.temperature,ssp.salinity,ssp.depth);
    if any(~isfinite(ssp.speed)|ssp.speed<=0)
        error('sonar:EnvironmentProfile','WOA声速换算出现无效值。');
    end
end

function profile=read_profile(root,longitude,latitude,period)
    dirpart=fullfile('netcdf','A5B7','0.25');
    data=fullfile(root,'WOA','WOA18','DATA');
    tf=fullfile(data,'temperature',dirpart,sprintf('woa18_A5B7_t%02d_04.nc',period));
    sf=fullfile(data,'salinity',dirpart,sprintf('woa18_A5B7_s%02d_04.nc',period));
    for file={tf,sf}
        if ~isfile(file{1}), error('sonar:EnvironmentFile','环境数据库文件不存在：%s',file{1}); end
    end
    lon=double(ncread(tf,'lon')); lat=double(ncread(tf,'lat')); z=double(ncread(tf,'depth'));
    if ~isequal(lon,double(ncread(sf,'lon'))) || ~isequal(lat,double(ncread(sf,'lat'))) || ...
            ~isequal(z,double(ncread(sf,'depth')))
        error('sonar:EnvironmentGrid','WOA温度和盐度网格不一致。');
    end
    [~,ix]=min(abs(mod(lon-longitude+180,360)-180));
    [~,iy]=min(abs(lat-latitude));
    t=double(ncread(tf,'t_an',[ix iy 1 1],[1 1 Inf 1]));
    s=double(ncread(sf,'s_an',[ix iy 1 1],[1 1 Inf 1]));
    z=z(:); t=t(:); s=s(:);
    valid=isfinite(z)&isfinite(t)&isfinite(s)&abs(t)<100&s>=0&s<100;
    profile=struct('depth',z(valid),'temperature',t(valid),'salinity',s(valid), ...
        'longitude',lon(ix),'latitude',lat(iy),'source_period',repmat(period,nnz(valid),1), ...
        'source_files',{{tf,sf}});
end
