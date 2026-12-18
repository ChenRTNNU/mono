function varargout = mono_reverb_map_environment(action, varargin)
%MONO_REVERB_MAP_ENVIRONMENT 读取离线地图、预览环境和准备逐方位混响输入。
%   S = mono_reverb_map_environment('defaults', mode) 初始化 GEBCO 或平底场景。
%   [BATHY, DEPTH] = mono_reverb_map_environment('map', S) 读取显示区和声源水深。
%   BATHY = mono_reverb_map_environment('view_map', S, VIEWPORT) 按当前视野读取地形。
%   BOUNDS = mono_reverb_map_environment('radius_bounds', LON, LAT, RADIUS_KM) 计算球面外包框。
%   DEPTH = mono_reverb_map_environment('depth', S) 单独查询声源水深。
%   ENV = mono_reverb_map_environment('preview', S) 查询声源处的水深、声速和底质。
%   [CFG, ENV] = mono_reverb_map_environment('prepare', S, ENV) 提取整圆计算剖面。
%   S.computation_mode 可取 'quick' 或 'balanced'。旧脚本不指定时沿用原内核配置。
%   [TERRAIN, EXTENT, STATUS] = mono_reverb_map_environment('terrain', S, BEARINGS, RADIUS)
%   只提取指定大圆方向的地形，用于独立剖面核验；RADIUS 单位 km。
    switch action
        case 'defaults'
            varargout{1} = defaults(varargin{:});
        case 'map'
            settings = varargin{1};
            bounds = unwrap_bounds(settings.bounds_deg);
            if strcmp(settings.mode,'flat')
                bathy = struct('lon',bounds(1:2).','lat',bounds(3:4).', ...
                    'depth',flat_depth(settings)*ones(2));
            else
                bathy = read_gebco(settings.gebco_file,bounds,[1400 900]);
            end
            bathy.bounds_deg = bounds;
            bathy.mode = settings.mode;
            varargout{1} = bathy;
            if nargout > 1, varargout{2} = source_depth(settings); end
        case 'view_map'
            varargout{1} = view_map(varargin{:});
        case 'radius_bounds'
            varargout{1} = radius_bounds(varargin{:});
        case 'depth'
            varargout{1} = source_depth(varargin{1});
        case 'preview'
            varargout{1} = preview(varargin{1});
        case 'prepare'
            [varargout{1}, varargout{2}] = prepare(varargin{:});
        case 'terrain'
            [varargout{1:nargout}] = geographic_terrain(varargin{:});
        otherwise
            error('mono:EnvironmentAction','未知环境操作：%s。',action);
    end
end

function settings = defaults(mode)
    if nargin < 1, mode = 'gebco'; end
    mode = validatestring(mode,{'gebco','flat'});
    root = fileparts(mfilename('fullpath'));
    parent = fileparts(root);
    core = core_defaults();
    lon = 112;
    lat = 15;
    settings = struct('mode',mode,'bounds_deg',[105 122 4 23], ...
        'longitude',lon,'latitude',lat,'maximum_range_km',20,'range_step_km',0.10, ...
        'bearing_count',24,'bearing_workers',1,'parallel_budget_mib',512, ...
        'duration_s',32,'tx_depth_m',100,'rx_depth_m',15,'source_level_db',200, ...
        'display_window_s',0.5,'woa_period',0,'ssp_file','','bottom_override',[], ...
        'flat_depth_m',1500,'flat_speed_mps',1500,'options',core.options, ...
        'database_root',root,'gebco_file',fullfile(root,'GEBCO','GEBCO_2022.nc'), ...
        'bellhop_executable',fullfile(parent,'windows-bin-20201102','bellhop.exe'));
    if strcmp(mode,'flat')
        settings.bounds_deg = [lon-0.06 lon+0.06 lat-0.05 lat+0.05];
        settings.maximum_range_km = 4;
        settings.bearing_count = 8;
        settings.duration_s = 8;
        settings.rx_depth_m = 100;
        settings.options.ReverberationMaxSpatialRefinements = 4;
    end
end

function depth = source_depth(settings)
    validate_source(settings);
    if strcmp(settings.mode,'flat')
        depth = flat_depth(settings);
        return
    end
    lon = settings.longitude;
    lat = settings.latitude;
    bathy = read_gebco(settings.gebco_file,[lon lon lat lat],[Inf Inf]);
    interpolant = griddedInterpolant({bathy.lon,bathy.lat},bathy.depth,'linear','none');
    depth = interpolant(lon,lat);
end

function validate_source(settings)
    validatestring(settings.mode,{'gebco','flat'});
    validateattributes(settings.longitude,{'numeric'},{'real','finite','scalar','>=',-180,'<=',180}, ...
        mfilename,'声源经度');
    validateattributes(settings.latitude,{'numeric'},{'real','finite','scalar','>',-90,'<',90}, ...
        mfilename,'声源纬度');
end

function depth = flat_depth(settings)
    depth = settings.flat_depth_m;
    validateattributes(depth,{'numeric'},{'real','finite','scalar','positive'},mfilename,'平底水深');
end

function env = preview(settings)
    depth = source_depth(settings);
    if ~isfinite(depth)
        error('mono:SourceMissing','声源位置 (%.5f, %.5f) 缺少地形数据。',settings.longitude,settings.latitude);
    elseif depth <= 0
        error('mono:SourceOnLand','声源位置 (%.5f, %.5f) 在陆地上。',settings.longitude,settings.latitude);
    end
    opt = settings.options;
    is_flat = strcmp(settings.mode,'flat');
    sources = struct('bathymetry',settings.gebco_file,'ssp',{{}},'bottom','', ...
        'bottom_parameters','','woa_period',[],'woa_cell_deg',[]);
    if is_flat, sources.bathymetry = sprintf('等深平底 %.3g m',depth); end
    if strlength(string(settings.ssp_file)) > 0
        profile_file = absolute_existing_file(settings.ssp_file,'声速剖面');
        profile = readmatrix(profile_file,'FileType','text','NumHeaderLines',0);
        if size(profile,1)<2 || size(profile,2)~=2 || any(~isfinite(profile),'all') || ...
                profile(1,1)<0 || any(diff(profile(:,1))<=0) || any(profile(:,2)<=0)
            error('mono:InvalidSSP','声速剖面须包含至少两行、无表头的两列数值。深度非负且严格递增，声速为正。');
        end
        ssp_label = '自备声速剖面';
        sources.ssp = {profile_file};
    elseif is_flat
        speed = settings.flat_speed_mps;
        validateattributes(speed,{'numeric'},{'real','finite','scalar','positive'},mfilename,'等声速');
        profile = [0 speed; depth speed];
        ssp_label = sprintf('等声速 %.3g m/s',speed);
        sources.ssp = {ssp_label};
    else
        ssp = sonar_woa_profile(settings.longitude,settings.latitude,settings.woa_period,settings.database_root);
        profile = [ssp.depth ssp.speed];
        sources.ssp = ssp.source_files;
        sources.woa_period = settings.woa_period;
        sources.woa_cell_deg = [ssp.longitude ssp.latitude];
        periods = unique(ssp.source_period,'stable');
        ssp_label = sprintf('WOA18 · %s · 网格 %.3f°, %.3f°', ...
            strjoin(arrayfun(@period_label,periods,'UniformOutput',false),' + '),ssp.longitude,ssp.latitude);
    end
    if ~isempty(settings.bottom_override)
        values = settings.bottom_override;
        validateattributes(values,{'numeric'},{'real','finite','vector','numel',3});
        if any(values(1:2)<=0) || values(3)<0
            error('mono:InvalidBottom','底质声速与密度须为正，衰减须非负。');
        end
        bottom = struct('speed',values(1),'rho',values(2),'atten',values(3),'name','自备底质参数');
        sources.bottom = bottom.name;
        sources.bottom_parameters = '用户输入';
    elseif is_flat
        bottom = struct('speed',opt.BottomSoundSpeedMps,'rho',opt.BottomDensityGcm3, ...
            'atten',opt.BottomAttenuationDbPerWavelength,'name','平底算例参数');
        sources.bottom = bottom.name;
        sources.bottom_parameters = '修订版平底默认参数';
    else
        bottom = read_sediment(fullfile(settings.database_root,'Sediment','sediment_en.mat'), ...
            settings.longitude,settings.latitude);
        sources.bottom = bottom.source_file;
        sources.bottom_parameters = 'AM_bottom · Sediment18 / Hamilton 参数表';
    end
    env = struct('source_depth_m',depth,'ssp_m_mps',profile,'ssp_label',ssp_label, ...
        'bottom',bottom,'bottom_label',bottom.name,'data_sources',sources, ...
        'preview_key',{preview_key(settings)});
end

function key = preview_key(s)
    key = {s.mode,s.longitude,s.latitude,s.gebco_file,s.database_root,s.woa_period, ...
        s.ssp_file,s.bottom_override,s.flat_depth_m,s.flat_speed_mps, ...
        s.options.BottomSoundSpeedMps,s.options.BottomDensityGcm3,s.options.BottomAttenuationDbPerWavelength};
end

function label = period_label(period)
    if period == 0
        label = '年平均';
    elseif period <= 12
        label = sprintf('%d月',period);
    else
        first_month = 3*(period-13)+1;
        label = sprintf('%d–%d月季节',first_month,first_month+2);
    end
end

function bottom = read_sediment(file, lon, lat)
    % 按 act2 的底质多边形查询与类别映射，供自备声速剖面独立组合。
    persistent cached_file cached_stamp polygons
    file = absolute_existing_file(file,'底质数据库');
    meta = dir(file);
    stamp = [meta.datenum meta.bytes];
    if isempty(polygons) || ~strcmp(cached_file,file) || ~isequal(cached_stamp,stamp)
        data = load(file,'sediment');
        polygons = data.sediment;
        cached_file = file;
        cached_stamp = stamp;
    end
    for k = 1:numel(polygons)
        item = polygons(k);
        box = double(item.box);
        if lon<box(1,1) || lon>box(2,1) || lat<box(1,2) || lat>box(2,2), continue; end
        x = double(item.x);
        y = double(item.y);
        x = x-min(x(isfinite(x)))+box(1,1);
        y = y-min(y(isfinite(y)))+box(1,2);
        if ~inpolygon(lon,lat,x,y), continue; end
        type = double(item.t);
        if ~isscalar(type) || ~isfinite(type) || type~=fix(type) || type<1 || type>18
            error('mono:UnknownSediment','位置 (%.5f, %.5f) 的底质类别未知，请输入自备底质参数。',lon,lat);
        end
        bottom = AM_bottom(type,'Sediment18');
        bottom.type18 = type;
        bottom.polygon_index = k;
        bottom.source_file = file;
        return
    end
    error('mono:NoSediment','位置 (%.5f, %.5f) 未命中底质多边形，请输入自备底质参数。',lon,lat);
end

function [cfg,env] = prepare(settings,env,poll)
    if nargin < 3, poll = []; end
    positive = {'real','finite','scalar','positive'};
    validateattributes(settings.maximum_range_km,{'numeric'},positive,mfilename,'最大散射距离');
    validateattributes(settings.range_step_km,{'numeric'},positive,mfilename,'径向步长');
    validateattributes(settings.bearing_count,{'numeric'},[positive {'integer'}],mfilename,'方位数');
    validateattributes(settings.duration_s,{'numeric'},positive,mfilename,'总记录时长');
    validateattributes(settings.display_window_s,{'numeric'},positive,mfilename,'展示时段宽度');
    validateattributes(settings.tx_depth_m,{'numeric'},positive,mfilename,'发射深度');
    validateattributes(settings.rx_depth_m,{'numeric'},positive,mfilename,'接收深度');
    validate_source(settings);
    if nargin < 2 || ~isstruct(env) || ~isfield(env,'preview_key') || ...
            ~isequal(env.preview_key,preview_key(settings))
        env = preview(settings);
    end
    if max(settings.tx_depth_m,settings.rx_depth_m)>=env.source_depth_m
        error('mono:SourceDepth','发射和接收深度须小于声源处的水深 %.2f m。',env.source_depth_m);
    end
    cfg = core_defaults();
    cfg.longitude = settings.longitude;
    cfg.latitude = settings.latitude;
    cfg.source_depth_m = settings.tx_depth_m;
    cfg.receiver_depth_m = settings.rx_depth_m;
    cfg.maximum_range_km = settings.maximum_range_km;
    cfg.range_step_km = settings.range_step_km;
    cfg.duration_s = settings.duration_s;
    cfg.ssp_m_mps = env.ssp_m_mps;
    cfg.azimuth_deg = (0:settings.bearing_count-1)*(360/settings.bearing_count);
    if isfield(settings,'bearing_workers')
        validateattributes(settings.bearing_workers,{'numeric'},{'scalar','real','integer','finite','positive'});
        cfg.bearing_workers=settings.bearing_workers;
    end
    if isfield(settings,'parallel_budget_mib')
        validateattributes(settings.parallel_budget_mib,{'numeric'},{'scalar','real','finite','>=',8});
        cfg.parallel_budget_mib=settings.parallel_budget_mib;
    end
    cfg.map_window_s = settings.display_window_s;
    cfg.bellhop_executable = settings.bellhop_executable;
    for name = fieldnames(settings.options).'
        cfg.options.(name{1}) = settings.options.(name{1});
    end
    if isfield(settings,'computation_mode')
        mode = char(string(settings.computation_mode));
        assert(ismember(mode,{'quick','balanced'}),'mono:InvalidMode','请选择快速预览或平衡计算。');
        % 等声速平底演示沿用镜像解与原空间收敛检查，无 Bellhop 射线扇。
        if ~strcmp(settings.mode,'flat') || strlength(string(settings.ssp_file))>0
            cfg.options.ReverberationMode=mode;
            % 仅地图的平衡模式默认缩减局部补射。可用 false 复核原方案。
            if strcmp(mode,'balanced') && ~isfield(settings.options,'ReverberationReduceRefinement')
                cfg.options.ReverberationReduceRefinement=true;
            end
            % 只限制保留的诊断示例，求根、路径累加和异常计数仍覆盖全部单元。
            if ~isfield(settings.options,'ReverberationDetailLimitPerKind')
                cfg.options.ReverberationDetailLimitPerKind=16;
            end
            if ~isfield(settings.options,'ReverberationBatchLimitMiB')
                cfg.options.ReverberationBatchLimitMiB=320;
            end
        end
    end
    % App defaults also cover settings restored from older snapshots.
    if ~isfield(settings.options,'ReverberationKeepIntermediateRays')
        cfg.options.ReverberationKeepIntermediateRays=false;
    end
    if ~isfield(settings.options,'ReverberationReuseProfiles')
        cfg.options.ReverberationReuseProfiles=true;
    end
    cfg.options.BottomSoundSpeedMps = env.bottom.speed;
    cfg.options.BottomDensityGcm3 = env.bottom.rho;
    cfg.options.BottomAttenuationDbPerWavelength = env.bottom.atten;
    radius = cfg.maximum_range_km;
    if cfg.options.ReverberationExtendScatteringDomain
        radius = max(radius,max(cfg.ssp_m_mps(:,2))*cfg.duration_s/2000);
    end
    if strcmp(settings.mode,'flat')
        cfg.terrain_km_m = [0 env.source_depth_m; radius env.source_depth_m];
        env.radial_extent_km = repmat(radius,size(cfg.azimuth_deg));
        env.radial_status = repmat({'water'},size(cfg.azimuth_deg));
    else
        [cfg.terrain_km_m,env.radial_extent_km,env.radial_status] = geographic_terrain(settings,cfg.azimuth_deg,radius,poll);
    end
    env.radial_extent_reference = 'last_known_wet_sample_before_core_clipping';
    if strcmp(settings.mode,'flat'), env.radial_extent_reference = 'provided_flat_profile_extent'; end
end

function [terrain,extent,status] = geographic_terrain(settings,bearings,radius,poll)
    if nargin < 4, poll = []; end
    lon0 = settings.longitude;
    lat0 = settings.latitude;
    % 球面圆的外包矩形独立于地图选框，经度在声源附近展开。
    arc = rad2deg(radius/6371.0088);
    latitude_bounds = [max(-90,lat0-arc) min(90,lat0+arc)];
    if abs(lat0)+arc >= 89.999 || arc >= 90 || sind(arc) >= cosd(lat0)
        half_lon = 180;
    else
        half_lon = asind(min(1,sind(arc)/cosd(lat0)));
    end
    max_nodes = [Inf Inf];
    if latitude_bounds(1) > 70 || latitude_bounds(2) < -70
        min_abs_lat = min(abs(latitude_bounds));
        max_nodes(1) = max(720, ceil(2*half_lon*cosd(min_abs_lat)*480));
    end
    bathy = read_gebco(settings.gebco_file,[lon0-half_lon lon0+half_lon latitude_bounds],max_nodes);
    % 地形采样独立于环带积分。在粗环带内仍可截断第一处陆地。
    km_per_degree = pi*6371.0088/180;
    lat_step_km = km_per_degree * median(diff(bathy.lat));
    lon_step_km = km_per_degree * median(diff(bathy.lon)) * cosd(lat0);
    grid_step = max(0.5*lat_step_km, min(lat_step_km, lon_step_km));
    n = max(1,ceil(radius/min(settings.range_step_km,grid_step/2)));
    range_km = linspace(0,radius,n+1).';
    terrain = cell(size(bearings));
    extent = zeros(size(bearings));
    status = repmat({'water'},size(bearings));
    for k = 1:numel(bearings)
        if ~isempty(poll), poll(''); end
        % 球面正算直接采用正北 0°、顺时针角度。
        % Include every crossed grid line before looking for land. Within a
        % bilinear cell a curved track can enter land and return to water.
        [rr,depth] = mono_geographic_profile(bathy,lon0,lat0,bearings(k),range_km);
        stop = find(~isfinite(depth) | depth<=0,1);
        if isempty(stop)
            stop = numel(depth)+1;
        elseif isfinite(depth(stop))
            status{k} = 'blocked_by_land';
        else
            status{k} = 'missing_outer_bathymetry';
        end
        % Last known wet sample; the core alone computes the retained shore
        % segment and its numerical integration boundary.
        extent(k) = 0;
        if stop>1, extent(k) = rr(stop-1); end
        last_sample = min(stop,numel(depth));
        terrain{k} = [rr(1:last_sample) depth(1:last_sample)];
    end
end

function bathy = view_map(settings, viewport)
    if nargin < 2 || isempty(viewport)
        viewport = settings.bounds_deg;
    end
    validateattributes(viewport,{'numeric'},{'real','finite','vector','numel',4},mfilename,'视野经纬度边界');
    viewport = double(viewport(:).');
    if viewport(1)==viewport(2) || viewport(3)>=viewport(4)
        error('mono:MapBounds','经度边界须不同，且北界须高于南界。');
    end
    if all(abs(viewport(1:2))<=180) && all(abs(viewport(3:4))<=90)
        bounds = unwrap_bounds(viewport);
    elseif viewport(2) < viewport(1)
        lat = [max(-90, min(90, viewport(3))), max(-90, min(90, viewport(4)))];
        if lat(1) >= lat(2)
            bathy = [];
            return
        end
        bounds = unwrap_bounds([wrap_longitude(viewport(1)), wrap_longitude(viewport(2)), lat]);
    else
        lon = viewport(1:2);
        if diff(lon) > 360
            mid = mean(lon);
            lon = [mid-180, mid+180];
        end
        lat = [max(-90, viewport(3)), min(90, viewport(4))];
        if lat(1) >= lat(2)
            bathy = [];
            return
        end
        bounds = [lon lat];
    end
    if strcmp(settings.mode,'flat')
        bathy = struct('lon',bounds(1:2).','lat',bounds(3:4).', ...
            'depth',flat_depth(settings)*ones(2));
        bathy.bounds_deg = bounds;
        bathy.mode = settings.mode;
        return
    end
    if ~isfield(settings,'gebco_file') || ~(ischar(settings.gebco_file) || isstring(settings.gebco_file)) || ...
            strlength(string(settings.gebco_file))==0 || ~isfile(settings.gebco_file)
        bathy = [];
        return
    end
    try
        bathy = read_gebco(settings.gebco_file,bounds,[1400 900]);
    catch err
        if strcmp(err.identifier,'mono:GebcoCoverage')
            bathy = [];
            return
        end
        rethrow(err);
    end
    bathy.bounds_deg = bounds;
    bathy.mode = settings.mode;
end

function bounds = radius_bounds(lon, lat, radius_km)
    if nargin < 3 || isempty(radius_km), radius_km = 50; end
    validateattributes(lon,{'numeric'},{'real','finite','scalar'},mfilename,'声源经度');
    validateattributes(lat,{'numeric'},{'real','finite','scalar','>=',-90,'<=',90},mfilename,'声源纬度');
    validateattributes(radius_km,{'numeric'},{'real','finite','scalar','positive'},mfilename,'半径');
    lon = wrap_longitude(double(lon));
    lat = double(lat);
    radius_km = double(radius_km);
    R = 6371.0088;
    arc = rad2deg(radius_km / R);
    lat_cap = 89.999;
    south = max(-lat_cap, lat - arc);
    north = min(lat_cap, lat + arc);
    if south >= north
        mid = max(-lat_cap + 1e-4, min(lat_cap - 1e-4, lat));
        half_lat = min([max(arc, 1e-4), lat_cap - mid, mid + lat_cap]);
        south = mid - half_lat;
        north = mid + half_lat;
    end
    if abs(lat) + arc >= 90 || arc >= 90 || sind(arc) >= cosd(lat)
        half_lon = 180;
    else
        half_lon = asind(sind(arc) / cosd(lat));
    end
    if half_lon >= 180 - 1e-6
        west = -180;
        east = 180;
    else
        west = wrap_longitude(lon - half_lon);
        east = wrap_longitude(lon + half_lon);
        if east == -180 && west > -180
            east = 180;
        end
        if west == east
            step = max(half_lon, 1e-4);
            west = wrap_longitude(lon - step);
            east = wrap_longitude(lon + step);
            if east == -180 && west > -180
                east = 180;
            end
        end
    end
    bounds = [west east south north];
end

function lon = wrap_longitude(lon)
    outside = lon < -180 | lon > 180;
    lon(outside) = mod(lon(outside) + 180, 360) - 180;
end

function bounds = unwrap_bounds(bounds)
    validateattributes(bounds,{'numeric'},{'real','finite','vector','numel',4},mfilename,'经纬度边界');
    bounds = bounds(:).';
    if any(abs(bounds(1:2))>180) || any(abs(bounds(3:4))>90) || ...
            bounds(1)==bounds(2) || bounds(3)>=bounds(4)
        error('mono:MapBounds','经度边界须在 ±180° 内，纬度边界须在 ±90° 内。东西边界须不同，且北界须高于南界。');
    end
    if bounds(2)<bounds(1)
        bounds(2) = bounds(2)+360;
        if bounds(2)==bounds(1), bounds(2) = bounds(2)+360; end
    end
end

function bathy = read_gebco(file,bounds,max_nodes)
    persistent grid
    file = absolute_existing_file(file,'GEBCO 地形文件');
    meta = dir(file);
    stamp = [meta.datenum meta.bytes];
    if isempty(grid) || ~strcmp(grid.file,file) || ~isequal(grid.stamp,stamp)
        info = ncinfo(file,'elevation');
        dims = lower(string({info.Dimensions.Name}));
        lon_dim = find(dims=='lon',1);
        lat_dim = find(dims=='lat',1);
        if numel(dims)~=2 || isempty(lon_dim) || isempty(lat_dim)
            error('mono:GebcoDimensions','GEBCO 的 elevation 须按 lon、lat 两维定义。');
        end
        lon = double(ncread(file,'lon'));
        lat = double(ncread(file,'lat'));
        if numel(lon)<2 || numel(lat)<2 || any(diff(lon)<=0) || any(diff(lat)<=0) || ...
                any(~isfinite(lon)) || any(~isfinite(lat))
            error('mono:GebcoGrid','GEBCO 的 lon、lat 轴须为递增的有限坐标。');
        end
        missing = [];
        for k = 1:numel(info.Attributes)
            attribute = info.Attributes(k);
            if any(strcmp(attribute.Name,{'_FillValue','missing_value'}))
                missing = [missing; double(attribute.Value(:))]; %#ok<AGROW>
            end
        end
        grid = struct('file',file,'stamp',stamp,'lon',lon(:),'lat',lat(:),'lon_dim',lon_dim, ...
            'lat_dim',lat_dim,'lon_pad',2*median(diff(lon)),'lat_pad',2*median(diff(lat)), ...
            'missing',missing);
    end
    % 展开经度后选择局部节点。跨日期变更线的 NetCDF 索引分别读取。
    center = mean(bounds(1:2));
    base_lon = grid.lon+360*round((center-mean(grid.lon([1 end])))/360);
    longitudes = [base_lon-360; base_lon; base_lon+360];
    base_indices = repmat((1:numel(base_lon)).',3,1);
    selected = longitudes>=bounds(1)-grid.lon_pad & longitudes<=bounds(2)+grid.lon_pad;
    lon_values = longitudes(selected);
    x_idx = base_indices(selected);
    [lon_values,unique_idx] = unique(lon_values,'stable');
    x_idx = x_idx(unique_idx);
    y_idx = find(grid.lat>=bounds(3)-grid.lat_pad & grid.lat<=bounds(4)+grid.lat_pad);
    if numel(x_idx)<2 || numel(y_idx)<2
        error('mono:GebcoCoverage','所选区域超出 GEBCO 地形文件范围。');
    end
    [ix,x_stride] = sample_indices(numel(x_idx),max_nodes(1));
    [iy,y_stride] = sample_indices(numel(y_idx),max_nodes(2));
    x_idx = x_idx(ix);
    y_idx = y_idx(iy);
    depth = nan(numel(x_idx),numel(y_idx));
    x_ends = [0; find(diff(x_idx)~=x_stride); numel(x_idx)];
    y_ends = [0; find(diff(y_idx)~=y_stride); numel(y_idx)];
    order = [grid.lon_dim grid.lat_dim];
    start = zeros(1,2);
    count = zeros(1,2);
    stride = zeros(1,2);
    stride(order) = [x_stride y_stride];
    for bx = 1:numel(x_ends)-1
        x = (x_ends(bx)+1):x_ends(bx+1);
        for by = 1:numel(y_ends)-1
            y = (y_ends(by)+1):y_ends(by+1);
            start(order) = [x_idx(x(1)) y_idx(y(1))];
            count(order) = [numel(x) numel(y)];
            block = double(ncread(file,'elevation',start,count,stride));
            block(ismember(block,grid.missing)) = NaN;
            if grid.lon_dim==2, block = block.'; end
            depth(x,y) = -block;
        end
    end
    bathy = struct('lon',lon_values(ix),'lat',grid.lat(y_idx),'depth',depth,'source_file',file);
end

function [indices,stride] = sample_indices(count,limit)
    stride = max(1,ceil((count-1)/max(1,limit-1)));
    indices = unique([1:stride:count, count]);
end

function file = absolute_existing_file(file,label)
    if ~isfile(file), error('mono:EnvironmentFile','%s不存在：%s',label,file); end
    [ok,attributes] = fileattrib(file);
    if ok, file = attributes.Name; end
end

function cfg = core_defaults()
    root = fileparts(mfilename('fullpath'));
    core_directory = fullfile(root,'Mono_Rev_code_physical');
    previous_path = path;
    restore_path = onCleanup(@()path(previous_path));
    addpath(root,core_directory,'-begin');
    previous_directory = pwd;
    restore_directory = onCleanup(@()cd(previous_directory));
    cd(core_directory);
    cfg = reverberation_param();
end
