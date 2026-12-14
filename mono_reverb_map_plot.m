function out = mono_reverb_map_plot(action, varargin)
%MONO_REVERB_MAP_PLOT 渲染散射位置图、混响曲线并读取单元贡献。
%   window 为含首末下标的展示时段范围 [first,last]。
    out = [];
    switch action
        case 'map'
            draw_map(varargin{:});
        case 'curves'
            draw_curves(varargin{:});
        case 'lookup'
            out = lookup_cell(varargin{:});
        case 'scales'
            out = calculate_scales(varargin{:});
        case 'extent'
            out = display_extent(varargin{1});
        otherwise
            error('mono:MapPlotAction','无法识别绘图操作 %s。',action);
    end
end

function draw_map(ax, bathy, cfg, result, window, component, callback, theme, scales)
    if nargin < 7, callback = []; end
    if nargin < 8 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    component = char(component);
    colors = map_colors(theme);
    bounds = display_extent(cfg);
    configure_axes(ax, theme, callback);
    colorbar(ax,'off');
    legend(ax,'off');
    xlabel(ax,'经度 (°)');
    ylabel(ax,'纬度 (°)');
    xlim(ax,bounds(1:2));
    ylim(ax,bounds(3:4));
    daspect(ax,[1/max(0.05,cosd(mean(bounds(3:4)))) 1 1]);

    [lon,lat,depth] = display_grid(bathy,bounds);
    if ~isempty(depth)
        base_rgb = bathy_rgb(depth,colors);
        basemap = image(ax,lon([1 end]),lat([1 end]),base_rgb);
        make_passive(basemap);
    end

    if has_map_data(result)
        if nargin < 9 || isempty(scales), scales = calculate_scales(result); end
        [columns,weights,time_edges] = window_data(result,window);
        limits = scales.(component);
        palette = turbo(256);
        colormap(ax,palette);
        ax.CLim = limits;
        [vertices,faces,power] = map_faces(cfg,result,columns,weights,component,bounds);
        if ~isempty(faces)
            values = 10*log10(power);
            indices = 1+floor(size(palette,1)*(values-limits(1))/diff(limits));
            indices = max(1,min(size(palette,1),indices));
            rgb = palette(indices,:);
            rgb(power==0,:) = repmat(colors.zero,nnz(power==0),1);
            cells = patch(ax,'Faces',faces,'Vertices',vertices, ...
                'FaceVertexCData',rgb,'FaceColor','flat','EdgeColor','none');
            make_passive(cells);
        end

        scale = colorbar(ax,'eastoutside');
        scale.Color = theme.ink2;
        scale.Label.String = '单元接收功率贡献（dB，相对单位发射功率）';
        scale.Label.Color = theme.ink2;
        labels = struct('total','总混响贡献','surface','海面混响贡献','bottom','海底混响贡献');
        heading = sprintf('%s  |  接收时间窗 %.6g–%.6g s', ...
            labels.(component),time_edges(1),time_edges(2));
        if isfield(result,'time_domain_complete')
            bins = result.time_s > time_edges(1) & result.time_s <= time_edges(2);
            if any(~result.time_domain_complete(bins))
                heading = [heading '  |  散射域部分覆盖'];
            end
        end
        quality = mono_reverb_map_quality(result);
        title(ax,quality_heading(heading,quality.label));
        legend_colors = [colors.zero;colors.land;colors.water;colors.missing];
        legend_labels = {'模型零贡献','陆地','未计算水域','地形缺测'};
    else
        if isfield(cfg,'mode') && strcmp(cfg.mode,'flat')
            title(ax,'平底演示海域');
        else
            title(ax,'离线水深底图');
        end
        legend_colors = [colors.land;colors.water;colors.missing];
        legend_labels = {'陆地','水域','地形缺测'};
    end

    % Preview and calculated views share the same shoreline and missing mask.
    if ~isempty(depth), terrain_overlay(ax,lon,lat,depth,colors,theme.ink2); end

    if isfinite(cfg.longitude) && isfinite(cfg.latitude)
        source_lon = wrap_for_view(cfg.longitude,bounds);
        marker = line(ax,source_lon,cfg.latitude,'LineStyle','none','Marker','p', ...
            'MarkerSize',13,'MarkerFaceColor',[1 .78 .22],'MarkerEdgeColor',[.12 .15 .22]);
        make_passive(marker);
    end
    handles = gobjects(1,numel(legend_labels));
    for k = 1:numel(legend_labels)
        handles(k)=line(ax,NaN,NaN,'LineStyle','none','Marker','s','MarkerSize',7, ...
            'MarkerFaceColor',legend_colors(k,:),'MarkerEdgeColor',legend_colors(k,:));
        make_passive(handles(k));
    end
    key = legend(ax,handles,legend_labels,'Location','southoutside', ...
        'Orientation','horizontal','Box','off','AutoUpdate','off');
    key.TextColor = theme.ink2;
    apply_axes_labels(ax,theme);
    hold(ax,'off');
end

function lines=quality_heading(heading,label)
    lines=[heading '  |  ' label];
    if numel(lines)>52, lines={heading;label}; end
end

function draw_curves(ax, result, window, callback, theme)
    if nargin < 4, callback = []; end
    if nargin < 5 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    configure_axes(ax,theme,callback);
    legend(ax,'off');
    xlabel(ax,'发射后的接收时间 (s)');
    ylabel(ax,'混响级 (dB)');
    title(ax,'接收点混响时间曲线');
    if ~isempty(result)
        quality = mono_reverb_map_quality(result);
        heading = '接收点混响时间曲线';
        if isfield(result,'time_domain_complete') && ~all(result.time_domain_complete)
            heading = [heading '  |  散射域部分覆盖'];
        end
        title(ax,quality_heading(heading,quality.label));
        [~,~,time_edges] = window_data(result,window);
        level = [result.surface_relative_db(:),result.bottom_relative_db(:),result.total_relative_db(:)];
        finite_levels = level(isfinite(level));
        if isempty(finite_levels)
            limits = [-100 0];
        else
            low = min(finite_levels);
            high = max(finite_levels);
            padding = max(1,0.05*(high-low));
            limits = [low-padding,high+padding];
        end
        xlim(ax,[0 result.time_s(end)]);
        ylim(ax,limits);
        band = patch(ax,time_edges([1 2 2 1]),limits([1 1 2 2]), ...
            theme.accent_hi,'FaceAlpha',.13,'EdgeColor','none');
        make_passive(band);
        level(~isfinite(level)) = NaN;
        t = [0;result.time_s(:)];
        curves = stairs(ax,t,[level;level(end,:)],'LineWidth',1.3);
        colors = curve_colors(theme);
        for k = 1:numel(curves)
            curves(k).Color = colors(k,:);
        end
        make_passive(curves);
        curves(2).LineWidth = 1.7;
        curves(3).LineStyle = '--';
        key = legend(ax,curves,{'海面','海底','总混响'},'Location','northeast', ...
            'Orientation','horizontal','Box','off','AutoUpdate','off');
        key.TextColor = theme.ink2;
        if isempty(finite_levels)
            message = '已计算积分域内各时格均为模型零功率';
            if isfield(result,'time_domain_complete') && ~all(result.time_domain_complete)
                message = ['地形覆盖不足；' message];
            end
            note = text(ax,.5,.5,message,'Units','normalized', ...
                'HorizontalAlignment','center','Color',theme.ink2);
            make_passive(note);
        end
    else
        xlim(ax,'auto');
        ylim(ax,'auto');
    end
    pbaspect(ax,'auto');
    daspect(ax,'auto');
    apply_axes_labels(ax,theme);
    hold(ax,'off');
end

function [vertices,faces,power] = map_faces(cfg,result,columns,weights,component,bounds)
    count = numel(result.azimuth_deg);
    width = 360/count;
    % 大角宽也分成小扇段，避免整圆环带用单个带孔多边形绘制。
    parts = ceil(width/45);
    arc_count = max(2,ceil(width/(4*parts))+1);
    vertices_by_bearing = cell(count*parts,1);
    faces_by_bearing = cell(count*parts,1);
    power_by_bearing = cell(count*parts,1);
    vertex_offset = 0;
    for k = 1:count
        radial = result.radials{k};
        if isempty(radial), continue; end
        edges = radial.range_edges_km(:);
        rings = (1:numel(edges)-1).';
        columns_offset = (0:arc_count-1)*numel(edges);
        inner = rings+columns_offset;
        outer = inner+1;
        local_faces = [outer,fliplr(inner)];
        values = component_power(radial,columns,weights,component);
        bearing = result.azimuth_deg(k);
        sector_edges = bearing+linspace(-width/2,width/2,parts+1);
        for n = 1:parts
            theta = linspace(sector_edges(n),sector_edges(n+1),arc_count);
            [lon,lat] = destination(cfg.longitude,cfg.latitude,theta,edges);
            index = (k-1)*parts+n;
            vertices_by_bearing{index} = [wrap_for_view(lon(:),bounds),lat(:)];
            faces_by_bearing{index} = local_faces+vertex_offset;
            power_by_bearing{index} = values;
            vertex_offset = vertex_offset+numel(lon);
        end
    end
    vertices = vertcat(vertices_by_bearing{:});
    faces = vertcat(faces_by_bearing{:});
    power = vertcat(power_by_bearing{:});
end

function scale = calculate_scales(result)
    names = {'total','surface','bottom'};
    limits = [Inf(3,1),-Inf(3,1)];
    dilution_db = 0;
    if has_map_data(result)
        times = result.map_time_edges_s;
        dilution_db = 10*(log10(min(diff(times)))-log10(times(end)-times(1)));
        for k = 1:numel(result.radials)
            radial = result.radials{k};
            if isempty(radial), continue; end
            for j = 1:numel(names)
                p = component_power(radial,':',[],names{j});
                positive = p(isfinite(p) & p>0);
                if ~isempty(positive)
                    limits(j,1) = min(limits(j,1),min(positive));
                    limits(j,2) = max(limits(j,2),max(positive));
                end
            end
        end
    end
    scale = struct();
    for j = 1:numel(names)
        if isinf(limits(j,1))
            scale.(names{j}) = [-100 0];
        else
            range = 10*log10(limits(j,:));
            % 合并有贡献与零贡献的时段后，同一单元的平均值可以进一步下降。
            range(1) = min(range(2)-1,range(1)+dilution_db);
            scale.(names{j}) = range;
        end
    end
end

function info = lookup_cell(result,cfg,window,latitude,longitude,bathy)
    lon = mod(longitude+180,360)-180;
    [distance,bearing] = distance_and_bearing(cfg.longitude,cfg.latitude,lon,latitude);
    info = struct('status','outside','latitude',latitude,'longitude',lon, ...
        'distance_km',distance,'bearing_deg',bearing,'cell_range_km',NaN, ...
        'cell_bearing_deg',NaN,'range_edges_km',[NaN NaN],'bottom_depth_m',NaN, ...
        'cursor_depth_m',NaN,'cell_bottom_depth_m',NaN, ...
        'surface_power',NaN,'bottom_power',NaN,'total_power',NaN, ...
        'surface_db',NaN,'bottom_db',NaN,'total_db',NaN,'time_edges_s',[NaN NaN]);
    if nargin >= 6 && ~isempty(bathy)
        bounds = display_extent(cfg);
        [x,y,depth] = display_grid(bathy,bounds);
        q = wrap_for_view(lon,bounds);
        if ~isempty(depth) && q>=x(1) && q<=x(end) && latitude>=y(1) && latitude<=y(end)
            info.bottom_depth_m = interp2(x,y,depth,q,latitude,'linear',NaN);
            info.cursor_depth_m = info.bottom_depth_m;
            if ~isfinite(info.bottom_depth_m)
                info.status = 'missing';
                return;
            end
            if info.bottom_depth_m<=0
                info.status = 'land';
                return;
            end
        end
    end
    if ~has_map_data(result), return; end

    bearings = result.azimuth_deg;
    width = 360/numel(bearings);
    k = 1+floor(mod(bearing-bearings(1)+width/2,360)/width);
    radial = result.radials{k};
    if isempty(radial), return; end
    edges = radial.range_edges_km;
    ring = discretize(distance,edges);
    if isnan(ring), return; end

    [columns,weights,info.time_edges_s] = window_data(result,window);
    info.surface_power = radial.surface_cell_power(ring,columns)*weights;
    info.bottom_power = radial.bottom_cell_power(ring,columns)*weights;
    info.total_power = info.surface_power+info.bottom_power;
    info.surface_db = 10*log10(info.surface_power);
    info.bottom_db = 10*log10(info.bottom_power);
    info.total_db = 10*log10(info.total_power);
    info.cell_range_km = radial.range_km(ring);
    info.cell_bearing_deg = bearings(k);
    info.range_edges_km = edges(ring:ring+1);
    info.cell_bottom_depth_m = radial.bottom_depth_m(ring);
    if ~isfinite(info.bottom_depth_m), info.bottom_depth_m=info.cell_bottom_depth_m; end
    info.status = 'cell';
end

function power = component_power(radial,columns,weights,name)
    switch name
        case 'surface'
            power = radial.surface_cell_power(:,columns);
        case 'bottom'
            power = radial.bottom_cell_power(:,columns);
        case 'total'
            power = radial.surface_cell_power(:,columns)+radial.bottom_cell_power(:,columns);
        otherwise
            error('mono:MapComponent','无法识别分量 %s。',name);
    end
    if ~isempty(weights), power = power*weights; end
end

function tf = has_map_data(result)
    tf = ~isempty(result) && isfield(result,'map_time_edges_s') && numel(result.map_time_edges_s)>1;
end

function [columns,weights,limits] = window_data(result,window)
    edges = result.map_time_edges_s;
    validateattributes(window,{'numeric'},{'integer','positive','vector','nonempty','<=',numel(edges)-1});
    assert(numel(window)<=2 && window(1)<=window(end),'mono:MapWindow','展示时段末端不得早于起点。');
    columns = window(1):window(end);
    limits = edges([columns(1),columns(end)+1]);
    weights = diff(edges(columns(1):columns(end)+1));
    weights = weights(:)/diff(limits);
end

function bounds = display_extent(cfg)
    bounds = cfg.bounds_deg;
    if bounds(2)<bounds(1), bounds(2)=bounds(2)+360; end
end

function [lon,lat,depth] = display_grid(bathy,bounds)
    [lon,lat,depth] = deal([]);
    if isempty(bathy) || isempty(bathy.lon) || isempty(bathy.lat), return; end
    [lon,ix] = sort(wrap_for_view(bathy.lon(:),bounds));
    [lat,iy] = sort(bathy.lat(:));
    depth = bathy.depth(ix,iy).';
end

function rgb = bathy_rgb(depth,colors)
    level = max(0,min(1,log1p(max(0,depth))/log1p(3000)));
    rgb = zeros([size(depth),3]);
    for channel = 1:3
        layer = colors.water(channel)+(.15-level)*colors.shade(channel);
        layer(~isfinite(layer)) = colors.water(channel);
        rgb(:,:,channel) = layer;
    end
end

function terrain_overlay(ax,lon,lat,depth,colors,shore_color)
% Land and coastlines use the bilinear zero curves, as does point lookup.
% Unknown corners mask the whole interpolation cell. Cache geometry because
% changing a time window, component, or theme does not change the terrain.
    if numel(lon)<2 || numel(lat)<2, return; end
    persistent cached
    same=~isempty(cached) && isequal(cached.lon,lon) && isequal(cached.lat,lat) && isequaln(cached.depth,depth);
    if same
        render_terrain(ax,cached,colors,shore_color); return;
    end
    geometry=struct('lon',lon,'lat',lat,'depth',depth,'land_faces',[],'unknown_faces',[], ...
        'grid_vertices',[],'mixed_faces',[],'mixed_vertices',[],'shoreline',[]);
    [x,y] = meshgrid(lon,lat);
    index = reshape(1:numel(depth),size(depth));
    corners = [reshape(index(1:end-1,1:end-1),[],1), ...
        reshape(index(1:end-1,2:end),[],1), ...
        reshape(index(2:end,2:end),[],1),reshape(index(2:end,1:end-1),[],1)];
    z = depth(corners);
    unknown = any(~isfinite(z),2);
    land = all(z<=0,2) & ~unknown;
    vertices = [x(:) y(:)];
    geometry.grid_vertices=vertices;
    geometry.land_faces=corners(land,:);
    geometry.unknown_faces=corners(unknown,:);
    mixed = find(~unknown & ~land & any(z<=0,2));
    polygons = {}; shore={};
    for k = 1:numel(mixed)
        row = mixed(k);
        c=corners(row,:);
        [p,s]=mono_bilinear_land_polygons(vertices(c([1 2]),1), ...
            vertices(c([1 4]),2),reshape(z(row,[1 4 2 3]),2,2));
        polygons=[polygons,p]; shore=[shore,s]; %#ok<AGROW>
    end
    polygons = polygons(~cellfun(@isempty,polygons));
    if ~isempty(polygons)
        vertices = vertcat(polygons{:});
        sizes=cellfun(@(p)size(p,1),polygons); offsets=[0 cumsum(sizes)];
        faces=NaN(numel(sizes),max(sizes));
        for k=1:numel(sizes), faces(k,1:sizes(k))=offsets(k)+(1:sizes(k)); end
        geometry.mixed_vertices=vertices;
        geometry.mixed_faces=faces;
    end
    if ~isempty(shore)
        points=vertcat(shore{:});
        sizes=cellfun(@(p)size(p,1),shore);
        ends=cumsum(sizes);
        points=[points,zeros(size(points,1),1)];
        points(ends,3)=1;
        sequence=NaN(size(points,1)+numel(ends),2);
        ids=(1:size(points,1)).'+[0;cumsum(points(1:end-1,3))];
        sequence(ids,:)=points(:,1:2);
        geometry.shoreline=sequence;
    end
    cached=geometry;
    render_terrain(ax,geometry,colors,shore_color);
end

function render_terrain(ax,g,colors,shore_color)
    faces={g.land_faces,g.unknown_faces,g.mixed_faces};
    vertices={g.grid_vertices,g.grid_vertices,g.mixed_vertices};
    rgb={colors.land,colors.missing,colors.land};
    for k=1:3
        if isempty(faces{k}), continue; end
        h=patch(ax,'Faces',faces{k},'Vertices',vertices{k},'FaceColor',rgb{k}, ...
            'EdgeColor','none','Tag','terrain_overlay');
        make_passive(h);
    end
    if ~isempty(g.shoreline)
        h=line(ax,g.shoreline(:,1),g.shoreline(:,2),'Color',shore_color,'LineWidth',.6,'Tag','terrain_shoreline');
        make_passive(h);
    end
end

function colors = map_colors(theme)
    if strcmp(theme.mode,'dark')
        colors = struct('water',[.15 .29 .41],'shade',[.08 .13 .15], ...
            'land',[.44 .43 .33],'zero',[.44 .53 .63],'missing',[.22 .19 .26]);
    else
        colors = struct('water',[.83 .91 .97],'shade',[.15 .11 .06], ...
            'land',[.75 .73 .63],'zero',[.43 .50 .59],'missing',[.94 .95 .96]);
    end
end

function colors = curve_colors(theme)
    if strcmp(theme.mode,'dark')
        colors = [.27 .70 .97;.97 .62 .27;.87 .93 1];
    else
        colors = [.12 .49 .80;.81 .36 .08;.13 .21 .31];
    end
end

function configure_axes(ax,theme,callback)
    cla(ax);
    hold(ax,'on');
    ax.ButtonDownFcn = callback;
    ax.Color = theme.plot_bg;
    ax.XColor = theme.ink2;
    ax.YColor = theme.ink2;
    ax.GridColor = theme.grid_color;
    ax.GridAlpha = .24;
    ax.YDir = 'normal';
    ax.Layer = 'top';
    ax.Box = 'on';
    grid(ax,'on');
end

function apply_axes_labels(ax,theme)
    ax.Title.Color = theme.ink;
    ax.XLabel.Color = theme.ink2;
    ax.YLabel.Color = theme.ink2;
end

function make_passive(h)
    set(h,'HitTest','off','PickableParts','none');
end

function lon = wrap_for_view(lon,bounds)
    center = mean(bounds(1:2));
    lon = center+mod(lon-center+180,360)-180;
end

function [lon,lat] = destination(lon0,lat0,bearing,distance)
    % 球面正算，半径与 act2 的 sonar_destination 一致。
    rho = distance/6371.0088;
    argument = sind(lat0)*cos(rho)+cosd(lat0)*sin(rho).*cosd(bearing);
    lat = asind(max(-1,min(1,argument)));
    lon = lon0+atan2d(sin(rho).*sind(bearing)*cosd(lat0), ...
        cos(rho)-sind(lat0)*sind(lat));
end

function [distance,bearing] = distance_and_bearing(lon0,lat0,lon,lat)
    dlon = mod(lon-lon0+180,360)-180;
    a = sind((lat-lat0)/2)^2+cosd(lat0)*cosd(lat)*sind(dlon/2)^2;
    a = max(0,min(1,a));
    distance = 2*6371.0088*atan2(sqrt(a),sqrt(1-a));
    bearing = mod(atan2d(sind(dlon)*cosd(lat), ...
        cosd(lat0)*sind(lat)-sind(lat0)*cosd(lat)*cosd(dlon)),360);
end
