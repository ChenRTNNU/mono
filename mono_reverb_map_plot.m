function out = mono_reverb_map_plot(action, varargin)
%MONO_REVERB_MAP_PLOT 渲染散射位置图、混响曲线并读取单元贡献。
%   window 为含首末下标的展示时段范围 [first,last]。
    out = [];
    switch action
        case 'map'
            draw_map(varargin{:});
        case 'bathy'
            draw_bathy(varargin{:});
        case 'refresh'
            refresh_raster(varargin{:});
        case 'marker'
            draw_inspect_marker(varargin{:});
        case 'frame'
            show_frame(varargin{:});
        case 'curves'
            draw_curves(varargin{:});
        case 'direction_curves'
            draw_direction_curves(varargin{:});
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

function draw_bathy(ax, bathy, cfg, callback, theme, viewport, readout, density)
    if nargin < 4, callback = []; end
    if nargin < 5 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    colors = map_colors(theme);
    bounds = display_extent(cfg);
    if nargin < 6 || isempty(viewport), viewport = bounds; end
    if nargin < 7, readout = []; end
    if nargin < 8 || isempty(density), density = 1; end

    configure_axes(ax, theme, callback);
    colorbar(ax, 'off');
    legend(ax, 'off');
    xlabel(ax, '经度 (°)');
    ylabel(ax, '纬度 (°)');
    xlim(ax, viewport(1:2));
    ylim(ax, viewport(3:4));
    ax.SortMethod = 'childorder';
    daspect(ax, [1/max(0.05, cosd(mean(bounds(3:4)))) 1 1]);

    if isappdata(ax, 'ReverbPixelCache'), rmappdata(ax, 'ReverbPixelCache'); end
    [lon, lat, depth] = display_grid(bathy, viewport);
    palette = ocean_bathy_colormap();
    water = depth(isfinite(depth) & depth > 0);
    if isempty(water)
        maxDepth = 10;
    else
        maxDepth = max(water(:));
    end
    limits = [0 max(10, double(maxDepth))];
    colormap(ax, palette);
    ax.CLim = limits;

    if ~isempty(depth)
        state = struct();
        state.grid = struct('lon', lon, 'lat', lat, 'depth', depth, ...
            'colors', colors, 'outside', theme.plot_bg);
        state.palette = palette;
        state.limits = limits;
        state.density = density;
        img = image('Parent', ax, 'CData', zeros(2, 2, 3, 'uint8'), 'Tag', 'BathyRaster', ...
            'UserData', state, 'Visible', 'off');
        if isprop(img, 'Interpolation'), img.Interpolation = 'nearest'; end
        make_passive(img);
        draw_terrain(ax, lon, lat, depth, colors, theme.ink2);
    elseif isappdata(ax, 'BathyPixelCache')
        rmappdata(ax, 'BathyPixelCache');
    end

    scale = colorbar(ax, 'eastoutside');
    scale.Color = theme.ink2;
    scale.FontSize = max(10, ax.FontSize - 0.5);
    scale.Label.String = '水深 (m)';
    scale.Label.Color = theme.ink2;
    scale.Label.FontSize = max(10, ax.FontSize - 0.5);
    title(ax, '海底地形水深');

    draw_source_marker(ax, cfg, viewport);
    draw_inspect_marker(ax, readout, cfg, theme, viewport);

    legend_colors = [colors.land; palette(88, :); colors.missing];
    legend_labels = {'陆地','水域','地形缺测'};
    handles = gobjects(1, numel(legend_labels));
    for k = 1:numel(legend_labels)
        handles(k) = line(ax, NaN, NaN, 'LineStyle', 'none', 'Marker', 's', 'MarkerSize', 7, ...
            'MarkerFaceColor', legend_colors(k, :), 'MarkerEdgeColor', legend_colors(k, :));
        make_passive(handles(k));
    end
    key = legend(ax, handles, legend_labels, 'Location', 'southoutside', ...
        'Orientation', 'horizontal', 'Box', 'off', 'AutoUpdate', 'off');
    key.TextColor = theme.ink2;
    key.FontSize = max(10, ax.FontSize - 0.5);
    apply_axes_labels(ax, theme);
    hold(ax, 'off');
    if ~isempty(depth)
        drawnow nocallbacks
        refresh_raster(ax);
    end
end

function draw_map(ax, bathy, cfg, result, window, component, callback, theme, scales, viewport, density, readout)
    if nargin < 7, callback = []; end
    if nargin < 8 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    component = char(component);
    colors = map_colors(theme);
    bounds = display_extent(cfg);
    if nargin < 10 || isempty(viewport), viewport = bounds; end
    if nargin < 11 || isempty(density), density = 1; end
    if nargin < 12, readout = []; end
    sl = source_level_db(cfg);
    configure_axes(ax, theme, callback);
    colorbar(ax,'off');
    legend(ax,'off');
    xlabel(ax,'经度 (°)');
    ylabel(ax,'纬度 (°)');
    xlim(ax,viewport(1:2));
    ylim(ax,viewport(3:4));
    ax.SortMethod='childorder';
    daspect(ax,[1/max(0.05,cosd(mean(bounds(3:4)))) 1 1]);

    if isappdata(ax,'BathyPixelCache'), rmappdata(ax,'BathyPixelCache'); end
    [lon,lat,depth] = display_grid(bathy,viewport);
    show_result=has_map_data(result);
    if ~show_result && isappdata(ax,'ReverbPixelCache'), rmappdata(ax,'ReverbPixelCache'); end
    if ~show_result && ~isempty(depth)
        base_rgb = bathy_rgb(depth,colors);
        if numel(depth) > 40000
            land = isfinite(depth) & depth <= 0;
            missing = ~isfinite(depth);
            for channel = 1:3
                layer = base_rgb(:,:,channel);
                layer(land) = colors.land(channel);
                layer(missing) = colors.missing(channel);
                base_rgb(:,:,channel) = layer;
            end
            basemap = image(ax,lon([1 end]),lat([1 end]),uint8(255*base_rgb));
        else
            basemap = image(ax,lon([1 end]),lat([1 end]),base_rgb);
        end
        make_passive(basemap);
    end

    if show_result
        if nargin < 9 || isempty(scales), scales = calculate_scales(result); end
        [columns,weights,time_edges] = window_data(result,window);
        limits = double(scales.(component)) + sl;
        if ~(numel(limits)==2 && all(isfinite(limits)) && limits(2) > limits(1))
            if numel(limits)>=1 && isfinite(limits(1))
                limits = [limits(1) limits(1)+1];
            else
                limits = [-100 0] + sl;
            end
        end
        palette = turbo(256);
        colormap(ax,palette);
        ax.CLim = limits;
        % 只存本时窗的单元颜色与几何，不在图形对象中持有完整快照。
        state=raster_state(cfg,result,columns,weights,component,limits,palette,colors,sl);
        state.grid.lon=lon; state.grid.lat=lat; state.grid.depth=depth;
        state.grid.outside=theme.plot_bg;
        state.density=density;
        quality=mono_reverb_map_quality(result);
        state.quality=quality.label;
        cells=image('Parent',ax,'CData',zeros(2,2,3,'uint8'),'Tag','ReverbRaster', ...
            'UserData',state,'Visible','off');
        if isprop(cells,'Interpolation'), cells.Interpolation='nearest'; end
        make_passive(cells);

        scale = colorbar(ax,'eastoutside');
        scale.Color = theme.ink2;
        scale.FontSize = max(10, ax.FontSize - 0.5);
        if sl == 0
            scale.Label.String = '单元接收功率贡献（dB，相对单位发射功率）';
        else
            scale.Label.String = sprintf('单元混响级贡献 (dB re 1 μPa，SL=%.4g dB)', sl);
        end
        scale.Label.Color = theme.ink2;
        scale.Label.FontSize = max(10, ax.FontSize - 0.5);
        title(ax,map_heading(result,component,time_edges,state.quality));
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
    if ~isempty(depth), draw_terrain(ax,lon,lat,depth,colors,theme.ink2); end

    draw_source_marker(ax,cfg,viewport);
    draw_inspect_marker(ax,readout,cfg,theme,viewport);
    handles = gobjects(1,numel(legend_labels));
    for k = 1:numel(legend_labels)
        handles(k)=line(ax,NaN,NaN,'LineStyle','none','Marker','s','MarkerSize',7, ...
            'MarkerFaceColor',legend_colors(k,:),'MarkerEdgeColor',legend_colors(k,:));
        make_passive(handles(k));
    end
    key = legend(ax,handles,legend_labels,'Location','southoutside', ...
        'Orientation','horizontal','Box','off','AutoUpdate','off');
    key.TextColor = theme.ink2;
    key.FontSize = max(10, ax.FontSize - 0.5);
    apply_axes_labels(ax,theme);
    hold(ax,'off');
    if show_result
        drawnow nocallbacks
        refresh_raster(ax);
    end
end

function lines=map_heading(result,component,edges,quality)
    labels=struct('total','总混响贡献','surface','海面混响贡献','bottom','海底混响贡献');
    heading=sprintf('%s  |  接收时间窗 %.6g–%.6g s',labels.(component),edges(1),edges(2));
    if isfield(result,'time_domain_complete')
        bins=result.time_s>edges(1) & result.time_s<=edges(2);
        if any(~result.time_domain_complete(bins))
            heading=[heading '  |  散射域部分覆盖'];
        end
    end
    lines=quality_heading(heading,quality);
end

function show_frame(ax,curveAx,result,index,component)
    % 保留地图的视野、像素映射和固定色标，曲线只移动时窗标记。
    h=findobj(ax,'Tag','ReverbRaster');
    band=findobj(curveAx,'Tag','ReverbWindow');
    assert(isscalar(h) && isscalar(band),'当前地图或曲线不可用。');
    state=h.UserData;
    sl=0;
    if isfield(state,'sl_db') && isscalar(state.sl_db) && isfinite(state.sl_db)
        sl=double(state.sl_db);
    end
    [columns,weights,edges]=window_data(result,index);
    state.rgb=cell_colors(result,columns,weights,component,ax.CLim,colormap(ax),state.grid.colors,sl);
    h.UserData=state;
    refresh_raster(ax,true);
    ax.Title.String=map_heading(result,component,edges,state.quality);
    band.XData=edges([1 2 2 1]);
    % 长记录中的单帧可能还不到一个显示像素，用轮廓标明当前位置。
    band.EdgeColor=band.FaceColor;
    band.EdgeAlpha=.8;
end

function lines=quality_heading(heading,label)
    lines=[heading '  |  ' label];
    if numel(lines)>52, lines={heading;label}; end
end

function draw_curves(ax, result, window, callback, theme, sl_db)
    if nargin < 4, callback = []; end
    if nargin < 5 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    if nargin < 6 || isempty(sl_db) || ~isfinite(sl_db)
        sl_db = 0;
    else
        sl_db = double(sl_db);
    end
    configure_axes(ax,theme,callback);
    legend(ax,'off');
    xlabel(ax,'发射后的接收时间 (s)');
    if sl_db ~= 0
        ylabel(ax,'混响级 (dB re 1 μPa)');
    else
        ylabel(ax,'混响级 (dB)');
    end
    title(ax,'接收点混响时间曲线');
    if ~isempty(result)
        quality = mono_reverb_map_quality(result);
        heading = '接收点混响时间曲线';
        if isfield(result,'time_domain_complete') && ~all(result.time_domain_complete)
            heading = [heading '  |  散射域部分覆盖'];
        end
        title(ax,quality_heading(heading,quality.label));
        [~,~,time_edges] = window_data(result,window);
        level = [result.surface_relative_db(:),result.bottom_relative_db(:),result.total_relative_db(:)] + sl_db;
        finite_levels = level(isfinite(level));
        if isempty(finite_levels)
            limits = [-100 0] + sl_db;
        else
            low = min(finite_levels);
            high = max(finite_levels);
            padding = max(1,0.05*(high-low));
            limits = [low-padding,high+padding];
        end
        xlim(ax,[0 result.time_s(end)]);
        ylim(ax,limits);
        band = patch(ax,time_edges([1 2 2 1]),limits([1 1 2 2]), ...
            theme.accent_hi,'FaceAlpha',.13,'EdgeColor','none','Tag','ReverbWindow');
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
        key.FontSize = max(10, ax.FontSize - 0.5);
        if isempty(finite_levels)
            message = '已计算积分域内各时格均为模型零功率';
            if isfield(result,'time_domain_complete') && ~all(result.time_domain_complete)
                message = ['地形覆盖不足；' message];
            end
            note = text(ax,.5,.5,message,'Units','normalized', ...
                'HorizontalAlignment','center','Color',theme.ink2, ...
                'FontSize',max(10, ax.FontSize - 0.5));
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

function draw_direction_curves(ax, result, dirData, window, callback, theme, yLimits)
    if nargin < 4, window = []; end
    if nargin < 5, callback = []; end
    if nargin < 6 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    if nargin < 7, yLimits = []; end
    configure_axes(ax, theme, callback);
    legend(ax, 'off');
    xlabel(ax, '发射后的接收时间 (s)');
    if isstruct(dirData) && isfield(dirData, 'ylabel_text') && ~isempty(dirData.ylabel_text)
        ylabel(ax, dirData.ylabel_text);
    else
        ylabel(ax, '混响级 (dB)');
    end
    if isstruct(dirData) && isfield(dirData, 'title_text') && ~isempty(dirData.title_text)
        title(ax, dirData.title_text);
    elseif isstruct(dirData) && isfield(dirData, 'angle_deg') && isscalar(dirData.angle_deg) && isfinite(dirData.angle_deg)
        title(ax, sprintf('方位 %.4g°', dirData.angle_deg));
    else
        title(ax, '方向混响时间曲线');
    end

    hasCurve = ~isempty(result) && isstruct(dirData) && ...
        isfield(dirData, 'surface_db') && isfield(dirData, 'bottom_db') && isfield(dirData, 'total_db') && ...
        ~isempty(dirData.total_db);
    if hasCurve
        if isfield(dirData, 'time_s') && ~isempty(dirData.time_s)
            time_s = dirData.time_s(:);
        else
            time_s = result.time_s(:);
        end
        level = [dirData.surface_db(:), dirData.bottom_db(:), dirData.total_db(:)];
        finite_levels = level(isfinite(level));
        if ~isempty(yLimits) && numel(yLimits) == 2 && all(isfinite(yLimits)) && yLimits(1) < yLimits(2)
            limits = double(yLimits(:)).';
        elseif isempty(finite_levels)
            limits = [-100 0];
        else
            low = min(finite_levels);
            high = max(finite_levels);
            padding = max(1, 0.05 * (high - low));
            limits = [low - padding, high + padding];
        end
        xlim(ax, [0 time_s(end)]);
        ylim(ax, limits);
        if ~isempty(window) && has_map_data(result)
            [~, ~, time_edges] = window_data(result, window);
            band = patch(ax, time_edges([1 2 2 1]), limits([1 1 2 2]), ...
                theme.accent_hi, 'FaceAlpha', .13, 'EdgeColor', 'none', 'Tag', 'DirectionWindow');
            make_passive(band);
        end
        level(~isfinite(level)) = NaN;
        t = [0; time_s];
        curves = stairs(ax, t, [level; level(end, :)], 'LineWidth', 1.3);
        colors = curve_colors(theme);
        for k = 1:numel(curves)
            curves(k).Color = colors(k, :);
        end
        make_passive(curves);
        curves(2).LineWidth = 1.7;
        curves(3).LineStyle = '--';
        key = legend(ax, curves, {'海面','海底','总混响'}, 'Location', 'northeast', ...
            'Orientation', 'horizontal', 'Box', 'off', 'AutoUpdate', 'off');
        key.TextColor = theme.ink2;
        key.FontSize = max(10, ax.FontSize - 0.5);
        if isempty(finite_levels)
            message = '该方位各时格均为模型零功率';
            if isfield(dirData, 'empty_text') && ~isempty(dirData.empty_text)
                message = dirData.empty_text;
            end
            note = text(ax, .5, .5, message, 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'Color', theme.ink2, ...
                'FontSize', max(10, ax.FontSize - 0.5));
            make_passive(note);
        end
    else
        xlim(ax, 'auto');
        if ~isempty(yLimits) && numel(yLimits) == 2 && all(isfinite(yLimits)) && yLimits(1) < yLimits(2)
            ylim(ax, double(yLimits(:)).');
        else
            ylim(ax, 'auto');
        end
        if isstruct(dirData) && isfield(dirData, 'empty_text') && ~isempty(dirData.empty_text)
            note = text(ax, .5, .5, dirData.empty_text, 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'Color', theme.ink2, ...
                'FontSize', max(10, ax.FontSize - 0.5));
            make_passive(note);
        end
    end
    pbaspect(ax, 'auto');
    daspect(ax, 'auto');
    apply_axes_labels(ax, theme);
    hold(ax, 'off');
end

function state = raster_state(cfg,result,columns,weights,component,limits,palette,colors,sl_db)
    if nargin < 9 || isempty(sl_db) || ~isfinite(sl_db), sl_db = 0; end
    grid.source=[cfg.longitude cfg.latitude];
    grid.bearings=result.azimuth_deg(:);
    grid.colors=colors;
    n=numel(grid.bearings);
    grid.edges=cell(n,1);
    for k=1:n
        radial=result.radials{k};
        if isempty(radial), continue; end
        grid.edges{k}=radial.range_edges_km(:);
    end
    % 连续编号仅用于显示。各方位可有不同的环数、环宽和岸线截断距离。
    grid.offsets=cumsum([0;max(0,cellfun(@numel,grid.edges)-1)]);
    state.grid=grid;
    state.sl_db=double(sl_db);
    state.rgb=cell_colors(result,columns,weights,component,limits,palette,colors,state.sl_db);
end

function rgb = cell_colors(result,columns,weights,component,limits,palette,colors,sl_db)
    if nargin < 8 || isempty(sl_db) || ~isfinite(sl_db), sl_db = 0; end
    values=cell(numel(result.radials),1);
    for k=1:numel(values)
        radial=result.radials{k};
        if ~isempty(radial), values{k}=component_power(radial,columns,weights,component); end
    end
    power=vertcat(values{:});
    db=10*log10(power)+sl_db;
    span=max(eps,diff(limits));
    index=1+floor(size(palette,1)*(db-limits(1))/span);
    index(isnan(index))=1;
    index=max(1,min(size(palette,1),index));
    rgb=palette(index,:);
    rgb(power==0,:)=repmat(colors.zero,nnz(power==0),1);
    rgb=uint8(255*rgb);
end

function refresh_raster(ax,recolor)
    if nargin<2, recolor=false; end
    if isempty(ax), return; end
    for k = 1:numel(ax)
        target = ax(k);
        if ~isgraphics(target), continue; end
        hReverb = findobj(target,'Type','image','Tag','ReverbRaster');
        if ~isempty(hReverb)
            refresh_reverb_raster(target, hReverb(1), recolor);
        end
        hBathy = findobj(target,'Type','image','Tag','BathyRaster');
        if ~isempty(hBathy)
            refresh_bathy_raster(target, hBathy(1), recolor);
        end
    end
end

function sizeXY = raster_size(ax,density)
    % 等比例坐标轴的实际绘图区常小于布局分配的矩形。PNG 导出按输出 DPI 取样。
    rect=getpixelposition(ax);
    ratio=diff(ax.XLim)/diff(ax.YLim)*ax.DataAspectRatio(2)/ax.DataAspectRatio(1);
    ratio=max(1e-3,min(1e3,ratio));
    span=max(0,min(rect(3)/ratio,rect(4)));
    sizeXY=density*span*[ratio 1];
    if min(sizeXY)<96
        if ratio>=1
            sizeXY=[96*ratio 96];
        else
            sizeXY=[96 96/ratio];
        end
    end
    sizeXY=max(2,ceil(sizeXY*min(1,sqrt(4e6/max(1,prod(sizeXY))))));
end

function refresh_reverb_raster(ax,h,recolor)
    state=h.UserData;
    view=[ax.XLim ax.YLim];
    sizeXY=raster_size(ax,state.density);
    key=[view sizeXY];
    cache=getappdata(ax,'ReverbPixelCache');
    % 播放沿用同一张图像，视野不变时只更新颜色。
    sameView=~isempty(cache) && isequal(cache.key,key);
    if sameView && strcmp(h.Visible,'on') && ~recolor, return; end
    if ~sameView || (~recolor && ~isequaln(cache.grid,state.grid))
        cache=sample_grid(state.grid,view,sizeXY);
        cache.grid=state.grid;
        cache.key=key;
        setappdata(ax,'ReverbPixelCache',cache);
    end
    rgb=cache.background;
    valid=cache.ids>0;
    rgb(valid,:)=state.rgb(cache.ids(valid),:);
    set(h,'CData',reshape(rgb,sizeXY(2),sizeXY(1),3), ...
        'XData',cache.x,'YData',cache.y,'Visible','on');
end

function refresh_bathy_raster(ax,h,recolor)
    state=h.UserData;
    view=[ax.XLim ax.YLim];
    sizeXY=raster_size(ax,state.density);
    key=[view sizeXY];
    cache=getappdata(ax,'BathyPixelCache');
    sameView=~isempty(cache) && isequal(cache.key,key);
    if sameView && strcmp(h.Visible,'on') && ~recolor, return; end
    if ~sameView || (~recolor && ~isequaln(cache.grid,state.grid))
        cache=sample_bathy_grid(state.grid,view,sizeXY);
        cache.grid=state.grid;
        cache.key=key;
        setappdata(ax,'BathyPixelCache',cache);
    end
    rgb=colorize_bathy(cache.depth,cache.inside,state.limits,state.palette, ...
        state.grid.colors,state.grid.outside);
    set(h,'CData',rgb,'XData',cache.x,'YData',cache.y,'Visible','on');
end

function cache = sample_bathy_grid(grid,view,sizeXY)
    nx=sizeXY(1); ny=sizeXY(2);
    x=view(1)+((1:nx)-.5)*(view(2)-view(1))/nx;
    y=view(3)+((1:ny)-.5)*(view(4)-view(3))/ny;
    cache.x=x([1 end]); cache.y=y([1 end]);
    z=NaN(ny,nx);
    inside=false(ny,nx);
    if numel(grid.lon)>=2 && numel(grid.lat)>=2
        step=max(1,floor(200000/nx));
        for first=1:step:ny
            rows=first:min(first+step-1,ny);
            [lon,lat]=meshgrid(x,y(rows));
            in=lon>=grid.lon(1) & lon<=grid.lon(end) & lat>=grid.lat(1) & lat<=grid.lat(end);
            inside(rows,:)=in;
            z(rows,:)=interp2(grid.lon,grid.lat,grid.depth,lon,lat,'linear',NaN);
        end
    end
    cache.depth=z;
    cache.inside=inside;
end

function rgb = colorize_bathy(z,inside,limits,palette,colors,outside)
    [ny,nx]=size(z);
    nColors=size(palette,1);
    span=max(eps,diff(limits));
    idx=1+floor(nColors*(z-limits(1))/span);
    idx(~isfinite(idx))=1;
    idx=max(1,min(nColors,idx));
    water=reshape(palette(idx(:),:),ny,nx,3);
    land=inside & isfinite(z) & z<=0;
    missing=inside & ~isfinite(z);
    rgb=zeros(ny,nx,3,'uint8');
    for c=1:3
        layer=water(:,:,c);
        layer(~inside)=outside(c);
        layer(land)=colors.land(c);
        layer(missing)=colors.missing(c);
        rgb(:,:,c)=uint8(255*layer);
    end
end

function cache = sample_grid(grid,view,sizeXY)
    % 图像的 XData/YData 指首末像素中心。按行分块，避免高分辨率下大量临时矩阵。
    nx=sizeXY(1); ny=sizeXY(2);
    x=view(1)+((1:nx)-.5)*(view(2)-view(1))/nx;
    y=view(3)+((1:ny)-.5)*(view(4)-view(3))/ny;
    cache.x=x([1 end]); cache.y=y([1 end]);
    ids=zeros(ny,nx,'uint32');
    base=repmat(reshape(uint8(255*grid.outside),1,1,3),ny,nx);
    step=max(1,floor(200000/nx));
    for first=1:step:ny
        rows=first:min(first+step-1,ny);
        [lon,lat]=meshgrid(x,y(rows));
        [distance,bearing]=distance_and_bearing(grid.source(1),grid.source(2),mod(lon+180,360)-180,lat);
        sector=bearing_index(bearing,grid.bearings);
        sector(abs(lat)>90)=0;
        tile=zeros(size(distance),'uint32');
        for k=1:numel(grid.edges)
            if isempty(grid.edges{k}), continue; end
            pixels=find(sector==k);
            if isempty(pixels), continue; end
            ring=discretize(distance(pixels),grid.edges{k});
            ok=~isnan(ring);
            tile(pixels(ok))=grid.offsets(k)+ring(ok);
        end
        % 仅底图水深沿用双线性插值。每个有贡献的像素直接查原始单元，功率不插值。
        if numel(grid.lon)>=2 && numel(grid.lat)>=2
            inside=lon>=grid.lon(1) & lon<=grid.lon(end) & lat>=grid.lat(1) & lat<=grid.lat(end);
            z=interp2(grid.lon,grid.lat,grid.depth,lon,lat,'linear',NaN);
            land=inside & isfinite(z) & z<=0;
            missing=inside & ~isfinite(z);
            tile(land | missing)=0;
            water=uint8(255.*bathy_rgb(z,grid.colors));
            for c=1:3
                v=water(:,:,c);
                v(~inside)=255*grid.outside(c);
                v(land)=255*grid.colors.land(c);
                v(missing)=255*grid.colors.missing(c);
                base(rows,:,c)=v;
            end
        end
        ids(rows,:)=tile;
    end
    cache.ids=ids(:);
    cache.background=reshape(base,[],3);
end

function k = bearing_index(bearing,bearings)
    nb=numel(bearings);
    width=360/nb;
    offset=mod(bearing-bearings(1)+width/2,360);
    offset(offset>=360)=0;
    k=1+mod(floor(offset/width),nb);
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

function info = lookup_cell(result,cfg,window,latitude,longitude,bathy,viewport)
    if nargin < 7, viewport = []; end
    sl = source_level_db(cfg);
    lon = mod(longitude+180,360)-180;
    [distance,bearing] = distance_and_bearing(cfg.longitude,cfg.latitude,lon,latitude);
    info = struct('status','outside','latitude',latitude,'longitude',lon, ...
        'distance_km',distance,'bearing_deg',bearing,'cell_range_km',NaN, ...
        'cell_bearing_deg',NaN,'range_edges_km',[NaN NaN],'bottom_depth_m',NaN, ...
        'cursor_depth_m',NaN,'cell_bottom_depth_m',NaN, ...
        'surface_power',NaN,'bottom_power',NaN,'total_power',NaN, ...
        'surface_db',NaN,'bottom_db',NaN,'total_db',NaN, ...
        'source_level_db',sl,'time_edges_s',[NaN NaN]);
    if nargin >= 6 && ~isempty(bathy)
        bounds = lookup_bounds(bathy,cfg,viewport);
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
    k = bearing_index(bearing,bearings);
    radial = result.radials{k};
    if isempty(radial), return; end
    edges = radial.range_edges_km;
    ring = discretize(distance,edges);
    if isnan(ring), return; end

    [columns,weights,info.time_edges_s] = window_data(result,window);
    info.surface_power = radial.surface_cell_power(ring,columns)*weights;
    info.bottom_power = radial.bottom_cell_power(ring,columns)*weights;
    info.total_power = info.surface_power+info.bottom_power;
    info.surface_db = power_to_db(info.surface_power,sl);
    info.bottom_db = power_to_db(info.bottom_power,sl);
    info.total_db = power_to_db(info.total_power,sl);
    info.cell_range_km = radial.range_km(ring);
    info.cell_bearing_deg = bearings(k);
    info.range_edges_km = edges(ring:ring+1);
    info.cell_bottom_depth_m = radial.bottom_depth_m(ring);
    if ~isfinite(info.bottom_depth_m), info.bottom_depth_m=info.cell_bottom_depth_m; end
    info.status = 'cell';
end

function db = power_to_db(power,sl)
    if power > 0
        db = 10*log10(power) + sl;
    elseif power == 0
        db = -Inf;
    else
        db = NaN;
    end
end

function sl = source_level_db(cfg)
    sl = 0;
    if isstruct(cfg) && isfield(cfg,'source_level_db') && ...
            isscalar(cfg.source_level_db) && isfinite(cfg.source_level_db)
        sl = double(cfg.source_level_db);
    end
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
    bounds = unwrap_view_bounds(cfg.bounds_deg);
end

function bounds = unwrap_view_bounds(bounds)
    bounds = double(bounds(:).');
    if bounds(2)<bounds(1), bounds(2)=bounds(2)+360; end
end

function bounds = lookup_bounds(bathy,cfg,viewport)
    if nargin >= 3 && ~isempty(viewport) && numel(viewport)==4 && all(isfinite(viewport))
        bounds = unwrap_view_bounds(viewport);
    elseif isstruct(bathy) && isfield(bathy,'bounds_deg') && ...
            numel(bathy.bounds_deg)==4 && all(isfinite(bathy.bounds_deg))
        bounds = unwrap_view_bounds(bathy.bounds_deg);
    elseif isstruct(bathy) && isfield(bathy,'lon') && isfield(bathy,'lat') && ...
            numel(bathy.lon)>=2 && all(diff(bathy.lon(:))>0) && max(diff(bathy.lon(:)))<180
        bounds = [double(bathy.lon(1)) double(bathy.lon(end)) ...
            min(double(bathy.lat(:))) max(double(bathy.lat(:)))];
    else
        bounds = display_extent(cfg);
    end
end

function [lon,lat,depth] = display_grid(bathy,bounds)
    [lon,lat,depth] = deal([]);
    if isempty(bathy) || isempty(bathy.lon) || isempty(bathy.lat), return; end
    bounds = unwrap_view_bounds(bounds);
    raw_lon = double(bathy.lon(:));
    center = mean(bounds(1:2));
    contiguous = numel(raw_lon)>=2 && all(diff(raw_lon)>0) && ...
        (isfield(bathy,'bounds_deg') || max(diff(raw_lon))<180);
    if contiguous
        shift = 360*round((center-mean(raw_lon([1 end])))/360);
        shifted = raw_lon+shift;
        span = raw_lon(end)-raw_lon(1);
        if span<359 || (shifted(1)<=bounds(1) && shifted(end)>=bounds(2))
            lon = shifted;
            ix = (1:numel(lon)).';
        else
            [lon,ix] = sort(wrap_for_view(raw_lon,bounds));
            [lon,u] = unique(lon,'stable');
            ix = ix(u);
        end
    else
        [lon,ix] = sort(wrap_for_view(raw_lon,bounds));
        [lon,u] = unique(lon,'stable');
        ix = ix(u);
    end
    [lat,iy] = sort(double(bathy.lat(:)));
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

function draw_terrain(ax,lon,lat,depth,colors,shore_color)
    if numel(lon)<2 || numel(lat)<2, return; end
    if numel(depth) <= 40000
        terrain_overlay(ax,lon,lat,depth,colors,shore_color);
    else
        fast_shoreline(ax,lon,lat,depth,shore_color);
    end
end

function fast_shoreline(ax,lon,lat,depth,shore_color)
    if numel(lon)<2 || numel(lat)<2, return; end
    persistent cached
    same = ~isempty(cached) && isequal(cached.lon,lon) && isequal(cached.lat,lat) && isequaln(cached.depth,depth);
    if ~same
        sequence = [];
        finiteDepth = depth(isfinite(depth));
        if ~isempty(finiteDepth) && any(finiteDepth <= 0) && any(finiteDepth > 0) && ...
                all(diff(lon) > 0) && all(diff(lat) > 0)
            C = contourc(double(lon(:)), double(lat(:)), double(depth), [0 0]);
            if ~isempty(C)
                k = 1;
                nCols = size(C, 2);
                while k <= nCols
                    cnt = C(2, k);
                    C(:, k) = NaN;
                    k = k + cnt + 1;
                end
                sequence = C.';
            end
        end
        cached = struct('lon',lon,'lat',lat,'depth',depth,'shoreline',sequence);
    end
    if ~isempty(cached.shoreline)
        h = line(ax, cached.shoreline(:,1), cached.shoreline(:,2), ...
            'Color', shore_color, 'LineWidth', .6, 'Tag', 'terrain_shoreline');
        make_passive(h);
    end
end

function draw_source_marker(ax,cfg,bounds)
    if isstruct(cfg) && isfield(cfg,'longitude') && isfield(cfg,'latitude') && ...
            isfinite(cfg.longitude) && isfinite(cfg.latitude)
        source_lon = wrap_for_view(cfg.longitude,bounds);
        marker = line(ax,source_lon,cfg.latitude,'LineStyle','none','Marker','p', ...
            'MarkerSize',13,'MarkerFaceColor',[1 .78 .22],'MarkerEdgeColor',[.12 .15 .22], ...
            'Tag','SourceMarker');
        make_passive(marker);
    end
end

function draw_inspect_marker(ax,readout,cfg,theme,viewport)
    if nargin < 4 || isempty(theme), theme = mono_reverb_map_theme('light'); end
    if nargin < 5, viewport = []; end
    if ~isgraphics(ax), return; end
    tags = {'InspectMarkerHalo','InspectMarker','InspectMarkerCross'};
    if isempty(readout) || ~isstruct(readout) || ...
            ~isfield(readout,'longitude') || ~isfield(readout,'latitude') || ...
            ~isscalar(readout.longitude) || ~isscalar(readout.latitude) || ...
            ~isfinite(readout.longitude) || ~isfinite(readout.latitude)
        for k = 1:numel(tags)
            delete(findobj(ax,'Tag',tags{k}));
        end
        return;
    end
    if ~isempty(viewport) && numel(viewport)==4 && all(isfinite(viewport))
        bounds = unwrap_view_bounds(viewport);
    elseif all(isfinite(ax.XLim)) && diff(ax.XLim)>0 && ...
            ~(isequal(ax.XLim,[0 1]) && isequal(ax.YLim,[0 1]) && isempty(ax.Children))
        bounds = [ax.XLim ax.YLim];
    elseif nargin >= 3 && isstruct(cfg) && isfield(cfg,'bounds_deg')
        bounds = display_extent(cfg);
    else
        bounds = [ax.XLim ax.YLim];
    end
    x = wrap_for_view(readout.longitude,bounds);
    y = readout.latitude;
    if strcmp(theme.mode,'dark')
        haloColor = [0.05 0.08 0.13];
        mainColor = [1.00 1.00 1.00];
        crossColor = [1.00 0.92 0.30];
    else
        haloColor = [1.00 1.00 1.00];
        mainColor = [0.88 0.12 0.32];
        crossColor = [0.88 0.12 0.32];
    end
    update_or_create_marker(ax,'InspectMarkerHalo',x,y,'o',13,3.0,haloColor);
    update_or_create_marker(ax,'InspectMarker',x,y,'o',11,1.8,mainColor);
    update_or_create_marker(ax,'InspectMarkerCross',x,y,'+',13,1.5,crossColor);
end

function update_or_create_marker(ax,tag,x,y,markerStyle,markerSize,lineWidth,edgeColor)
    h = findobj(ax,'Tag',tag);
    if numel(h) > 1
        delete(h(2:end));
        h = h(1);
    end
    if isempty(h)
        h = line('Parent',ax,'XData',x,'YData',y,'LineStyle','none', ...
            'Marker',markerStyle,'MarkerSize',markerSize,'LineWidth',lineWidth, ...
            'MarkerEdgeColor',edgeColor,'MarkerFaceColor','none','Tag',tag);
        make_passive(h);
    else
        set(h,'XData',x,'YData',y,'Marker',markerStyle,'MarkerSize',markerSize, ...
            'LineWidth',lineWidth,'MarkerEdgeColor',edgeColor,'MarkerFaceColor','none');
    end
end

function palette = ocean_bathy_colormap()
    stops = [0, 0.14, 0.34, 0.58, 0.80, 1.00];
    anchors = [ ...
        0.56, 0.90, 0.91; ...
        0.27, 0.75, 0.86; ...
        0.13, 0.55, 0.79; ...
        0.08, 0.35, 0.65; ...
        0.05, 0.19, 0.45; ...
        0.02, 0.08, 0.23];
    palette = interp1(stops, anchors, linspace(0, 1, 256), 'linear');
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

function [distance,bearing] = distance_and_bearing(lon0,lat0,lon,lat)
    dlon = mod(lon-lon0+180,360)-180;
    a = sind((lat-lat0)/2).^2+cosd(lat0).*cosd(lat).*sind(dlon/2).^2;
    a = max(0,min(1,a));
    distance = 2*6371.0088*atan2(sqrt(a),sqrt(1-a));
    bearing = mod(atan2d(sind(dlon).*cosd(lat), ...
        cosd(lat0).*sind(lat)-sind(lat0).*cosd(lat).*cosd(dlon)),360);
    bearing(bearing>=360) = 0;
end
