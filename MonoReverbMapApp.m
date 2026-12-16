classdef MonoReverbMapApp < handle
%MONOREVERBMAPAPP 单声源、水平同址收发的海域混响地图。
    properties (SetAccess = private)
        Figure
        Settings
        Environment = []
        Result = []
        Scales = []
        WindowIndices = []
        Layer = 'total'
        Readout = []
        Stale = false
    end

    properties (Access = private)
        Bathy = []
        ResultSettings = []
        ResultEnvironment = []
        Inputs = struct()
        MapAxes
        CurveAxes
        SspAxes
        EnvironmentLabel
        StatusLabel
        DataLabel
        ProgressLabel
        ResultLabel
        SourceDepthLabel
        ReadoutLabel
        WindowFields
        WindowButton
        PlayButton
        FullPlayButton
        StopButton
        FrameRate
        FrameLabel
        PlayTimer = []
        PlayRange = []
        LayerField
        RunButton
        CancelButton
        SaveButton
        CsvButton
        PngButton
        SideButtons
        SidePanels
        MapButtons
        ThemeButtons
        MapTool = 'inspect'
        SidebarTab = 1
        ThemeMode = 'dark'
        Theme
        Busy = false
        CancelRequested = false
        CloseRequested = false
        Drag = []
        DragGraphic = []
    end

    methods
        function app = MonoReverbMapApp(settings, visible)
            if nargin < 1, settings = mono_reverb_map_environment('defaults'); end
            if nargin < 2, visible = 'on'; end
            if ~isfield(settings,'computation_mode'), settings.computation_mode='quick'; end
            if ~isfield(settings,'bearing_workers'), settings.bearing_workers=1; end
            if ~isfield(settings,'parallel_budget_mib'), settings.parallel_budget_mib=512; end
            app.Settings = settings;
            app.Theme = mono_reverb_map_theme(app.ThemeMode);
            app.build();
            app.syncInputs();
            app.updateTheme();
            if strcmp(visible, 'on')
                app.Figure.Visible = 'on';
                app.guard(@() app.setBounds(settings.bounds_deg));
            else
                app.setBounds(settings.bounds_deg);
            end
        end

        function delete(app)
            app.releaseTimer();
            if isgraphics(app.Figure)
                delete(app.Figure);
            end
        end

        function setBounds(app, bounds)
            % 视图范围与径向计算范围独立。已选时窗保持不变。
            settings = app.Settings;
            settings.bounds_deg = bounds;
            [bathy, depth] = mono_reverb_map_environment('map', settings);
            app.Settings = settings;
            app.Bathy = bathy;
            app.syncBounds();
            app.redrawMap(false);
            app.showDepth(depth);
            app.setStatus('海域底图已更新');
        end

        function setSource(app, longitude, latitude)
            settings = app.Settings;
            settings.longitude = wrapLongitude(longitude);
            settings.latitude = latitude;
            depth = mono_reverb_map_environment('depth', settings);
            assert(isfinite(depth) && depth > 0, '声源须放在有有效水深的水域。');
            app.Settings = settings;
            app.Inputs.longitude.Value = settings.longitude;
            app.Inputs.latitude.Value = settings.latitude;
            app.showDepth(depth);
            app.settingsChanged();
            app.setStatus('声源位置已更新');
        end

        function env = previewEnvironment(app)
            env = mono_reverb_map_environment('preview', app.Settings);
            app.Environment = env;
            app.showDepth(env.source_depth_m);
            app.redrawEnvironment();
            app.setStatus('环境预览已更新');
        end

        function run(app, outputRoot)
            if app.Busy, return; end
            app.resetPlayback();
            if app.Inputs.longitude.Value ~= app.Settings.longitude || app.Inputs.latitude.Value ~= app.Settings.latitude
                app.setSource(app.Inputs.longitude.Value, app.Inputs.latitude.Value);
            end
            app.Busy = true;
            app.CancelRequested = false;
            app.RunButton.Enable = 'off';
            app.CancelButton.Enable = 'on';
            app.enableInputs(false);
            app.refreshButtons();
            finished = onCleanup(@() app.finishRun());
            app.setStatus('正在读取计算半径内的地形与环境');
            app.ProgressLabel.Text = sprintf('方位 0 / %d', app.Settings.bearing_count);
            drawnow;
            try
                settings = app.Settings;
                app.progress(0, settings.bearing_count);
                env = app.previewEnvironment();
                [cfg, env] = mono_reverb_map_environment('prepare', settings, env);
                app.Environment = env;
                app.progress(0, settings.bearing_count);
                root = fileparts(mfilename('fullpath'));
                if nargin < 2, outputRoot = fullfile(root, 'output'); end
                if ~isfolder(outputRoot), mkdir(outputRoot); end
                [ok, outputInfo] = fileattrib(outputRoot);
                assert(ok, '无法读取输出目录。');
                outputRoot = outputInfo.Name;
                originalPath = path;
                restorePath = onCleanup(@() path(originalPath));
                addpath(root, fullfile(root, 'Mono_Rev_code_physical'), '-begin');
                originalDirectory = pwd;
                restoreDirectory = onCleanup(@() cd(originalDirectory));
                cd(fullfile(root, 'Mono_Rev_code_physical'));
                result = fun_computation_RL_Main(cfg, tempname(outputRoot), ...
                    @(completed, count) app.progress(completed, count), ...
                    @(message) app.pollWorkers(message));
            catch err
                if strcmp(err.identifier, 'mono:AppCancelled')
                    app.setStatus('本次计算已取消');
                    return;
                end
                rethrow(err);
            end
            clear restoreDirectory restorePath;
            env.radial_extent_km = result.radial_extent_km;
            env.radial_extent_reference = 'core_scattering_extent';
            env.radial_status = result.domain_status_by_bearing;
            app.Environment = env;
            app.Result = result;
            app.ResultSettings = settings;
            app.ResultEnvironment = env;
            app.Scales = mono_reverb_map_plot('scales', result);
            app.Stale = false;
            total = result.total_relative_db;
            [~, peak] = max(total);
            if all(~isfinite(total)), peak = 1; end
            t = result.time_s(peak);
            edges = result.map_time_edges_s;
            idx = find(t > edges(1:end-1), 1, 'last');
            if isempty(idx), idx = 1; end
            app.WindowIndices = [idx idx];
            app.Readout = [];
            app.redrawResults(true);
            quality = mono_reverb_map_quality(result);
            app.setStatus(sprintf('计算完成 · %d 个进程  |  %s',result.execution.workers,quality.label));
        end

        function selectWindow(app, startTime, endTime)
            if isempty(app.Result), return; end
            app.resetPlayback();
            app.WindowIndices = windowIndices(app.Result.map_time_edges_s,startTime,endTime);
            app.redrawResults(true);
        end

        function play(app,startTime,endTime)
            % 无参数播放全程。范围只用于选帧，WindowIndices 始终对应当前显示帧。
            app.requireCurrentResult();
            edges=app.Result.map_time_edges_s;
            if nargin==1, startTime=edges(1); endTime=edges(end); end
            range=windowIndices(edges,startTime,endTime);
            app.resetPlayback();
            app.PlayRange=range;
            app.WindowFields(1).Value=edges(range(1));
            app.WindowFields(2).Value=edges(range(2)+1);
            app.showFrame(range(1));
            if range(1)<range(2)
                app.startClock();
            else
                app.setStatus('所选范围仅含一帧，可扩大时窗或选择全程播放');
            end
        end

        function pausePlayback(app)
            if isempty(app.PlayTimer), return; end
            app.releaseTimer();
            app.PlayButton.Text='继续';
            app.setStatus('已暂停播放');
        end

        function stopPlayback(app)
            if isempty(app.PlayRange), return; end
            app.releaseTimer();
            app.showFrame(app.PlayRange(1));
            app.resetPlayback();
            app.setStatus('已回到播放起点');
        end

        function setLayer(app, layer)
            app.Layer = validatestring(layer, {'total','surface','bottom'});
            app.LayerField.Value = app.Layer;
            app.redrawMap(true);
        end

        function info = inspect(app, latitude, longitude)
            result = app.Result;
            settings = app.ResultSettings;
            if isempty(result) || app.Stale
                result = [];
                settings = app.Settings;
            end
            info = mono_reverb_map_plot('lookup', result, settings, ...
                app.WindowIndices, latitude, longitude, app.Bathy);
            app.Readout = info;
            app.updateReadout();
        end

        function saveResult(app, filename)
            app.requireCurrentResult();
            app.pausePlayback();
            snapshot = struct('version', 1, 'settings', app.Settings, ...
                'environment', app.ResultEnvironment, 'result', app.Result, 'bathy', app.Bathy, ...
                'scales', app.Scales, 'window_indices', app.WindowIndices, ...
                'layer', app.Layer, 'theme', app.ThemeMode, 'readout', app.Readout, ...
                'viewport', app.viewport());
            % 普通快照用 v7，避免 v7.3 为大量小结构体字段逐一创建 HDF5 对象。
            % 大快照仍保留 v7.3。先在目标目录写完并检查，再替换目标文件。
            filename = char(filename);
            [folder,stem,ext] = fileparts(filename);
            if isempty(folder), folder = pwd; end
            if isempty(ext), ext = '.mat'; end
            target = fullfile(folder,[stem ext]);
            assert(isfolder(folder) && ~isfolder(target),'请选择有效的 MAT 文件路径。');
            partial = [tempname(folder) '.mat'];
            cleanup = onCleanup(@() removePartialSnapshot(partial));
            info = whos('snapshot');
            if info.bytes < 1024^3
                save(partial, 'snapshot', '-v7');
            else
                save(partial, 'snapshot', '-v7.3');
            end
            assert(~isempty(whos('-file',partial,'snapshot')), 'MAT 文件中未写入完整快照。');
            [ok,msg] = movefile(partial,target);
            assert(ok,'无法保存 MAT 文件。%s',msg);
        end

        function openResult(app, filename)
            app.pausePlayback();
            contents = load(filename, 'snapshot');
            required = {'version','settings','environment','result','bathy','scales', ...
                'window_indices','layer','theme','readout','viewport'};
            assert(isfield(contents, 'snapshot') && isscalar(contents.snapshot) && ...
                isstruct(contents.snapshot) && all(isfield(contents.snapshot, required)) && ...
                isequal(contents.snapshot.version, 1), '请选择本 App 保存的混响结果 MAT。');
            s = contents.snapshot;
            assert(isstruct(s.result) && isfield(s.result, 'map_time_edges_s') && ...
                numel(s.result.map_time_edges_s) >= 2, '文件中缺少地图时段。');
            validateattributes(s.window_indices, {'numeric'}, {'numel',2,'integer','positive', ...
                '<',numel(s.result.map_time_edges_s)});
            assert(s.window_indices(1) <= s.window_indices(2), '文件中的接收时段无效。');
            validateattributes(s.viewport, {'numeric'}, {'real','finite','numel',4});
            assert(s.viewport(1) < s.viewport(2) && s.viewport(3) < s.viewport(4), ...
                '文件中的地图视图范围无效。');
            app.resetPlayback();
            app.Layer = validatestring(s.layer, {'total','surface','bottom'});
            app.ThemeMode = validatestring(s.theme, {'dark','light'});
            % 旧结果保持原有验收信息，默认值只用于下一次重算。
            if ~isfield(s.settings,'computation_mode'), s.settings.computation_mode='quick'; end
            if ~isfield(s.settings,'bearing_workers'), s.settings.bearing_workers=1; end
            if ~isfield(s.settings,'parallel_budget_mib'), s.settings.parallel_budget_mib=512; end
            app.Settings = s.settings;
            app.ResultSettings = s.settings;
            app.Environment = s.environment;
            app.ResultEnvironment = s.environment;
            app.Bathy = s.bathy;
            previousPath = path;
            restorePath = onCleanup(@()path(previousPath));
            addpath(fullfile(fileparts(mfilename('fullpath')),'Mono_Rev_code_physical'),'-begin');
            app.Result = reverberation_map_areas(s.result);
            clear restorePath
            app.Scales = s.scales;
            app.WindowIndices = s.window_indices;
            app.Readout = s.readout;
            app.Stale = false;
            app.syncInputs();
            if ~isempty(app.Environment), app.showDepth(app.Environment.source_depth_m); end
            app.updateTheme();
            app.applyViewport(app.MapAxes, s.viewport);
            app.ProgressLabel.Text = sprintf('方位 %d / %d', numel(app.Result.azimuth_deg), numel(app.Result.azimuth_deg));
            quality = mono_reverb_map_quality(app.Result);
            app.setStatus(['已打开保存的混响结果  |  ' quality.label]);
        end

        function exportCurves(app, filename)
            app.requireCurrentResult();
            app.pausePlayback();
            r = app.Result;
            curves = table(r.time_s(:), r.surface_relative_db(:), r.bottom_relative_db(:), ...
                r.total_relative_db(:), 'VariableNames', {'time_s','surface_relative_db', ...
                'bottom_relative_db','total_relative_db'});
            if isfield(r,'time_domain_complete')
                curves.time_domain_complete = r.time_domain_complete(:);
            end
            if isfield(r,'boundary_sampling_passed')
                curves.boundary_sampling_passed = repmat(r.boundary_sampling_passed,height(curves),1);
            end
            quality = mono_reverb_map_quality(r);
            names = fieldnames(quality.csv);
            for k = 1:numel(names)
                curves.(names{k}) = repmat(quality.csv.(names{k}),height(curves),1);
            end
            writetable(curves, filename);
        end

        function exportFigure(app, filename)
            app.requireCurrentResult();
            app.pausePlayback();
            fig = figure('Visible','off','Color',app.Theme.bg, 'Position',[100 100 1100 850]);
            closeExport = onCleanup(@() delete(fig));
            tiles = tiledlayout(fig, 3, 1, 'TileSpacing','compact','Padding','compact');
            mapAx = nexttile(tiles, [2 1]);
            mono_reverb_map_plot('map', mapAx, app.Bathy, app.Settings, app.Result, ...
                app.WindowIndices, app.Layer, [], app.Theme, app.Scales, ...
                app.viewport(), 180/get(groot,'ScreenPixelsPerInch'));
            mono_reverb_map_plot('curves', nexttile(tiles), app.Result, app.WindowIndices, [], app.Theme);
            drawnow nocallbacks
            mono_reverb_map_plot('refresh',mapAx);
            exportgraphics(tiles, filename, 'Resolution',180, 'BackgroundColor',app.Theme.bg);
        end
    end

    methods (Access = private)
        function togglePlayback(app)
            if ~isempty(app.PlayTimer)
                app.pausePlayback();
            elseif ~isempty(app.PlayRange) && app.WindowIndices(1)<app.PlayRange(2)
                app.startClock();
            else
                app.play(app.WindowFields(1).Value,app.WindowFields(2).Value);
            end
        end

        function changeFrameRate(app)
            if ~isempty(app.PlayTimer)
                app.releaseTimer();
                app.startClock();
            end
        end

        function startClock(app)
            % 绘制较慢时丢弃积压的定时事件，每次回调只前进一帧。
            period=1/app.FrameRate.Value;
            app.PlayTimer=timer('Name','MonoReverbMapPlayback','ExecutionMode','fixedRate', ...
                'BusyMode','drop','Period',period,'StartDelay',period, ...
                'TimerFcn',@(source,~) app.nextFrame(source));
            try
                start(app.PlayTimer);
            catch err
                app.resetPlayback();
                rethrow(err);
            end
            app.PlayButton.Text='暂停';
            app.setStatus('正在逐帧播放混响地图');
        end

        function nextFrame(app,source)
            if isempty(app.PlayTimer) || ~isequal(source,app.PlayTimer), return; end
            try
                app.showFrame(app.WindowIndices(1)+1);
                if app.WindowIndices(1)>=app.PlayRange(2)
                    app.releaseTimer();
                    app.PlayButton.Text='重播选段';
                    app.setStatus('播放完成，已停在最后一帧');
                end
            catch err
                app.resetPlayback();
                app.setStatus(['播放已停止 · ' err.message]);
            end
        end

        function showFrame(app,k)
            mono_reverb_map_plot('frame',app.MapAxes,app.CurveAxes,app.Result,k,app.Layer);
            app.WindowIndices=[k k];
            if ~isempty(app.Readout)
                app.inspect(app.Readout.latitude,app.Readout.longitude);
            end
            edges=app.Result.map_time_edges_s;
            app.FrameLabel.Text=sprintf('%d/%d   %.6g–%.6g s', ...
                k-app.PlayRange(1)+1,diff(app.PlayRange)+1,edges(k),edges(k+1));
            app.StopButton.Enable='on';
            drawnow nocallbacks
        end

        function releaseTimer(app)
            clockHandle=app.PlayTimer;
            app.PlayTimer=[];
            if ~isempty(clockHandle) && isvalid(clockHandle)
                stop(clockHandle);
                delete(clockHandle);
            end
        end

        function resetPlayback(app)
            if ~isempty(app.PlayRange), app.setStatus('已退出播放'); end
            app.releaseTimer();
            app.PlayRange=[];
            app.PlayButton.Text='播放选段';
            app.StopButton.Enable='off';
            app.FrameLabel.Text='';
        end

        function build(app)
            screen = get(groot, 'ScreenSize');
            width = max(860, min(1450, screen(3)-70));
            height = max(645, min(900, screen(4)-105));
            app.Figure = uifigure('Name','海域混响地图', 'Visible','off', ...
                'Position',[max(1, (screen(3)-width)/2), max(35, (screen(4)-height)/2), width, height]);
            app.Figure.CloseRequestFcn = @(~,~) app.closeApp();
            app.Figure.DeleteFcn = @(~,~) app.releaseTimer();
            app.Figure.WindowButtonDownFcn = @(~,~) app.pointerDown();
            app.Figure.WindowButtonMotionFcn = @(~,~) app.pointerMove();
            app.Figure.WindowButtonUpFcn = @(~,~) app.guard(@() app.pointerUp());
            app.Figure.WindowScrollWheelFcn = @(~,event) app.scrollMap(event);
            app.Figure.WindowKeyPressFcn = @(~,event) app.keyPress(event);

            root = app.grid(app.Figure, {44,'1x',27}, {'1x'}, 'bg');
            root.Padding = [0 0 0 0];
            root.RowSpacing = 1;
            top = app.grid(root, {'1x'}, {168,'1x',82,82,76,79,50,50}, 'topbar_bg');
            top.Padding = [10 7 10 7];
            uilabel(top, 'Text','海域混响地图', 'FontSize',19, 'FontWeight','bold', ...
                'UserData',struct('ThemeRole','accent2'));
            app.ResultLabel = uilabel(top, 'Text','', 'FontWeight','bold');
            app.button(top, '打开 MAT', @() app.openDialog());
            app.SaveButton = app.button(top, '保存 MAT', @() app.exportDialog('MAT'));
            app.CsvButton = app.button(top, '曲线 CSV', @() app.exportDialog('CSV'));
            app.PngButton = app.button(top, '图表 PNG', @() app.exportDialog('PNG'));
            app.ThemeButtons = [app.button(top, '深色', @() app.setTheme('dark')), ...
                app.button(top, '浅色', @() app.setTheme('light'))];

            work = app.grid(root, {'1x'}, {318,'1x'}, 'bg');
            work.Padding = [5 4 5 4];
            app.buildSidebar(work);
            app.buildPlots(work);

            status = app.grid(root, {'1x'}, {120,104,110,'1x'}, 'topbar_bg');
            status.Padding = [10 1 10 2];
            app.DataLabel = uilabel(status, 'Text','地形');
            uilabel(status, 'Text','Bellhop N×2D', 'UserData',struct('ThemeRole','accent2'));
            app.ProgressLabel = uilabel(status, 'Text','方位 —');
            app.StatusLabel = uilabel(status, 'Text','就绪', 'UserData',struct('ThemeRole','ok_text'));
        end

        function buildSidebar(app, parent)
            side = app.grid(parent, {59,'1x',42}, {'1x'}, 'panel');
            side.Padding = [5 5 5 5];
            tabs = app.grid(side, {'1x','1x'}, {'1x','1x'}, 'panel2');
            tabs.Padding = [0 0 0 0];
            titles = {'海域与声源','环境与散射','计算精度','数据路径'};
            host = app.grid(side, {'1x'}, {'1x'}, 'panel');
            host.Padding = [0 0 0 0];
            app.SideButtons = gobjects(1, numel(titles));
            app.SidePanels = gobjects(1, numel(titles));
            for k = 1:numel(titles)
                app.SideButtons(k) = app.button(tabs, titles{k}, @() app.switchTab(k));
                p = uipanel(host, 'BorderType','none', 'Visible','off');
                p.Layout.Row = 1;
                p.Layout.Column = 1;
                app.SidePanels(k) = p;
            end
            app.SidePanels(1).Visible = 'on';
            app.buildScene(app.SidePanels(1));
            app.buildEnvironment(app.SidePanels(2));
            app.buildPrecision(app.SidePanels(3));
            app.buildPaths(app.SidePanels(4));

            footer = app.grid(side, {'1x'}, {'1x','1x'}, 'panel2');
            footer.Padding = [0 5 0 5];
            app.RunButton = app.button(footer, '开始计算', @() app.run());
            app.RunButton.FontWeight = 'bold';
            app.RunButton.UserData = struct('ThemeRole','primary');
            app.CancelButton = uibutton(footer, 'Text','取消计算', 'Enable','off', ...
                'Tooltip','并行时取消本次任务，串行时在当前方位结束后停止', 'ButtonPushedFcn',@(~,~) app.cancel());
        end

        function buildScene(app, parent)
            g = app.sidebarGrid(parent, [24 repmat(26,1,5) 28 24 repmat(26,1,5) 28 38]);
            app.heading(g, 1, '显示海域');
            app.dropdown(g, 2, '地形', 'mode', {'GEBCO 水深','平底演示'}, {'gebco','flat'}, ...
                @() app.changeMode());
            app.number(g, 3, '西界经度 / °', 'west', [-180 180], []);
            app.number(g, 4, '东界经度 / °', 'east', [-180 180], []);
            app.number(g, 5, '南界纬度 / °', 'south', [-90 90], []);
            app.number(g, 6, '北界纬度 / °', 'north', [-90 90], []);
            b = app.button(g, '载入显示范围', @() app.setBounds( ...
                [app.Inputs.west.Value app.Inputs.east.Value app.Inputs.south.Value app.Inputs.north.Value]));
            b.Layout.Row = 7; b.Layout.Column = [1 2];
            app.heading(g, 8, '声源与同址接收点');
            app.number(g, 9, '经度 / °', 'longitude', [-180 180], []);
            app.number(g, 10, '纬度 / °', 'latitude', [-90 90], []);
            app.number(g, 11, '发射深度 / m', 'tx_depth_m', [eps Inf], @() app.editInputs());
            app.number(g, 12, '接收深度 / m', 'rx_depth_m', [eps Inf], @() app.editInputs());
            app.number(g, 13, '中心频率 / Hz', 'CenterFrequencyHz', [eps Inf], @() app.editInputs());
            b = app.button(g, '应用声源坐标', @() app.setSource(app.Inputs.longitude.Value, app.Inputs.latitude.Value));
            b.Layout.Row = 14; b.Layout.Column = [1 2];
            app.SourceDepthLabel = uilabel(g, 'Text','当地水深 —', 'WordWrap','on', ...
                'UserData',struct('ThemeRole','accent2'));
            app.SourceDepthLabel.Layout.Row = 15; app.SourceDepthLabel.Layout.Column = [1 2];
        end

        function buildEnvironment(app, parent)
            g = app.sidebarGrid(parent, [24 26 27 24 26 26 26 26 25 26 26 26 28 74 150]);
            app.heading(g, 1, '声速剖面');
            months = arrayfun(@(m) sprintf('%d 月', m), 1:12, 'UniformOutput',false);
            periods = [{'年平均'},months,{'1–3 月','4–6 月','7–9 月','10–12 月'}];
            app.dropdown(g, 2, 'WOA 时段', 'woa_period', periods, num2cell(0:16), @() app.editInputs());
            app.pathField(g, 3, '自备剖面', 'ssp_file', 'profile');
            app.heading(g, 4, '海底介质');
            app.Inputs.useBottom = uicheckbox(g, 'Text','使用自备底质参数', ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.editInputs()));
            app.Inputs.useBottom.Layout.Row = 5; app.Inputs.useBottom.Layout.Column = [1 2];
            app.number(g, 6, '纵波声速 / m/s', 'bottomSpeed', [eps Inf], @() app.editInputs());
            app.number(g, 7, '密度 / g/cm³', 'bottomDensity', [eps Inf], @() app.editInputs());
            app.number(g, 8, '衰减 / dB/波长', 'bottomAtten', [0 Inf], @() app.editInputs());
            app.heading(g, 9, '经验散射参数');
            app.number(g, 10, '海面系数 / dB', 'ReverberationSurfaceMuDb', [-Inf Inf], @() app.editInputs());
            app.number(g, 11, '海底系数 / dB', 'ReverberationBottomMuDb', [-Inf Inf], @() app.editInputs());
            app.number(g, 12, '海底粗糙度', 'ReverberationBottomRoughness', [0 Inf], @() app.editInputs());
            b = app.button(g, '预览声速与底质', @() app.previewEnvironment());
            b.Layout.Row = 13; b.Layout.Column = [1 2];
            app.EnvironmentLabel = uilabel(g, 'Text','', 'WordWrap','on', 'VerticalAlignment','top');
            app.EnvironmentLabel.Layout.Row = 14; app.EnvironmentLabel.Layout.Column = [1 2];
            app.SspAxes = uiaxes(g, 'FontSize',10);
            app.SspAxes.Layout.Row = 15; app.SspAxes.Layout.Column = [1 2];
        end

        function buildPrecision(app, parent)
            g = app.sidebarGrid(parent, [24 repmat(28,1,10) 110]);
            app.heading(g, 1, '径向与接收时段');
            app.dropdown(g, 2, '计算模式', 'computation_mode', ...
                {'快速预览 · 721 条','平衡计算 · 1441 条'}, {'quick','balanced'}, @() app.editInputs());
            app.Inputs.computation_mode.Tag='ReverberationMode';
            names = {'maximum_range_km','bearing_count','range_step_km', ...
                'PulseDurationS','duration_s','ReverberationTimeStepS','display_window_s'};
            titles = {'参考散射半径 / km','整圆方位数','径向步长上限 / km', ...
                '脉宽 / s','曲线总时长 / s','曲线时间步长 / s','地图单个时段 / s'};
            for k = 1:numel(names)
                app.number(g, k+2, titles{k}, names{k}, [eps Inf], @() app.editInputs());
            end
            app.number(g,10,'并行进程数上限','bearing_workers',[1 Inf],@() app.editExecution());
            app.Inputs.bearing_workers.Tag='BearingWorkers';
            app.Inputs.bearing_workers.RoundFractionalValues='on';
            app.Inputs.bearing_workers.Tooltip='1 为串行。多进程需 Parallel Computing Toolbox，共享临时文件预算。';
            app.number(g,11,'并行总预算 / MiB','parallel_budget_mib',[8 Inf],@() app.editExecution());
            app.Inputs.parallel_budget_mib.Tag='ParallelBudgetMiB';
            app.Inputs.parallel_budget_mib.Tooltip='所有并行方位共享的 Bellhop 临时文件预算。单进程默认最多 320 MiB。';
            note = uilabel(g, 'Text',['1 为串行，多进程建议从 2 开始。快速预览不补射。平衡计算保留补射，距离环二分，积分步长减半。两者均不做多轮收敛比较。' ...
                '等声速平底使用镜像解。散射半径会随总时长扩展。'], ...
                'WordWrap','on','UserData',struct('ThemeRole','muted'));
            note.Layout.Row = 12; note.Layout.Column = [1 2];
        end

        function buildPaths(app, parent)
            g = app.sidebarGrid(parent, [24 29 29 24 29 65]);
            app.heading(g, 1, '离线环境数据库');
            app.pathField(g, 2, 'GEBCO 文件', 'gebco_file', 'netcdf');
            app.pathField(g, 3, 'WOA / 底质根目录', 'database_root', 'folder');
            app.heading(g, 4, '传播程序');
            app.pathField(g, 5, 'Bellhop 程序', 'bellhop_executable', 'executable');
            note = uilabel(g, 'Text','斜底或变声速场景使用 Bellhop。数据库根目录内应包含 WOA 和 Sediment。', ...
                'WordWrap','on','UserData',struct('ThemeRole','muted'));
            note.Layout.Row = 6; note.Layout.Column = [1 2];
        end

        function buildPlots(app, parent)
            plots = app.grid(parent, {40,'1.75x',40,36,'1x',36}, {'1x'}, 'panel');
            plots.Padding = [7 5 7 5];
            bar = app.grid(plots, {'1x'}, {100,105,80,80,55,79,79,'1x'}, 'panel2');
            bar.Padding = [5 4 5 4];
            app.heading(bar, 1, '散射贡献地图', 1);
            app.LayerField = uidropdown(bar, 'Items',{'总混响贡献','海面贡献','海底贡献'}, ...
                'ItemsData',{'total','surface','bottom'}, 'Value','total', ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.setLayer(app.LayerField.Value)));
            barTitles = {'框选海域','点选声源','点查','缩放平移'};
            tools = {'box','source','inspect','navigate'};
            app.MapButtons = gobjects(1, numel(tools));
            for k = 1:numel(tools)
                app.MapButtons(k) = app.button(bar, barTitles{k}, @() app.selectTool(tools{k}));
            end
            app.button(bar, '还原视图', @() app.redrawMap(false));
            app.MapAxes = uiaxes(plots, 'FontSize',11, 'Tag','ReverbMap');
            % R2022a 的窗口 SizeChangedFcn 早于网格完成布局，此时坐标轴仍是旧尺寸。
            try
                addlistener(app.MapAxes,'MarkedClean',@(~,~) app.resizeMap());
            catch
                % 保留没有此图形事件的 MATLAB 版本的窗口回调。
                app.Figure.AutoResizeChildren='off';
                app.Figure.SizeChangedFcn=@(~,~) app.resizeMap();
            end
            app.ReadoutLabel = uilabel(plots, 'Text','', 'WordWrap','on', ...
                'UserData',struct('ThemeRole','ink2'));
            window = app.grid(plots, {'1x'}, {105,57,85,57,85,62,'1x'}, 'panel2');
            window.Padding = [5 4 5 4];
            app.heading(window, 1, '混响时间曲线', 1);
            uilabel(window, 'Text','起点 / s');
            startField = uieditfield(window, 'numeric', 'Limits',[0 Inf], 'Enable','off');
            uilabel(window, 'Text','终点 / s');
            endField = uieditfield(window, 'numeric', 'Limits',[0 Inf], 'Enable','off');
            app.WindowFields = [startField endField];
            startField.Tag='MapStartTime';
            endField.Tag='MapEndTime';
            set(app.WindowFields,'ValueChangedFcn',@(~,~) app.resetPlayback());
            app.WindowButton = app.button(window, '应用', @() app.selectWindow(app.WindowFields(1).Value, ...
                app.WindowFields(2).Value));
            uilabel(window, 'Text','拖选时窗，或单击查看一个时段', 'HorizontalAlignment','right', ...
                'UserData',struct('ThemeRole','muted'));
            app.CurveAxes = uiaxes(plots, 'FontSize',11, 'Tag','ReverbCurves');
            controls=app.grid(plots,{'1x'},{82,82,56,92,'1x'},'panel2');
            controls.Padding=[5 3 5 3];
            app.PlayButton=app.button(controls,'播放选段',@() app.togglePlayback());
            app.PlayButton.Tag='MapPlay';
            app.PlayButton.UserData=struct('ThemeRole','primary');
            app.PlayButton.Tooltip='逐帧播放起点至终点，播放中点击暂停';
            app.FullPlayButton=app.button(controls,'全程播放',@() app.play());
            app.FullPlayButton.Tag='MapPlayAll';
            app.StopButton=app.button(controls,'停止',@() app.stopPlayback());
            app.StopButton.Tag='MapStop';
            app.StopButton.Tooltip='停止并回到本段第一帧';
            app.FrameRate=uidropdown(controls,'Tag','MapFrameRate', ...
                'Items',{'1 帧/秒','2 帧/秒','5 帧/秒','10 帧/秒'}, ...
                'ItemsData',[1 2 5 10],'Value',5,'Tooltip','每帧对应一个已计算的地图时段', ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.changeFrameRate()));
            app.FrameLabel=uilabel(controls,'Text','','Tag','MapFrameLabel', ...
                'HorizontalAlignment','right','UserData',struct('ThemeRole','accent2'));
        end

        function syncInputs(app)
            s = app.Settings;
            app.syncBounds();
            keys = {'longitude','latitude','mode','tx_depth_m','rx_depth_m','woa_period', ...
                'ssp_file','maximum_range_km','bearing_count','range_step_km','duration_s', ...
                'display_window_s','bearing_workers','parallel_budget_mib','gebco_file','database_root','bellhop_executable'};
            for k = 1:numel(keys)
                app.Inputs.(keys{k}).Value = s.(keys{k});
            end
            keys = app.optionInputs();
            for k = 1:numel(keys)
                app.Inputs.(keys{k}).Value = s.options.(keys{k});
            end
            app.Inputs.computation_mode.Value = s.computation_mode;
            app.toggleComputationMode();
            bottom = s.bottom_override;
            app.Inputs.useBottom.Value = ~isempty(bottom);
            if isempty(bottom)
                bottom = [s.options.BottomSoundSpeedMps s.options.BottomDensityGcm3 ...
                    s.options.BottomAttenuationDbPerWavelength];
            end
            app.Inputs.bottomSpeed.Value = bottom(1);
            app.Inputs.bottomDensity.Value = bottom(2);
            app.Inputs.bottomAtten.Value = bottom(3);
            app.toggleBottomFields();
            app.LayerField.Value = app.Layer;
            app.updateDataLabel();
        end

        function syncBounds(app)
            keys = {'west','east','south','north'};
            for k = 1:numel(keys)
                app.Inputs.(keys{k}).Value = app.Settings.bounds_deg(k);
            end
        end

        function editExecution(app)
            % 调度与磁盘预算不改变已有功率结果，也不重载环境。
            app.Settings.bearing_workers=app.Inputs.bearing_workers.Value;
            app.Settings.parallel_budget_mib=app.Inputs.parallel_budget_mib.Value;
        end

        function editInputs(app)
            s = app.Settings;
            keys = {'tx_depth_m','rx_depth_m','woa_period','ssp_file','maximum_range_km', ...
                'bearing_count','bearing_workers','range_step_km','duration_s','display_window_s','gebco_file', ...
                'database_root','bellhop_executable'};
            for k = 1:numel(keys)
                s.(keys{k}) = app.Inputs.(keys{k}).Value;
            end
            keys = app.optionInputs();
            for k = 1:numel(keys)
                s.options.(keys{k}) = app.Inputs.(keys{k}).Value;
            end
            s.computation_mode = app.Inputs.computation_mode.Value;
            s.bottom_override = [];
            if app.Inputs.useBottom.Value
                s.bottom_override = [app.Inputs.bottomSpeed.Value app.Inputs.bottomDensity.Value ...
                    app.Inputs.bottomAtten.Value];
            end
            reload = ~strcmp(s.gebco_file, app.Settings.gebco_file);
            if reload
                try
                    [app.Bathy, depth] = mono_reverb_map_environment('map', s);
                catch err
                    app.Inputs.gebco_file.Value = app.Settings.gebco_file;
                    rethrow(err);
                end
                app.showDepth(depth);
            end
            app.Settings = s;
            app.toggleBottomFields();
            app.toggleComputationMode();
            app.settingsChanged();
        end

        function changeMode(app)
            selected = app.Inputs.mode.Value;
            if strcmp(selected, app.Settings.mode), return; end
            previous = app.Settings;
            s = mono_reverb_map_environment('defaults', selected);
            s.computation_mode = previous.computation_mode;
            s.bearing_workers = previous.bearing_workers;
            s.parallel_budget_mib = previous.parallel_budget_mib;
            paths = {'gebco_file','database_root','bellhop_executable'};
            for k = 1:numel(paths), s.(paths{k}) = previous.(paths{k}); end
            try
                [bathy, depth] = mono_reverb_map_environment('map', s);
            catch err
                app.Inputs.mode.Value = previous.mode;
                rethrow(err);
            end
            app.Settings = s;
            app.Bathy = bathy;
            app.syncInputs();
            app.showDepth(depth);
            app.settingsChanged();
            app.redrawMap(false);
            app.setStatus('已切换场景和默认参数');
        end

        function settingsChanged(app)
            app.resetPlayback();
            % 只判断会影响传播和功率计算的输入。
            app.Environment = [];
            app.Readout = [];
            if ~isempty(app.ResultSettings)
                ignored={'bounds_deg','bearing_workers','parallel_budget_mib'};
                app.Stale = ~isequaln(rmfield(app.Settings,ignored), rmfield(app.ResultSettings,ignored));
                if ~app.Stale
                    app.Environment = app.ResultEnvironment;
                end
            end
            app.redrawEnvironment();
            app.redrawResults(true);
        end

        function redrawResults(app, keepView)
            app.redrawMap(keepView);
            mono_reverb_map_plot('curves', app.CurveAxes, app.Result, app.WindowIndices, [], app.Theme);
            disableDefaultInteractivity(app.CurveAxes);
            if ~isempty(app.WindowIndices) && isempty(app.PlayRange)
                edges = app.Result.map_time_edges_s;
                app.WindowFields(1).Value = edges(app.WindowIndices(1));
                app.WindowFields(2).Value = edges(app.WindowIndices(2)+1);
            end
            if app.Stale
                app.ResultLabel.Text = '参数已修改，旧曲线待重算';
                app.ResultLabel.FontColor = app.Theme.brand_text;
            elseif ~isempty(app.Result)
                flags = {};
                if isfield(app.Result,'time_domain_complete') && ~all(app.Result.time_domain_complete)
                    flags{end+1} = '散射域部分覆盖';
                end
                quality = mono_reverb_map_quality(app.Result);
                flags{end+1} = quality.label;
                app.ResultLabel.Text = strjoin(flags,' · ');
                c = quality.csv;
                verified = isequal(c.spatial_checked,1) && isequal(c.spatial_converged,1) && ...
                    all([c.spatial_surface_time_converged,c.spatial_bottom_time_converged, ...
                    c.spatial_total_time_converged]==1) && ...
                    isfield(app.Result,'boundary_sampling_passed') && app.Result.boundary_sampling_passed && ...
                    isfield(app.Result,'time_domain_complete') && all(app.Result.time_domain_complete);
                app.ResultLabel.FontColor = app.Theme.brand_text;
                if verified, app.ResultLabel.FontColor = app.Theme.ok_text; end
            else
                app.ResultLabel.Text = '等待计算';
                app.ResultLabel.FontColor = app.Theme.muted;
            end
            app.refreshButtons();
        end

        function resizeMap(app)
            if isempty(app.Drag) && isgraphics(app.MapAxes) && ~isempty(app.Result)
                mono_reverb_map_plot('refresh',app.MapAxes);
            end
        end

        function redrawMap(app, keepView)
            oldView = [];
            if keepView && ~isempty(app.Bathy), oldView = app.viewport(); end
            result = app.Result;
            if app.Stale, result = []; end
            mono_reverb_map_plot('map', app.MapAxes, app.Bathy, app.Settings, result, ...
                app.WindowIndices, app.Layer, [], app.Theme, app.Scales, oldView);
            app.setMapInteractivity();
            if ~isempty(app.Readout)
                app.inspect(app.Readout.latitude, app.Readout.longitude);
            else
                app.updateReadout();
            end
        end

        function redrawEnvironment(app)
            ax = app.SspAxes;
            cla(ax);
            if isempty(app.Environment)
                app.EnvironmentLabel.Text = '预览声源处声速剖面与底质，确认后开始计算。';
                app.EnvironmentLabel.Tooltip = '';
            else
                e = app.Environment;
                b = e.bottom;
                app.EnvironmentLabel.Text = sprintf('%s\n%s\n%.1f m/s  ·  %.3g g/cm³  ·  %.3g dB/波长', ...
                    e.ssp_label, e.bottom_label, b.speed, b.rho, b.atten);
                app.EnvironmentLabel.Tooltip = [{e.data_sources.bathymetry}, ...
                    reshape(e.data_sources.ssp,1,[]), {e.data_sources.bottom, e.data_sources.bottom_parameters}];
                plot(ax, e.ssp_m_mps(:,2), e.ssp_m_mps(:,1), 'Color',app.Theme.accent_hi,'LineWidth',1.8);
            end
            ax.Color = app.Theme.plot_bg;
            ax.XColor = app.Theme.ink2; ax.YColor = app.Theme.ink2;
            ax.GridColor = app.Theme.grid_color;
            ax.YDir = 'reverse';
            grid(ax, 'on');
            xlabel(ax, '声速 / (m/s)'); ylabel(ax, '深度 / m');
            ax.XLabel.Color = app.Theme.ink2; ax.YLabel.Color = app.Theme.ink2;
        end

        function updateReadout(app)
            q = app.Readout;
            if isempty(q)
                app.ReadoutLabel.Text = '选择「点查」并点击地图，查看散射单元及其海面、海底贡献。';
                return;
            end
            place = sprintf('经度 %.5f°  纬度 %.5f°  ·  距声源 %.3f km', q.longitude, q.latitude, q.distance_km);
            switch q.status
                case 'cell'
                    app.ReadoutLabel.Text = sprintf(['%s  ·  方位 %.1f°  距离 %.9g–%.9g km  ·  光标水深 %.1f m / 单元代表水深 %.1f m\n' ...
                        '海面 %s  |  海底 %s  |  总量 %s'], place, q.cell_bearing_deg, ...
                        q.range_edges_km(1), q.range_edges_km(2), q.cursor_depth_m, q.cell_bottom_depth_m, ...
                        powerLabel(q.surface_db), powerLabel(q.bottom_db), powerLabel(q.total_db));
                case 'land'
                    app.ReadoutLabel.Text = sprintf('%s  ·  陆地', place);
                case 'missing'
                    app.ReadoutLabel.Text = sprintf('%s  ·  地形无数据', place);
                otherwise
                    app.ReadoutLabel.Text = sprintf('%s  ·  无当前计算单元', place);
            end
        end

        function showDepth(app, depth)
            if ~isfinite(depth)
                app.SourceDepthLabel.Text = '当地水深无数据';
            elseif depth <= 0
                app.SourceDepthLabel.Text = '声源位置为陆地';
            else
                app.SourceDepthLabel.Text = sprintf('当地水深 %.2f m', depth);
            end
        end

        function pointerDown(app)
            if app.Busy || ~strcmp(app.Figure.SelectionType, 'normal'), return; end
            [inside, point] = app.pointInAxes(app.MapAxes);
            if inside
                app.Drag = struct('tool',app.MapTool,'point',point,'pixel',app.Figure.CurrentPoint);
                return;
            end
            [inside, point] = app.pointInAxes(app.CurveAxes);
            if inside && ~isempty(app.Result)
                app.pausePlayback();
                app.Drag = struct('tool','time','point',point,'pixel',app.Figure.CurrentPoint);
            end
        end

        function pointerMove(app)
            if isempty(app.Drag), return; end
            if strcmp(app.Drag.tool, 'navigate')
                app.panMap(app.Drag.point);
                return;
            end
            if ~any(strcmp(app.Drag.tool, {'box','time'})), return; end
            app.clearDragGraphic();
            origin = app.Drag.point;
            if strcmp(app.Drag.tool, 'box')
                current = app.clampedPoint(app.MapAxes);
                xx = [origin(1) current(1) current(1) origin(1) origin(1)];
                yy = [origin(2) origin(2) current(2) current(2) origin(2)];
                ax = app.MapAxes;
            else
                current = app.clampedPoint(app.CurveAxes);
                xx = [origin(1) current(1) current(1) origin(1) origin(1)];
                limits = app.CurveAxes.YLim;
                yy = limits([1 1 2 2 1]);
                ax = app.CurveAxes;
            end
            app.DragGraphic = line(ax, xx, yy, 'Color',app.Theme.accent_hi, 'LineWidth',1.6, ...
                'LineStyle','--','HitTest','off','PickableParts','none', 'HandleVisibility','off');
        end

        function pointerUp(app)
            if isempty(app.Drag), return; end
            drag = app.Drag;
            app.Drag = [];
            app.clearDragGraphic();
            if strcmp(drag.tool, 'navigate')
                app.panMap(drag.point);
            elseif strcmp(drag.tool, 'time')
                point = app.clampedPoint(app.CurveAxes);
                app.selectWindow(drag.point(1), point(1));
            elseif strcmp(drag.tool, 'box')
                if all(abs(app.Figure.CurrentPoint-drag.pixel) >= 5)
                    point = app.clampedPoint(app.MapAxes);
                    lon = wrapLongitude(sort([drag.point(1) point(1)]));
                    lat = sort([drag.point(2) point(2)]);
                    app.setBounds([lon lat]);
                    app.selectTool('inspect');
                end
            else
                [inside, point] = app.pointInAxes(app.MapAxes);
                if ~inside, return; end
                if strcmp(drag.tool, 'source')
                    app.setSource(point(1), point(2));
                    app.selectTool('inspect');
                else
                    app.inspect(point(2), wrapLongitude(point(1)));
                end
            end
        end

        function [inside, point] = pointInAxes(app, ax)
            cp = ax.CurrentPoint;
            point = cp(1,1:2);
            p = app.Figure.CurrentPoint;
            a = getpixelposition(ax,true);
            inside = all(p >= a(1:2) & p <= a(1:2)+a(3:4)) && ...
                point(1) >= ax.XLim(1) && point(1) <= ax.XLim(2) && ...
                point(2) >= ax.YLim(1) && point(2) <= ax.YLim(2);
        end

        function panMap(app, origin)
            cp = app.MapAxes.CurrentPoint;
            shift = origin-cp(1,1:2);
            app.applyViewport(app.MapAxes, app.viewport()+shift([1 1 2 2]));
        end

        function scrollMap(app, event)
            if app.Busy || ~strcmp(app.MapTool, 'navigate'), return; end
            [inside, point] = app.pointInAxes(app.MapAxes);
            if ~inside, return; end
            anchor = point([1 1 2 2]);
            factor = 1.2^max(-10, min(10, event.VerticalScrollCount));
            limits = anchor+(app.viewport()-anchor)*factor;
            span = limits([2 4])-limits([1 3]);
            if all(span >= 1e-5 & span <= 180)
                app.applyViewport(app.MapAxes, limits);
            end
        end

        function point = clampedPoint(~, ax)
            cp = ax.CurrentPoint;
            point = max([ax.XLim(1) ax.YLim(1)], min([ax.XLim(2) ax.YLim(2)], cp(1,1:2)));
        end

        function clearDragGraphic(app)
            if isgraphics(app.DragGraphic), delete(app.DragGraphic); end
            app.DragGraphic = [];
        end

        function keyPress(app, event)
            if strcmp(event.Key, 'escape') && ~app.Busy
                app.pausePlayback();
                app.Drag = [];
                app.clearDragGraphic();
                mono_reverb_map_plot('refresh',app.MapAxes);
                app.selectTool('inspect');
            end
        end

        function selectTool(app, tool)
            app.MapTool = tool;
            app.setMapInteractivity();
            app.styleButtons();
            messages = struct('box','在地图上拖动选择显示海域', 'source','点击水域设置声源位置', ...
                'inspect','点击地图查看单元', 'navigate','滚轮缩放，拖动平移');
            app.setStatus(messages.(tool));
        end

        function setMapInteractivity(app)
            disableDefaultInteractivity(app.MapAxes);
            app.MapAxes.Interactions = [];
            app.MapAxes.Toolbar.Visible = 'off';
        end

        function limits = viewport(app)
            limits = [app.MapAxes.XLim app.MapAxes.YLim];
        end

        function applyViewport(app, ax, limits)
            ax.XLim = limits(1:2);
            ax.YLim = limits(3:4);
            % 拖动期间平移现有图像，松开鼠标后再对新视野取样。
            if isempty(app.Drag), mono_reverb_map_plot('refresh',ax); end
        end

        function progress(app, completed, count)
            app.ProgressLabel.Text = sprintf('方位 %d / %d', completed, count);
            if completed == count
                app.setStatus('方位计算完成，正在生成地图和曲线');
            else
                app.setStatus('正在计算逐方位混响');
            end
            drawnow;
            if app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
        end

        function pollWorkers(app,message)
            if ~isempty(message), app.setStatus(message); end
            drawnow;
            if app.CancelRequested, error('mono:AppCancelled','计算已取消。'); end
        end

        function cancel(app)
            app.CancelRequested = true;
            app.CancelButton.Enable = 'off';
            app.setStatus('正在停止本次计算并释放临时文件');
        end

        function closeApp(app)
            if app.Busy
                app.CloseRequested = true;
                app.cancel();
            else
                delete(app);
            end
        end

        function finishRun(app)
            app.Busy = false;
            app.RunButton.Enable = 'on';
            app.CancelButton.Enable = 'off';
            app.enableInputs(true);
            app.refreshButtons();
            if app.CloseRequested, delete(app); end
        end

        function refreshButtons(app)
            result = ~isempty(app.Result) && ~app.Busy;
            ready = result && ~app.Stale;
            set([app.SaveButton app.CsvButton app.PngButton], 'Enable',toggle(ready));
            set(app.WindowFields, 'Enable',toggle(result));
            app.WindowButton.Enable = toggle(result);
            set([app.PlayButton app.FullPlayButton],'Enable',toggle(ready));
            app.FrameRate.Enable=toggle(ready);
            app.StopButton.Enable=toggle(ready && ~isempty(app.PlayRange));
        end

        function enableInputs(app, on)
            names = fieldnames(app.Inputs);
            for k = 1:numel(names), app.Inputs.(names{k}).Enable = toggle(on); end
            app.LayerField.Enable = toggle(on);
            if on, app.toggleBottomFields(); app.toggleComputationMode(); end
        end

        function toggleComputationMode(app)
            analytic = strcmp(app.Settings.mode,'flat') && strlength(string(app.Settings.ssp_file))==0;
            app.Inputs.computation_mode.Enable = toggle(~analytic);
        end

        function requireCurrentResult(app)
            assert(~isempty(app.Result) && ~app.Stale && ~app.Busy, '请先完成当前参数的混响计算。');
        end

        function openDialog(app)
            app.pausePlayback();
            [file, folder] = mapFileDialog('uigetfile','*.mat','打开混响结果');
            if ischar(file), app.openResult(fullfile(folder,file)); end
        end

        function exportDialog(app, kind)
            app.requireCurrentResult();
            app.pausePlayback();
            app.setStatus(['请选择 ' kind ' 保存位置']);
            drawnow nocallbacks;
            [file, folder] = mapFileDialog('uiputfile',['*.' lower(kind)], ['导出 ' kind], ['reverberation.' lower(kind)]);
            if ~ischar(file)
                app.setStatus(['已取消保存 ' kind]);
                return;
            end
            filename = fullfile(folder,file);
            app.setStatus(['正在保存 ' kind ' · ' filename]);
            drawnow nocallbacks;
            switch kind
                case 'MAT', app.saveResult(filename);
                case 'CSV', app.exportCurves(filename);
                case 'PNG', app.exportFigure(filename);
            end
            app.setStatus(['已保存 ' kind ' · ' filename]);
        end

        function updateDataLabel(app)
            if strcmp(app.Settings.mode, 'flat')
                app.DataLabel.Text = '地形：平底演示';
            else
                app.DataLabel.Text = '地形：GEBCO';
            end
        end

        function switchTab(app, k)
            app.SidePanels(app.SidebarTab).Visible = 'off';
            app.SidebarTab = k;
            app.SidePanels(k).Visible = 'on';
            app.styleButtons();
        end

        function setTheme(app, mode)
            app.ThemeMode = mode;
            app.updateTheme();
        end

        function updateTheme(app)
            app.styleButtons();
            app.Theme = mono_reverb_map_theme(app.ThemeMode, app.Figure);
            app.redrawEnvironment();
            app.redrawResults(~isempty(app.Bathy));
        end

        function styleButtons(app)
            activation(app.SideButtons, app.SidebarTab);
            activation(app.ThemeButtons, 1+strcmp(app.ThemeMode,'light'));
            activation(app.MapButtons, find(strcmp(app.MapTool, {'box','source','inspect','navigate'})));
            mono_reverb_map_theme(app.ThemeMode, app.Figure);
            if app.Stale, app.ResultLabel.FontColor = app.Theme.brand_text; end
        end

        function toggleBottomFields(app)
            enable = toggle(app.Inputs.useBottom.Value);
            app.Inputs.bottomSpeed.Enable = enable;
            app.Inputs.bottomDensity.Enable = enable;
            app.Inputs.bottomAtten.Enable = enable;
        end

        function guard(app, work)
            if app.Busy, return; end
            try
                work();
            catch err
                if isgraphics(app.Figure)
                    app.setStatus(err.message);
                    if strcmp(app.Figure.Visible, 'on')
                        uialert(app.Figure, err.message, '海域混响地图');
                    else
                        rethrow(err);
                    end
                end
            end
        end

        function setStatus(app, message)
            app.StatusLabel.Text = message;
            app.StatusLabel.Tooltip = message;
        end

        function g = sidebarGrid(app, parent, rows)
            g = app.grid(parent, [num2cell(rows) {'1x'}], {132,'1x'}, 'panel');
            g.Scrollable = 'on';
            g.RowSpacing = 4;
        end

        function g = grid(~, parent, rows, columns, role)
            g = uigridlayout(parent, [numel(rows) numel(columns)], 'RowHeight',rows, ...
                'ColumnWidth',columns,'Padding',[8 6 8 6],'RowSpacing',5,'ColumnSpacing',6, ...
                'UserData',struct('ThemeRole',role));
        end

        function heading(~, parent, row, titleText, columns)
            if nargin < 5, columns = [1 2]; end
            label = uilabel(parent, 'Text',titleText,'FontWeight','bold', ...
                'UserData',struct('ThemeRole','accent2'));
            label.Layout.Row = row;
            label.Layout.Column = columns;
        end

        function label = labelFor(~, g, row, titleText)
            label = uilabel(g, 'Text',titleText);
            label.Layout.Row = row; label.Layout.Column = 1;
        end

        function number(app, g, row, titleText, key, limits, callback)
            app.labelFor(g, row, titleText);
            field = uieditfield(g, 'numeric', 'Limits',limits, 'Value',max(0, limits(1)));
            field.Layout.Row = row; field.Layout.Column = 2;
            if any(strcmp(key, {'west','east','south','north','longitude','latitude'}))
                field.ValueDisplayFormat = '%.5f';
            end
            if ~isempty(callback), field.ValueChangedFcn = @(~,~) app.guard(callback); end
            app.Inputs.(key) = field;
        end

        function dropdown(app, g, row, titleText, key, items, data, callback)
            app.labelFor(g, row, titleText);
            if all(cellfun(@isnumeric,data)), data = cell2mat(data); end
            f = uidropdown(g, 'Items',items,'ItemsData',data, 'ValueChangedFcn',@(~,~) app.guard(callback));
            f.Layout.Row = row; f.Layout.Column = 2;
            app.Inputs.(key) = f;
        end

        function pathField(app, g, row, titleText, key, kind)
            app.labelFor(g, row, titleText);
            child = app.grid(g, {'1x'}, {'1x',36}, 'panel');
            child.Layout.Row = row; child.Layout.Column = 2; child.Padding = [0 0 0 0];
            child.ColumnSpacing = 3;
            app.Inputs.(key) = uieditfield(child, 'text', 'ValueChangedFcn',@(~,~) app.guard(@() app.editInputs()));
            b = app.button(child, '…', @() app.browsePath(key, kind));
            b.Tooltip = ['选择' titleText];
        end

        function browsePath(app, key, kind)
            switch kind
                case 'folder'
                    selection = mapFileDialog('uigetdir',app.Inputs.(key).Value);
                case 'profile'
                    [file, folder] = mapFileDialog('uigetfile',{'*.txt;*.csv;*.dat','两列无表头的声速剖面'}, '选择自备剖面');
                    selection = fileSelection(file, folder);
                case 'netcdf'
                    [file, folder] = mapFileDialog('uigetfile','*.nc', '选择离线地形文件');
                    selection = fileSelection(file, folder);
                otherwise
                    [file, folder] = mapFileDialog('uigetfile',{'*.exe;*','Bellhop 可执行文件'}, '选择 Bellhop');
                    selection = fileSelection(file, folder);
            end
            if ~ischar(selection), return; end
            app.Inputs.(key).Value = selection;
            app.editInputs();
        end

        function b = button(app, parent, text, callback)
            b = uibutton(parent, 'Text',text, 'ButtonPushedFcn',@(~,~) app.guard(callback));
        end

        function keys = optionInputs(~)
            keys = {'CenterFrequencyHz','PulseDurationS','ReverberationTimeStepS', ...
                'ReverberationSurfaceMuDb','ReverberationBottomMuDb','ReverberationBottomRoughness'};
        end
    end
end

function indices=windowIndices(edges,startTime,endTime)
    % 播放与静态时窗使用相同的左右边界规则，末帧可以短于标称步长。
    validateattributes([startTime endTime],{'numeric'},{'real','finite','numel',2});
    times=sort(max(edges(1),min(edges(end),[startTime endTime])));
    tol=32*eps(max(1,edges(end)));
    first=find(edges(1:end-1)<=times(1)+tol,1,'last');
    last=first;
    if times(2)-times(1)>tol
        last=max(first,find(edges(1:end-1)<times(2)-tol,1,'last'));
    end
    indices=[first last];
end

function varargout = mapFileDialog(name,varargin)
    % 其他工程的测试替身可能遮蔽系统对话框，直接返回“取消”。
    % 只在有冲突时临时调整优先级，取消、报错和成功返回都恢复用户路径。
    if ~isdeployed
        toolbox = fullfile(matlabroot,'toolbox','matlab','uitools');
        if ~strcmpi(fileparts(which(name)),toolbox)
            oldPath = path;
            restore = onCleanup(@()path(oldPath));
            addpath(toolbox,'-begin');
            assert(strcmpi(fileparts(which(name)),toolbox), ...
                'mono:DialogShadowed','系统文件选择框 %s 仍被 %s 遮蔽，请检查当前目录。',name,which(name));
        end
    end
    [varargout{1:nargout}] = feval(name,varargin{:});
end

function removePartialSnapshot(filename)
    if isfile(filename), delete(filename); end
end

function selection = fileSelection(file, folder)
    selection = file;
    if ischar(file), selection = fullfile(folder,file); end
end

function longitude = wrapLongitude(longitude)
    outside = longitude < -180 | longitude > 180;
    longitude(outside) = mod(longitude(outside)+180,360)-180;
end

function state = toggle(on)
    state = 'off';
    if on, state = 'on'; end
end

function label = powerLabel(db)
    if isinf(db) && db < 0
        label = '零贡献';
    else
        label = sprintf('%.2f dB', db);
    end
end

function activation(buttons, index)
    for k = 1:numel(buttons), buttons(k).UserData = struct('ThemeRole','ink'); end
    buttons(index).UserData = struct('ThemeRole','active');
end
