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
        MainTab = 1
        DirectionAngles = [0 90 180 270]
        DirectionNorm = 'profile'
        CustomDirections = []
    end

    properties (Access = private)
        Bathy = []
        ViewBathy = []
        ResultSettings = []
        ResultEnvironment = []
        Inputs = struct()
        BathyAxes
        MapAxes
        CurveAxes
        SspAxes
        EnvParamLabels = struct()
        EnvStatusLabel
        StatusLabel
        DataLabel
        ProgressTrack
        ProgressFill
        ProgressLabel
        ProgressFraction = 0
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
        ScrollTimer = []
        ResizeListeners = event.listener.empty
        LayerField
        RunButton
        CancelButton
        SaveButton
        CsvButton
        PngButton
        SideButtons
        SidePanels
        MainTabButtons
        MainTabPanels
        MapButtons
        ThemeButtons
        DirectionAxes
        DirectionAngleFields
        DirectionStatusLabels
        DirectionNormField
        DirectionSyncYCheck
        DirectionResetButton
        DirectionCalcButton
        MapTool = 'inspect'
        SidebarTab = 1
        ThemeMode = 'dark'
        Theme
        Busy = false
        CancelRequested = false
        CloseRequested = false
        Constructed = false
        IsDeleting = false
        InResize = false
        InScroll = false
        Drag = []
        DragGraphic = []
    end

    methods
        function app = MonoReverbMapApp(settings, visible)
            if nargin < 1, settings = mono_reverb_map_environment('defaults'); end
            if nargin < 2, visible = 'on'; end
            if ~isfield(settings,'computation_mode'), settings.computation_mode = 'quick'; end
            if ~isfield(settings,'bearing_workers'), settings.bearing_workers = 1; end
            if ~isfield(settings,'parallel_budget_mib'), settings.parallel_budget_mib = 512; end
            if ~isfield(settings,'source_level_db') || ~isfinite(settings.source_level_db)
                settings.source_level_db = 200;
            end
            cleanup = onCleanup(@() app.cleanupUnconstructed());
            app.Settings = settings;
            app.Theme = mono_reverb_map_theme(app.ThemeMode);
            app.build();
            app.syncInputs();
            app.updateTheme();
            if strcmp(visible, 'on')
                app.Figure.Visible = 'on';
                app.guard(@() app.initializeScene(settings.bounds_deg));
            else
                app.initializeScene(settings.bounds_deg);
            end
            app.Constructed = true;
        end

        function delete(app)
            wasDeleting = app.IsDeleting;
            app.IsDeleting = true;
            app.CancelRequested = true;
            app.releaseTimer();
            app.releaseScrollTimer();
            app.releaseResizeListeners();
            if ~wasDeleting && isgraphics(app.Figure)
                app.Figure.DeleteFcn = '';
                delete(app.Figure);
            end
        end

        function setBounds(app, bounds)
            % 视图范围与径向计算范围独立。已选时窗保持不变。
            if ~app.isAlive(), return; end
            app.pausePlayback();
            app.clearDrag();
            app.releaseScrollTimer();
            settings = app.Settings;
            settings.bounds_deg = bounds;
            [bathy, depth] = mono_reverb_map_environment('map', settings);
            if ~app.isAlive(), return; end
            app.Settings = settings;
            app.Bathy = bathy;
            app.ViewBathy = [];
            app.syncBounds();
            app.redrawMap(false);
            app.showDepth(depth);
            app.setStatus('海域底图已更新');
        end

        function setSource(app, longitude, latitude)
            if ~app.isAlive(), return; end
            settings = app.Settings;
            settings.longitude = wrapLongitude(longitude);
            settings.latitude = latitude;
            depth = mono_reverb_map_environment('depth', settings);
            if ~app.isAlive(), return; end
            assert(isfinite(depth) && depth > 0, '声源须放在有有效水深的水域。');
            app.Settings = settings;
            if isgraphics(app.Inputs.longitude), app.Inputs.longitude.Value = settings.longitude; end
            if isgraphics(app.Inputs.latitude), app.Inputs.latitude.Value = settings.latitude; end
            app.showDepth(depth);

            synced = false;
            if isgraphics(app.MapAxes) && ~isempty(app.Bathy)
                view = app.viewport();
                lonView = wrapForView(settings.longitude, view);
                outside = lonView < view(1) || lonView > view(2) || ...
                    settings.latitude < view(3) || settings.latitude > view(4);
                if outside
                    bounds50 = mono_reverb_map_environment('radius_bounds', ...
                        settings.longitude, settings.latitude, 50);
                    app.setBounds(bounds50);
                    synced = true;
                end
            end

            app.settingsChanged();
            if synced
                app.setStatus('声源超出当前视野，海域已自动同步至声源周围 50 km');
            else
                app.setStatus('声源位置已更新');
            end
        end

        function setSourceLevel(app, sl)
            if ~app.isAlive(), return; end
            validateattributes(sl, {'numeric'}, {'real', 'finite', 'scalar', '>=', -100, '<=', 350});
            app.pausePlayback();
            sl = double(sl);
            app.Settings.source_level_db = sl;
            if ~isempty(app.ResultSettings)
                app.ResultSettings.source_level_db = sl;
            end
            if isfield(app.Inputs, 'source_level_db') && isgraphics(app.Inputs.source_level_db)
                app.Inputs.source_level_db.Value = sl;
            end
            app.redrawResults(true);
            app.setStatus(sprintf('声源级已更新为 %.4g dB（已实时刷新）', sl));
        end

        function setMainTab(app, k)
            if ~app.isAlive(), return; end
            if ischar(k) || isstring(k)
                key = validatestring(char(k), {'map','directions'});
                k = 1 + strcmp(key, 'directions');
            else
                validateattributes(k, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', numel(app.MainTabPanels)});
                k = double(k);
            end
            app.clearDrag();
            if k == 2
                app.pausePlayback();
                app.releaseScrollTimer();
            end
            app.MainTabPanels(app.MainTab).Visible = 'off';
            app.MainTab = k;
            app.MainTabPanels(k).Visible = 'on';
            app.styleButtons();
            if k == 2
                app.redrawDirections();
            end
        end

        function setDirectionAngles(app, angles)
            if ~app.isAlive(), return; end
            validateattributes(angles, {'numeric'}, {'real', 'finite', 'vector', 'numel', 4});
            angles = normalizeAngle(angles(:).');
            app.DirectionAngles = angles;
            for k = 1:4
                if isgraphics(app.DirectionAngleFields(k))
                    app.DirectionAngleFields(k).Value = angles(k);
                end
            end
            app.redrawDirections();
        end

        function setDirectionNorm(app, mode)
            if ~app.isAlive(), return; end
            mode = validatestring(mode, {'profile', 'sector'});
            app.DirectionNorm = mode;
            if isgraphics(app.DirectionNormField)
                app.DirectionNormField.Value = mode;
            end
            app.redrawDirections();
        end

        function env = previewEnvironment(app)
            if ~app.isAlive()
                env = [];
                return;
            end
            env = mono_reverb_map_environment('preview', app.Settings);
            if ~app.isAlive(), return; end
            app.Environment = env;
            app.showDepth(env.source_depth_m);
            app.redrawEnvironment();
            app.setStatus('声速剖面与底质参数已刷新');
        end

        function run(app, outputRoot)
            if ~app.isAlive() || app.Busy, return; end
            app.resetPlayback();
            app.clearDrag();
            app.releaseScrollTimer();
            if app.Inputs.longitude.Value ~= app.Settings.longitude || app.Inputs.latitude.Value ~= app.Settings.latitude
                app.setSource(app.Inputs.longitude.Value, app.Inputs.latitude.Value);
            end
            if ~app.isAlive(), return; end
            app.Busy = true;
            app.CancelRequested = false;
            if isgraphics(app.RunButton), app.RunButton.Enable = 'off'; end
            if isgraphics(app.CancelButton), app.CancelButton.Enable = 'on'; end
            app.enableInputs(false);
            app.refreshButtons();
            finished = onCleanup(@() app.finishRun());
            app.setStatus('正在读取计算半径内的地形与环境');
            app.setProgress(0.02, sprintf('2%% · 方位 0/%d', app.Settings.bearing_count));
            drawnow;
            try
                if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                settings = app.Settings;
                env = app.previewEnvironment();
                if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                app.setProgress(0.05, sprintf('5%% · 方位 0/%d', settings.bearing_count));
                drawnow;
                if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                [cfg, env] = mono_reverb_map_environment('prepare', settings, env, ...
                    @(message) app.pollWorkers(message));
                if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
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
                runDir = tempname(outputRoot);
                cleanRunDir = onCleanup(@() removeEmptyDir(runDir));
                result = fun_computation_RL_Main(cfg, runDir, ...
                    @(completed, count) app.progress(completed, count), ...
                    @(message) app.pollWorkers(message));
                if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
            catch err
                if strcmp(err.identifier, 'mono:AppCancelled') || ~app.isAlive()
                    if app.isAlive()
                        app.setProgress(0, '已取消');
                        app.setStatus('本次计算已取消');
                    end
                    return;
                end
                app.setProgress(0, '计算失败');
                rethrow(err);
            end
            clear cleanRunDir restoreDirectory restorePath;
            if ~app.isAlive(), return; end
            env.radial_extent_km = result.radial_extent_km;
            env.radial_extent_reference = 'core_scattering_extent';
            env.radial_status = result.domain_status_by_bearing;
            app.Environment = env;
            app.Result = result;
            app.ResultSettings = settings;
            app.ResultEnvironment = env;
            app.CustomDirections = [];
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
            app.redrawEnvironment();
            app.redrawResults(true);
            app.setProgress(1, sprintf('100%% · 方位 %d/%d', numel(result.azimuth_deg), numel(result.azimuth_deg)));
            quality = mono_reverb_map_quality(result);
            app.setStatus(sprintf('计算完成 · %d 个进程  |  %s', result.execution.workers, quality.label));
        end

        function computeCustomDirections(app, outputRoot)
            if ~app.isAlive() || app.Busy, return; end
            app.requireCurrentResult();
            app.pausePlayback();
            app.clearDrag();
            app.releaseScrollTimer();
            missing = [];
            for k = 1:numel(app.DirectionAngles)
                theta = normalizeAngle(app.DirectionAngles(k));
                if app.hasExactDirection(theta), continue; end
                if isempty(missing) || all(angularDiffDeg(missing, theta) > 1e-6)
                    missing(end+1) = theta; %#ok<AGROW>
                end
            end
            if isempty(missing)
                app.redrawDirections();
                app.setStatus('当前 4 个方向均已有精确计算结果');
                return;
            end
            app.Busy = true;
            app.CancelRequested = false;
            if isgraphics(app.RunButton), app.RunButton.Enable = 'off'; end
            if isgraphics(app.CancelButton), app.CancelButton.Enable = 'on'; end
            app.enableInputs(false);
            app.refreshButtons();
            finished = onCleanup(@() app.finishRun());

            nCustom = numel(missing);
            app.setStatus(sprintf('正在精确计算 %d 个自定义方向', nCustom));
            app.setProgress(0.05, sprintf('5%% · 方向 0/%d', nCustom));
            drawnow;
            try
                if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                baseCfg = app.Result.params;
                radius = baseCfg.maximum_range_km;
                if isfield(baseCfg, 'options') && isfield(baseCfg.options, 'ReverberationExtendScatteringDomain') && ...
                        baseCfg.options.ReverberationExtendScatteringDomain
                    radius = max(radius, max(baseCfg.ssp_m_mps(:,2)) * baseCfg.duration_s / 2000);
                end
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

                for k = 1:nCustom
                    if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                    angle = normalizeAngle(missing(k));
                    app.setStatus(sprintf('正在精确计算方位 %.4g° (%d/%d)', angle, k, nCustom));
                    fracStart = 0.05 + 0.95 * ((k - 1) / nCustom);
                    app.setProgress(fracStart, sprintf('%d%% · 方向 %d/%d', round(100*fracStart), k - 1, nCustom));
                    drawnow;
                    if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end

                    cfg = baseCfg;
                    if isfield(cfg, 'map_window_s'), cfg = rmfield(cfg, 'map_window_s'); end
                    cfg.azimuth_deg = angle;
                    cfg.bearing_workers = 1;
                    if strcmp(app.ResultSettings.mode, 'flat')
                        cfg.terrain_km_m = [0 app.ResultEnvironment.source_depth_m; ...
                            radius app.ResultEnvironment.source_depth_m];
                    else
                        [terrain, ~, ~] = mono_reverb_map_environment('terrain', ...
                            app.ResultSettings, angle, radius, @(msg) app.pollWorkers(msg));
                        if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                        cfg.terrain_km_m = terrain;
                    end
                    runDir = tempname(outputRoot);
                    cleanRunDir = onCleanup(@() removeEmptyDir(runDir));
                    singleRes = fun_computation_RL_Main(cfg, runDir, ...
                        @(~,~) app.checkCancelled(), @(msg) app.pollWorkers(msg));
                    clear cleanRunDir;
                    if ~app.isAlive() || app.CancelRequested, error('mono:AppCancelled', '计算已取消。'); end
                    entry = struct('angle_deg', angle, ...
                        'surface_relative_db', singleRes.surface_relative_db_by_bearing(1,:), ...
                        'bottom_relative_db', singleRes.bottom_relative_db_by_bearing(1,:), ...
                        'total_relative_db', singleRes.total_relative_db);
                    if isempty(app.CustomDirections)
                        app.CustomDirections = entry;
                    else
                        app.CustomDirections(end+1) = entry;
                    end
                    fracDone = 0.05 + 0.95 * (k / nCustom);
                    app.setProgress(fracDone, sprintf('%d%% · 方向 %d/%d', round(100*fracDone), k, nCustom));
                    drawnow;
                end
            catch err
                if strcmp(err.identifier, 'mono:AppCancelled') || ~app.isAlive()
                    if app.isAlive()
                        app.redrawDirections();
                        app.setProgress(0, '已取消');
                        app.setStatus('方向精确重算已取消');
                    end
                    return;
                end
                app.setProgress(0, '重算失败');
                rethrow(err);
            end
            clear restoreDirectory restorePath;
            if ~app.isAlive(), return; end
            app.redrawDirections();
            app.setProgress(1, sprintf('100%% · 方位 %d/%d', ...
                numel(app.Result.azimuth_deg), numel(app.Result.azimuth_deg)));
            app.setStatus(sprintf('已完成 %d 个自定义方向的精确计算', nCustom));
        end

        function selectWindow(app, startTime, endTime)
            if ~app.isAlive() || isempty(app.Result), return; end
            app.resetPlayback();
            app.WindowIndices = windowIndices(app.Result.map_time_edges_s, startTime, endTime);
            app.redrawResults(true);
        end

        function play(app, startTime, endTime)
            % 无参数播放全程。范围只用于选帧，WindowIndices 始终对应当前显示帧。
            if ~app.isAlive(), return; end
            app.requireCurrentResult();
            edges = app.Result.map_time_edges_s;
            if nargin == 1, startTime = edges(1); endTime = edges(end); end
            range = windowIndices(edges, startTime, endTime);
            app.resetPlayback();
            app.PlayRange = range;
            app.WindowFields(1).Value = edges(range(1));
            app.WindowFields(2).Value = edges(range(2)+1);
            app.showFrame(range(1));
            if range(1) < range(2)
                app.startClock();
            else
                app.setStatus('所选范围仅含一帧，可扩大时窗或选择全程播放');
            end
        end

        function pausePlayback(app)
            if ~isvalid(app) || isempty(app.PlayTimer), return; end
            app.releaseTimer();
            if app.isAlive() && isgraphics(app.PlayButton)
                app.PlayButton.Text = '继续';
            end
            app.setStatus('已暂停播放');
        end

        function stopPlayback(app)
            if ~app.isAlive() || isempty(app.PlayRange), return; end
            app.releaseTimer();
            app.showFrame(app.PlayRange(1));
            app.resetPlayback();
            app.setStatus('已回到播放起点');
        end

        function setLayer(app, layer)
            if ~app.isAlive(), return; end
            app.pausePlayback();
            app.Layer = validatestring(layer, {'total','surface','bottom'});
            if isgraphics(app.LayerField), app.LayerField.Value = app.Layer; end
            app.redrawMap(true);
        end

        function info = inspect(app, latitude, longitude)
            if ~app.isAlive()
                info = [];
                return;
            end
            result = app.Result;
            settings = app.ResultSettings;
            if isempty(result) || app.Stale
                result = [];
                settings = app.Settings;
            end
            info = mono_reverb_map_plot('lookup', result, settings, ...
                app.WindowIndices, latitude, longitude, app.activeBathy());
            app.Readout = info;
            app.updateReadout();
            app.syncInspectMarkers();
        end

        function saveResult(app, filename)
            if ~app.isAlive(), return; end
            app.requireCurrentResult();
            app.doSaveResult(filename);
        end

        function openResult(app, filename)
            if ~app.isAlive(), return; end
            app.pausePlayback();
            app.clearDrag();
            app.releaseScrollTimer();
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
            % 旧结果保持原有验收信息，默认值只用于下一次重算或实时声源级显示。
            if ~isfield(s.settings,'computation_mode'), s.settings.computation_mode = 'quick'; end
            if ~isfield(s.settings,'bearing_workers'), s.settings.bearing_workers = 1; end
            if ~isfield(s.settings,'parallel_budget_mib'), s.settings.parallel_budget_mib = 512; end
            if ~isfield(s.settings,'source_level_db') || ~isfinite(s.settings.source_level_db)
                s.settings.source_level_db = 200;
            end
            app.Settings = s.settings;
            app.ResultSettings = s.settings;
            app.Environment = s.environment;
            app.ResultEnvironment = s.environment;
            app.Bathy = s.bathy;
            app.ViewBathy = [];
            if isfield(s, 'custom_directions')
                app.CustomDirections = s.custom_directions;
            else
                app.CustomDirections = [];
            end
            previousPath = path;
            restorePath = onCleanup(@() path(previousPath));
            addpath(fullfile(fileparts(mfilename('fullpath')), 'Mono_Rev_code_physical'), '-begin');
            app.Result = reverberation_map_areas(s.result);
            clear restorePath
            app.Scales = s.scales;
            app.WindowIndices = s.window_indices;
            app.Readout = s.readout;
            app.Stale = false;
            app.syncInputs();
            if ~isempty(app.Environment), app.showDepth(app.Environment.source_depth_m); end
            app.updateTheme(s.viewport);
            app.setProgress(1, sprintf('100%% · 方位 %d/%d', ...
                numel(app.Result.azimuth_deg), numel(app.Result.azimuth_deg)));
            quality = mono_reverb_map_quality(app.Result);
            app.setStatus(['已打开保存的混响结果  |  ' quality.label]);
        end

        function exportCurves(app, filename)
            if ~app.isAlive(), return; end
            app.requireCurrentResult();
            app.doExportCurves(filename);
        end

        function exportFigure(app, filename)
            if ~app.isAlive(), return; end
            app.requireCurrentResult();
            app.doExportFigure(filename);
        end
    end

    methods (Access = private)
        function tf = isAlive(app)
            tf = isvalid(app) && ~app.IsDeleting && isgraphics(app.Figure);
        end

        function cleanupUnconstructed(app)
            if isvalid(app) && ~app.Constructed
                app.IsDeleting = true;
                app.CancelRequested = true;
                app.releaseTimer();
                app.releaseScrollTimer();
                app.releaseResizeListeners();
                if isgraphics(app.Figure)
                    app.Figure.DeleteFcn = '';
                    delete(app.Figure);
                end
                delete(app);
            end
        end

        function onFigureDeleted(app)
            if ~isvalid(app) || app.IsDeleting, return; end
            app.IsDeleting = true;
            app.CancelRequested = true;
            app.releaseTimer();
            app.releaseScrollTimer();
            app.releaseResizeListeners();
            delete(app);
        end

        function doSaveResult(app, filename)
            app.pausePlayback();
            bathy = app.activeBathy();
            if isempty(bathy), bathy = app.Bathy; end
            snapshot = struct('version', 1, 'settings', app.Settings, ...
                'environment', app.ResultEnvironment, 'result', app.Result, 'bathy', bathy, ...
                'scales', app.Scales, 'window_indices', app.WindowIndices, ...
                'layer', app.Layer, 'theme', app.ThemeMode, 'readout', app.Readout, ...
                'viewport', app.viewport(), 'custom_directions', app.CustomDirections);
            % 普通快照用 v7，避免 v7.3 为大量小结构体字段逐一创建 HDF5 对象。
            % 大快照仍保留 v7.3。先在目标目录写完并检查，再替换目标文件。
            filename = char(filename);
            [folder, stem, ext] = fileparts(filename);
            if isempty(folder), folder = pwd; end
            if isempty(ext), ext = '.mat'; end
            target = fullfile(folder, [stem ext]);
            assert(isfolder(folder) && ~isfolder(target), '请选择有效的 MAT 文件路径。');
            partial = [tempname(folder) '.mat'];
            cleanup = onCleanup(@() removePartialSnapshot(partial));
            info = whos('snapshot');
            if info.bytes < 1024^3
                save(partial, 'snapshot', '-v7');
            else
                save(partial, 'snapshot', '-v7.3');
            end
            assert(~isempty(whos('-file', partial, 'snapshot')), 'MAT 文件中未写入完整快照。');
            [ok, msg] = movefile(partial, target);
            assert(ok, '无法保存 MAT 文件。%s', msg);
        end

        function doExportCurves(app, filename)
            app.pausePlayback();
            r = app.Result;
            sl = app.currentSourceLevel();
            curves = table(r.time_s(:), r.surface_relative_db(:), r.bottom_relative_db(:), ...
                r.total_relative_db(:), 'VariableNames', {'time_s','surface_relative_db', ...
                'bottom_relative_db','total_relative_db'});
            curves.source_level_db = repmat(sl, height(curves), 1);
            curves.surface_rl_db = r.surface_relative_db(:) + sl;
            curves.bottom_rl_db = r.bottom_relative_db(:) + sl;
            curves.total_rl_db = r.total_relative_db(:) + sl;
            if isfield(r,'time_domain_complete')
                curves.time_domain_complete = r.time_domain_complete(:);
            end
            if isfield(r,'boundary_sampling_passed')
                curves.boundary_sampling_passed = repmat(r.boundary_sampling_passed, height(curves), 1);
            end
            quality = mono_reverb_map_quality(r);
            names = fieldnames(quality.csv);
            for k = 1:numel(names)
                curves.(names{k}) = repmat(quality.csv.(names{k}), height(curves), 1);
            end
            writetable(curves, filename);
        end

        function doExportFigure(app, filename)
            app.pausePlayback();
            if app.MainTab == 2
                fig = figure('Visible','off', 'Color',app.Theme.bg, 'Position',[100 100 1320 880]);
                closeExport = onCleanup(@() deleteFigureIfValid(fig));
                tiles = tiledlayout(fig, 2, 2, 'TileSpacing','compact', 'Padding','compact');
                [dirList, yLimits] = app.buildDirectionCurveData();
                for k = 1:4
                    ax = nexttile(tiles, k);
                    ax.FontSize = 12;
                    mono_reverb_map_plot('direction_curves', ax, app.Result, dirList{k}, ...
                        app.WindowIndices, [], app.Theme, yLimits);
                end
                drawnow nocallbacks
                exportgraphics(tiles, filename, 'Resolution',180, 'BackgroundColor',app.Theme.bg);
                return;
            end
            fig = figure('Visible','off', 'Color',app.Theme.bg, 'Position',[100 100 1560 920]);
            closeExport = onCleanup(@() deleteFigureIfValid(fig));
            tiles = tiledlayout(fig, 3, 5, 'TileSpacing','compact', 'Padding','compact');
            density = 180 / get(groot, 'ScreenPixelsPerInch');
            bathy = app.activeBathy();
            view = app.viewport();

            bathyAx = nexttile(tiles, 1, [2 2]);
            bathyAx.FontSize = 12;
            mono_reverb_map_plot('bathy', bathyAx, bathy, app.Settings, [], ...
                app.Theme, view, app.Readout, density);

            mapAx = nexttile(tiles, 3, [2 2]);
            mapAx.FontSize = 12;
            mono_reverb_map_plot('map', mapAx, bathy, app.Settings, app.Result, ...
                app.WindowIndices, app.Layer, [], app.Theme, app.Scales, ...
                view, density, app.Readout);

            sspAx = nexttile(tiles, 5, [2 1]);
            sspAx.FontSize = 12;
            app.plotSspInto(sspAx);

            curveAx = nexttile(tiles, 11, [1 5]);
            curveAx.FontSize = 12;
            mono_reverb_map_plot('curves', curveAx, app.Result, app.WindowIndices, [], ...
                app.Theme, app.currentSourceLevel());

            drawnow nocallbacks
            mono_reverb_map_plot('refresh', bathyAx);
            mono_reverb_map_plot('refresh', mapAx);
            exportgraphics(tiles, filename, 'Resolution',180, 'BackgroundColor',app.Theme.bg);
        end

        function initializeScene(app, bounds)
            app.setBounds(bounds);
            app.tryRefreshEnvironment();
        end

        function tryRefreshEnvironment(app)
            if ~isempty(app.Environment) && isfield(app.Environment, 'preview_key') && ...
                    isequal(app.Environment.preview_key, envPreviewKey(app.Settings))
                app.redrawEnvironment();
                return;
            end
            try
                env = mono_reverb_map_environment('preview', app.Settings);
                app.Environment = env;
                app.showDepth(env.source_depth_m);
                app.redrawEnvironment();
            catch err
                app.Environment = [];
                app.redrawEnvironment(err.message);
            end
        end

        function b = activeBathy(app)
            if ~isempty(app.ViewBathy)
                b = app.ViewBathy;
            else
                b = app.Bathy;
            end
        end

        function sl = currentSourceLevel(app)
            sl = 200;
            if isstruct(app.Settings) && isfield(app.Settings, 'source_level_db') && ...
                    isfinite(app.Settings.source_level_db)
                sl = double(app.Settings.source_level_db);
            end
        end

        function togglePlayback(app)
            if ~isempty(app.PlayTimer)
                app.pausePlayback();
            elseif ~isempty(app.PlayRange) && app.WindowIndices(1) < app.PlayRange(2)
                app.startClock();
            else
                app.play(app.WindowFields(1).Value, app.WindowFields(2).Value);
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
            period = 1 / app.FrameRate.Value;
            app.PlayTimer = timer('Name','MonoReverbMapPlayback', 'ExecutionMode','fixedRate', ...
                'BusyMode','drop', 'Period',period, 'StartDelay',period, ...
                'TimerFcn',@(source,~) app.nextFrame(source));
            try
                start(app.PlayTimer);
            catch err
                app.resetPlayback();
                rethrow(err);
            end
            app.PlayButton.Text = '暂停';
            app.setStatus('正在逐帧播放混响地图');
        end

        function nextFrame(app, source)
            if ~app.isAlive()
                if ~isempty(source) && isvalid(source)
                    try stop(source); catch, end
                    try delete(source); catch, end
                end
                return;
            end
            if isempty(app.PlayTimer) || ~isequal(source, app.PlayTimer) || ...
                    app.Busy || isempty(app.Result) || isempty(app.PlayRange)
                return;
            end
            try
                app.showFrame(app.WindowIndices(1)+1);
                if ~app.isAlive(), return; end
                if app.WindowIndices(1) >= app.PlayRange(2)
                    app.releaseTimer();
                    if isgraphics(app.PlayButton), app.PlayButton.Text = '重播选段'; end
                    app.setStatus('播放完成，已停在最后一帧');
                end
            catch err
                if app.isAlive()
                    app.resetPlayback();
                    app.setStatus(['播放已停止 · ' err.message]);
                else
                    app.releaseTimer();
                end
            end
        end

        function showFrame(app, k)
            if ~app.isAlive() || ~isgraphics(app.MapAxes) || ~isgraphics(app.CurveAxes) || isempty(app.Result)
                return;
            end
            mono_reverb_map_plot('frame', app.MapAxes, app.CurveAxes, app.Result, k, app.Layer);
            app.WindowIndices = [k k];
            edges = app.Result.map_time_edges_s;
            xBand = [edges(k) edges(k+1) edges(k+1) edges(k)];
            for j = 1:numel(app.DirectionAxes)
                if isgraphics(app.DirectionAxes(j))
                    band = findobj(app.DirectionAxes(j), 'Tag', 'DirectionWindow');
                    if ~isempty(band) && isgraphics(band(1))
                        band(1).XData = xBand;
                    end
                end
            end
            if ~isempty(app.Readout)
                app.inspect(app.Readout.latitude, app.Readout.longitude);
            end
            if ~app.isAlive(), return; end
            if isgraphics(app.FrameLabel) && ~isempty(app.PlayRange)
                app.FrameLabel.Text = sprintf('%d/%d   %.6g–%.6g s', ...
                    k-app.PlayRange(1)+1, diff(app.PlayRange)+1, edges(k), edges(k+1));
            end
            if isgraphics(app.StopButton), app.StopButton.Enable = 'on'; end
            drawnow nocallbacks
        end

        function releaseTimer(app)
            try
                clockHandle = app.PlayTimer;
                app.PlayTimer = [];
            catch
                return;
            end
            stopAndDeleteTimer(clockHandle);
        end

        function releaseScrollTimer(app)
            try
                timerHandle = app.ScrollTimer;
                app.ScrollTimer = [];
            catch
                return;
            end
            stopAndDeleteTimer(timerHandle);
        end

        function releaseResizeListeners(app)
            try
                listeners = app.ResizeListeners;
                app.ResizeListeners = event.listener.empty;
            catch
                return;
            end
            if ~isempty(listeners)
                valid = isvalid(listeners);
                if any(valid), delete(listeners(valid)); end
            end
        end

        function scheduleViewBathyUpdate(app)
            if ~app.isAlive() || ~strcmp(app.Settings.mode, 'gebco') || isempty(app.Bathy)
                return;
            end
            app.releaseScrollTimer();
            app.ScrollTimer = timer('Name','MonoReverbMapScroll', 'ExecutionMode','singleShot', ...
                'BusyMode','drop', 'StartDelay',0.25, ...
                'TimerFcn',@(source,~) app.onScrollSettled(source));
            try
                start(app.ScrollTimer);
            catch
                app.releaseScrollTimer();
            end
        end

        function onScrollSettled(app, source)
            if ~app.isAlive()
                if ~isempty(source) && isvalid(source)
                    try stop(source); catch, end
                    try delete(source); catch, end
                end
                return;
            end
            if isempty(app.ScrollTimer) || ~isequal(source, app.ScrollTimer)
                return;
            end
            app.releaseScrollTimer();
            if app.Busy || ~isempty(app.Drag) || app.MainTab ~= 1
                return;
            end
            try
                app.updateViewBathy();
            catch
            end
        end

        function resetPlayback(app)
            if ~isvalid(app), return; end
            if ~isempty(app.PlayRange) && app.isAlive(), app.setStatus('已退出播放'); end
            app.releaseTimer();
            app.PlayRange = [];
            app.clearDrag();
            if ~app.isAlive(), return; end
            if isgraphics(app.PlayButton), app.PlayButton.Text = '播放选段'; end
            if isgraphics(app.StopButton), app.StopButton.Enable = 'off'; end
            if isgraphics(app.FrameLabel), app.FrameLabel.Text = ''; end
        end

        function build(app)
            screen = get(groot, 'ScreenSize');
            width = max(1080, min(1720, screen(3)-40));
            height = max(720, min(980, screen(4)-70));
            app.Figure = uifigure('Name','海域混响地图', 'Visible','off', ...
                'Position',[max(1, (screen(3)-width)/2), max(30, (screen(4)-height)/2), width, height]);
            app.Figure.CloseRequestFcn = @(~,~) app.closeApp();
            app.Figure.DeleteFcn = @(~,~) app.onFigureDeleted();
            app.Figure.WindowButtonDownFcn = @(~,~) app.pointerDown();
            app.Figure.WindowButtonMotionFcn = @(~,~) app.pointerMove();
            app.Figure.WindowButtonUpFcn = @(~,~) app.pointerUp();
            app.Figure.WindowScrollWheelFcn = @(~,event) app.scrollMap(event);
            app.Figure.WindowKeyPressFcn = @(~,event) app.keyPress(event);

            root = app.grid(app.Figure, {52,'1x',36}, {'1x'}, 'bg');
            root.Padding = [0 0 0 0];
            root.RowSpacing = 2;

            top = app.grid(root, {'1x'}, {188,'1x',98,98,94,94,62,62}, 'topbar_bg');
            top.Padding = [12 7 12 7];
            uilabel(top, 'Text','海域混响地图', 'FontSize',22, 'FontWeight','bold', ...
                'UserData',struct('ThemeRole','accent2'));
            app.ResultLabel = uilabel(top, 'Text','', 'FontSize',14, 'FontWeight','bold', ...
                'UserData',struct('ThemeRole','muted'));
            app.button(top, '打开 MAT', @() app.openDialog());
            app.SaveButton = app.button(top, '保存 MAT', @() app.exportDialog('MAT'));
            app.CsvButton = app.button(top, '曲线 CSV', @() app.exportDialog('CSV'));
            app.PngButton = app.button(top, '图表 PNG', @() app.exportDialog('PNG'));
            app.ThemeButtons = [app.button(top, '深色', @() app.setTheme('dark')), ...
                app.button(top, '浅色', @() app.setTheme('light'))];

            work = app.grid(root, {'1x'}, {376,'1x'}, 'bg');
            work.Padding = [6 4 6 4];
            app.buildSidebar(work);
            app.buildWorkspace(work);

            status = app.grid(root, {'1x'}, {142,118,200,168,'1x'}, 'topbar_bg');
            status.Padding = [10 4 10 4];
            app.DataLabel = uilabel(status, 'Text','地形', 'FontSize',14);
            uilabel(status, 'Text','Bellhop N×2D', 'FontSize',14, ...
                'UserData',struct('ThemeRole','accent2'));

            progHost = app.grid(status, {'1x',16,'1x'}, {'1x'}, 'topbar_bg');
            progHost.Padding = [0 0 0 0];
            progHost.RowSpacing = 0;
            app.ProgressTrack = uipanel(progHost, 'BorderType','none', 'AutoResizeChildren','off', ...
                'Tag','ProgressTrack', 'UserData',struct('ThemeRole','progress_bg'));
            app.ProgressTrack.Layout.Row = 2;
            app.ProgressTrack.Layout.Column = 1;
            app.ProgressFill = uipanel(app.ProgressTrack, 'BorderType','none', 'Units','normalized', ...
                'Position',[0 0 0.005 1], 'Visible','off', ...
                'Tag','ProgressFill', 'UserData',struct('ThemeRole','progress_fill'));

            app.ProgressLabel = uilabel(status, 'Text','方位 —', 'FontSize',14, 'Tag','ProgressLabel');
            app.StatusLabel = uilabel(status, 'Text','就绪', 'FontSize',14, ...
                'UserData',struct('ThemeRole','ok_text'));
        end

        function buildSidebar(app, parent)
            side = app.grid(parent, {72,'1x',48}, {'1x'}, 'panel');
            side.Padding = [6 6 6 6];
            tabs = app.grid(side, {'1x','1x'}, {'1x','1x'}, 'panel2');
            tabs.Padding = [0 0 0 0];
            titles = {'海域与声源','环境与散射','计算精度','数据路径'};
            host = app.grid(side, {'1x'}, {'1x'}, 'panel');
            host.Padding = [0 0 0 0];
            app.SideButtons = gobjects(1, numel(titles));
            app.SidePanels = gobjects(1, numel(titles));
            for k = 1:numel(titles)
                b = app.button(tabs, titles{k}, @() app.switchTab(k));
                b.FontWeight = 'bold';
                app.SideButtons(k) = b;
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
            app.RunButton.FontSize = 15;
            app.RunButton.FontWeight = 'bold';
            app.RunButton.UserData = struct('ThemeRole','primary');
            app.CancelButton = uibutton(footer, 'Text','取消计算', 'FontSize',14, 'Enable','off', ...
                'Tooltip','并行时取消本次任务，串行时在当前方位结束后停止', ...
                'ButtonPushedFcn',@(~,~) app.cancel());
        end

        function buildScene(app, parent)
            g = app.sidebarGrid(parent, [28 repmat(32,1,5) 34 28 repmat(32,1,6) 34 44]);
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
            app.number(g, 10, '纬度 / °', 'latitude', [-89.999 89.999], []);
            app.number(g, 11, '发射深度 / m', 'tx_depth_m', [eps Inf], @() app.editInputs());
            app.number(g, 12, '接收深度 / m', 'rx_depth_m', [eps Inf], @() app.editInputs());
            app.number(g, 13, '中心频率 / Hz', 'CenterFrequencyHz', [eps Inf], @() app.editInputs());
            app.number(g, 14, '声源级 / dB', 'source_level_db', [-100 350], @() app.editSourceLevel());
            app.Inputs.source_level_db.Tag = 'SourceLevelField';
            app.Inputs.source_level_db.Tooltip = '实时调整发射声源级，不需重算 Bellhop。';
            b = app.button(g, '应用声源坐标', @() app.setSource(app.Inputs.longitude.Value, app.Inputs.latitude.Value));
            b.Layout.Row = 15; b.Layout.Column = [1 2];
            app.SourceDepthLabel = uilabel(g, 'Text','当地水深 —', 'FontSize',14, 'WordWrap','on', ...
                'UserData',struct('ThemeRole','accent2'));
            app.SourceDepthLabel.Layout.Row = 16; app.SourceDepthLabel.Layout.Column = [1 2];
        end

        function buildEnvironment(app, parent)
            g = app.sidebarGrid(parent, [28 32 34 28 30 32 32 32 28 32 32 32 36 68]);
            app.heading(g, 1, '声速剖面');
            months = arrayfun(@(m) sprintf('%d 月', m), 1:12, 'UniformOutput',false);
            periods = [{'年平均'}, months, {'1–3 月','4–6 月','7–9 月','10–12 月'}];
            app.dropdown(g, 2, 'WOA 时段', 'woa_period', periods, num2cell(0:16), @() app.editInputs());
            app.pathField(g, 3, '自备剖面', 'ssp_file', 'profile');
            app.heading(g, 4, '海底介质');
            app.Inputs.useBottom = uicheckbox(g, 'Text','使用自备底质参数', 'FontSize',14, ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.editInputs()));
            app.Inputs.useBottom.Layout.Row = 5; app.Inputs.useBottom.Layout.Column = [1 2];
            app.number(g, 6, '纵波声速 / m/s', 'bottomSpeed', [eps Inf], @() app.editInputs());
            app.number(g, 7, '密度 / g/cm³', 'bottomDensity', [eps Inf], @() app.editInputs());
            app.number(g, 8, '衰减 / dB/波长', 'bottomAtten', [0 Inf], @() app.editInputs());
            app.heading(g, 9, '经验散射参数');
            app.number(g, 10, '海面系数 / dB', 'ReverberationSurfaceMuDb', [-Inf Inf], @() app.editInputs());
            app.number(g, 11, '海底系数 / dB', 'ReverberationBottomMuDb', [-Inf Inf], @() app.editInputs());
            app.number(g, 12, '海底粗糙度', 'ReverberationBottomRoughness', [0 Inf], @() app.editInputs());
            b = app.button(g, '刷新声速与底质', @() app.previewEnvironment());
            b.Layout.Row = 13; b.Layout.Column = [1 2];
            note = uilabel(g, 'Text','声源处的声速剖面图与底质参数已实时显示在混响地图右侧面板中。', ...
                'FontSize',14, 'WordWrap','on', 'VerticalAlignment','top', ...
                'UserData',struct('ThemeRole','muted'));
            note.Layout.Row = 14; note.Layout.Column = [1 2];
        end

        function buildPrecision(app, parent)
            g = app.sidebarGrid(parent, [28 repmat(32,1,10) 144]);
            app.heading(g, 1, '径向与接收时段');
            app.dropdown(g, 2, '计算模式', 'computation_mode', ...
                {'快速预览 · 721 条','平衡计算 · 1441 条'}, {'quick','balanced'}, @() app.editInputs());
            app.Inputs.computation_mode.Tag = 'ReverberationMode';
            names = {'maximum_range_km','bearing_count','range_step_km', ...
                'PulseDurationS','duration_s','ReverberationTimeStepS','display_window_s'};
            titles = {'参考散射半径 / km','整圆方位数','径向步长上限 / km', ...
                '脉宽 / s','曲线总时长 / s','曲线时间步长 / s','地图单个时段 / s'};
            for k = 1:numel(names)
                lim = [eps Inf];
                if strcmp(names{k}, 'bearing_count'), lim = [1 Inf]; end
                app.number(g, k+2, titles{k}, names{k}, lim, @() app.editInputs());
            end
            app.Inputs.bearing_count.RoundFractionalValues = 'on';
            app.number(g, 10, '并行进程数上限', 'bearing_workers', [1 Inf], @() app.editExecution());
            app.Inputs.bearing_workers.Tag = 'BearingWorkers';
            app.Inputs.bearing_workers.RoundFractionalValues = 'on';
            app.Inputs.bearing_workers.Tooltip = '1 为串行。多进程需 Parallel Computing Toolbox，共享临时文件预算。';
            app.number(g, 11, '并行总预算 / MiB', 'parallel_budget_mib', [8 Inf], @() app.editExecution());
            app.Inputs.parallel_budget_mib.Tag = 'ParallelBudgetMiB';
            app.Inputs.parallel_budget_mib.Tooltip = '所有并行方位共享的 Bellhop 临时文件预算。单进程默认最多 320 MiB。';
            note = uilabel(g, 'Text',['1 为串行，多进程建议从 2 开始。快速预览不补射。平衡计算保留补射，距离环二分，积分步长减半。两者均不做多轮收敛比较。' ...
                '等声速平底使用镜像解。散射半径会随总时长扩展。'], ...
                'FontSize',14, 'WordWrap','on', 'VerticalAlignment','top', ...
                'UserData',struct('ThemeRole','muted'));
            note.Layout.Row = 12; note.Layout.Column = [1 2];
        end

        function buildPaths(app, parent)
            g = app.sidebarGrid(parent, [28 34 34 28 34 90]);
            app.heading(g, 1, '离线环境数据库');
            app.pathField(g, 2, 'GEBCO 文件', 'gebco_file', 'netcdf');
            app.pathField(g, 3, 'WOA / 底质根目录', 'database_root', 'folder');
            app.heading(g, 4, '传播程序');
            app.pathField(g, 5, 'Bellhop 程序', 'bellhop_executable', 'executable');
            note = uilabel(g, 'Text','斜底或变声速场景使用 Bellhop。数据库根目录内应包含 WOA 和 Sediment。', ...
                'FontSize',14, 'WordWrap','on', 'VerticalAlignment','top', ...
                'UserData',struct('ThemeRole','muted'));
            note.Layout.Row = 6; note.Layout.Column = [1 2];
        end

        function buildWorkspace(app, parent)
            ws = app.grid(parent, {42,'1x'}, {'1x'}, 'bg');
            ws.Padding = [0 0 0 0];
            ws.RowSpacing = 4;

            tabBar = app.grid(ws, {'1x'}, {140,164,'1x'}, 'panel2');
            tabBar.Padding = [6 4 6 4];
            b1 = app.button(tabBar, '混响地图', @() app.setMainTab(1));
            b1.Tag = 'MainTabMap';
            b1.FontSize = 15;
            b1.FontWeight = 'bold';
            b2 = app.button(tabBar, '方向混响曲线', @() app.setMainTab(2));
            b2.Tag = 'MainTabDirections';
            b2.FontSize = 15;
            b2.FontWeight = 'bold';
            app.MainTabButtons = [b1 b2];

            host = app.grid(ws, {'1x'}, {'1x'}, 'panel');
            host.Padding = [0 0 0 0];
            p1 = uipanel(host, 'BorderType','none', 'Visible','on');
            p1.Layout.Row = 1; p1.Layout.Column = 1;
            p2 = uipanel(host, 'BorderType','none', 'Visible','off');
            p2.Layout.Row = 1; p2.Layout.Column = 1;
            app.MainTabPanels = [p1 p2];

            app.buildMapTab(p1);
            app.buildDirectionsTab(p2);
        end

        function buildMapTab(app, parent)
            plots = app.grid(parent, {44,'1.85x',52,44,'1x',42}, {'1x'}, 'panel');
            plots.Padding = [7 5 7 5];

            bar = app.grid(plots, {'1x'}, {112,134,88,88,64,88,88,'1x'}, 'panel2');
            bar.Padding = [6 4 6 4];
            app.heading(bar, 1, '散射贡献地图', 1);
            app.LayerField = uidropdown(bar, 'FontSize',14, ...
                'Items',{'总混响贡献','海面贡献','海底贡献'}, ...
                'ItemsData',{'total','surface','bottom'}, 'Value','total', ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.setLayer(app.LayerField.Value)));
            barTitles = {'框选海域','点选声源','点查','缩放平移'};
            tools = {'box','source','inspect','navigate'};
            app.MapButtons = gobjects(1, numel(tools));
            for k = 1:numel(tools)
                app.MapButtons(k) = app.button(bar, barTitles{k}, @() app.selectTool(tools{k}));
            end
            app.button(bar, '还原视图', @() app.resetMapView());

            mapRow = app.grid(plots, {'1x'}, {'1x','1x',290}, 'panel');
            mapRow.Padding = [0 0 0 0];
            mapRow.ColumnSpacing = 6;
            app.BathyAxes = uiaxes(mapRow, 'FontSize',13, 'Tag','BathyMap');
            app.MapAxes = uiaxes(mapRow, 'FontSize',13, 'Tag','ReverbMap');
            app.buildEnvDisplayPanel(mapRow);

            % R2022a 的窗口 SizeChangedFcn 早于网格完成布局，此时坐标轴仍是旧尺寸。
            try
                app.ResizeListeners = [ ...
                    addlistener(app.BathyAxes, 'MarkedClean', @(src,~) app.resizeMap(src)), ...
                    addlistener(app.MapAxes, 'MarkedClean', @(src,~) app.resizeMap(src))];
            catch
                app.Figure.AutoResizeChildren = 'off';
                app.Figure.SizeChangedFcn = @(~,~) app.resizeBothMaps();
            end

            app.ReadoutLabel = uilabel(plots, 'Text','', 'FontSize',14, 'WordWrap','on', ...
                'VerticalAlignment','center', 'UserData',struct('ThemeRole','ink2'));

            window = app.grid(plots, {'1x'}, {116,64,88,64,88,68,'1x'}, 'panel2');
            window.Padding = [6 4 6 4];
            app.heading(window, 1, '混响时间曲线', 1);
            uilabel(window, 'Text','起点 / s', 'FontSize',14);
            startField = uieditfield(window, 'numeric', 'FontSize',14, 'Limits',[0 Inf], 'Enable','off');
            uilabel(window, 'Text','终点 / s', 'FontSize',14);
            endField = uieditfield(window, 'numeric', 'FontSize',14, 'Limits',[0 Inf], 'Enable','off');
            app.WindowFields = [startField endField];
            startField.Tag = 'MapStartTime';
            endField.Tag = 'MapEndTime';
            set(app.WindowFields, 'ValueChangedFcn',@(~,~) app.resetPlayback());
            app.WindowButton = app.button(window, '应用', @() app.selectWindow(app.WindowFields(1).Value, ...
                app.WindowFields(2).Value));
            uilabel(window, 'Text','拖选时窗，或单击查看一个时段', 'FontSize',14, ...
                'HorizontalAlignment','right', 'UserData',struct('ThemeRole','muted'));

            app.CurveAxes = uiaxes(plots, 'FontSize',13, 'Tag','ReverbCurves');

            controls = app.grid(plots, {'1x'}, {96,96,66,108,'1x'}, 'panel2');
            controls.Padding = [6 4 6 4];
            app.PlayButton = app.button(controls, '播放选段', @() app.togglePlayback());
            app.PlayButton.Tag = 'MapPlay';
            app.PlayButton.UserData = struct('ThemeRole','primary');
            app.PlayButton.Tooltip = '逐帧播放起点至终点，播放中点击暂停';
            app.FullPlayButton = app.button(controls, '全程播放', @() app.play());
            app.FullPlayButton.Tag = 'MapPlayAll';
            app.StopButton = app.button(controls, '停止', @() app.stopPlayback());
            app.StopButton.Tag = 'MapStop';
            app.StopButton.Tooltip = '停止并回到本段第一帧';
            app.FrameRate = uidropdown(controls, 'Tag','MapFrameRate', 'FontSize',14, ...
                'Items',{'1 帧/秒','2 帧/秒','5 帧/秒','10 帧/秒'}, ...
                'ItemsData',[1 2 5 10], 'Value',5, 'Tooltip','每帧对应一个已计算的地图时段', ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.changeFrameRate()));
            app.FrameLabel = uilabel(controls, 'Text','', 'FontSize',14, 'Tag','MapFrameLabel', ...
                'HorizontalAlignment','right', 'UserData',struct('ThemeRole','accent2'));
        end

        function buildEnvDisplayPanel(app, parent)
            panel = uipanel(parent, 'BorderType','none', 'Tag','EnvDisplayPanel', ...
                'UserData',struct('ThemeRole','panel2'));
            g = app.grid(panel, {26,'1x',184}, {'1x'}, 'panel2');
            g.Padding = [6 5 6 5];
            g.RowSpacing = 4;

            app.heading(g, 1, '声速剖面与底质参数', 1);

            app.SspAxes = uiaxes(g, 'FontSize',13, 'Tag','SspAxes');
            app.SspAxes.Layout.Row = 2;
            app.SspAxes.Layout.Column = 1;

            infoGrid = app.grid(g, repmat({23}, 1, 7), {72,'1x'}, 'panel2');
            infoGrid.Layout.Row = 3;
            infoGrid.Layout.Column = 1;
            infoGrid.Padding = [2 2 2 2];
            infoGrid.RowSpacing = 2;
            infoGrid.ColumnSpacing = 4;
            infoGrid.Scrollable = 'on';

            fields = {'depth','ssp','bottom','speed','rho','atten','scatter'};
            titles = {'当地水深','声速来源','底质类型','纵波声速','密度','衰减','散射参数'};
            for k = 1:numel(fields)
                lbl = uilabel(infoGrid, 'Text',titles{k}, 'FontSize',14, ...
                    'UserData',struct('ThemeRole','muted'));
                lbl.Layout.Row = k; lbl.Layout.Column = 1;
                val = uilabel(infoGrid, 'Text','—', 'FontSize',14, ...
                    'UserData',struct('ThemeRole','ink'));
                val.Layout.Row = k; val.Layout.Column = 2;
                app.EnvParamLabels.(fields{k}) = val;
            end
            app.EnvStatusLabel = app.EnvParamLabels.ssp;
        end

        function buildDirectionsTab(app, parent)
            lay = app.grid(parent, {46,'1x'}, {'1x'}, 'panel');
            lay.Padding = [7 5 7 5];
            lay.RowSpacing = 6;

            topBar = app.grid(lay, {'1x'}, {156,68,278,108,158,152,'1x'}, 'panel2');
            topBar.Padding = [6 5 6 5];
            app.heading(topBar, 1, '多方向混响时间曲线', 1);
            uilabel(topBar, 'Text','纵轴口径', 'FontSize',14);
            app.DirectionNormField = uidropdown(topBar, 'Tag','DirectionNorm', 'FontSize',14, ...
                'Items',{'单方位剖面混响级（整环等效）','单扇区功率贡献级（含 1/N 权重）'}, ...
                'ItemsData',{'profile','sector'}, 'Value','profile', ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.setDirectionNorm(app.DirectionNormField.Value)));
            app.DirectionSyncYCheck = uicheckbox(topBar, 'Tag','DirectionSyncY', ...
                'Text','统一纵坐标', 'FontSize',14, 'Value',true, ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.redrawDirections()));
            app.DirectionResetButton = app.button(topBar, '重置正北/东/南/西', ...
                @() app.setDirectionAngles([0 90 180 270]));
            app.DirectionResetButton.Tag = 'DirectionResetButton';
            app.DirectionCalcButton = app.button(topBar, '精确重算所选角度', ...
                @() app.computeCustomDirections());
            app.DirectionCalcButton.Tag = 'DirectionCalcButton';
            app.DirectionCalcButton.UserData = struct('ThemeRole','primary');

            cards = app.grid(lay, {'1x','1x'}, {'1x','1x'}, 'panel');
            cards.Padding = [0 0 0 0];
            cards.RowSpacing = 8;
            cards.ColumnSpacing = 8;

            app.DirectionAxes = gobjects(1, 4);
            app.DirectionAngleFields = gobjects(1, 4);
            app.DirectionStatusLabels = gobjects(1, 4);
            positions = [1 1; 1 2; 2 1; 2 2];
            for k = 1:4
                card = uipanel(cards, 'BorderType','none', 'UserData',struct('ThemeRole','panel2'));
                card.Layout.Row = positions(k, 1);
                card.Layout.Column = positions(k, 2);
                cg = app.grid(card, {38,'1x'}, {'1x'}, 'panel2');
                cg.Padding = [6 4 6 6];
                cg.RowSpacing = 4;

                hdr = app.grid(cg, {'1x'}, {76,88,'1x'}, 'panel2');
                hdr.Padding = [2 2 2 2];
                uilabel(hdr, 'Text','方位角 / °', 'FontSize',14);
                f = uieditfield(hdr, 'numeric', 'FontSize',14, 'Tag',sprintf('DirectionAngle%d', k), ...
                    'Limits',[-3600 3600], 'Value',app.DirectionAngles(k), ...
                    'ValueDisplayFormat','%.2f', ...
                    'ValueChangedFcn',@(~,~) app.guard(@() app.editDirectionAngle(k)));
                app.DirectionAngleFields(k) = f;
                badge = uilabel(hdr, 'Text','', 'FontSize',14, 'HorizontalAlignment','right', ...
                    'UserData',struct('ThemeRole','accent2'));
                app.DirectionStatusLabels(k) = badge;

                ax = uiaxes(cg, 'FontSize',13, 'Tag',sprintf('DirectionAxes%d', k));
                app.DirectionAxes(k) = ax;
            end
        end

        function editDirectionAngle(app, k)
            if ~app.isAlive() || ~isgraphics(app.DirectionAngleFields(k)), return; end
            val = normalizeAngle(app.DirectionAngleFields(k).Value);
            app.DirectionAngleFields(k).Value = val;
            app.DirectionAngles(k) = val;
            app.redrawDirections();
        end

        function syncInputs(app)
            s = app.Settings;
            app.syncBounds();
            keys = {'longitude','latitude','mode','tx_depth_m','rx_depth_m','source_level_db', ...
                'woa_period','ssp_file','maximum_range_km','bearing_count','range_step_km', ...
                'duration_s','display_window_s','bearing_workers','parallel_budget_mib', ...
                'gebco_file','database_root','bellhop_executable'};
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
            app.Settings.bearing_workers = app.Inputs.bearing_workers.Value;
            app.Settings.parallel_budget_mib = app.Inputs.parallel_budget_mib.Value;
        end

        function editSourceLevel(app)
            app.setSourceLevel(app.Inputs.source_level_db.Value);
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
                    app.ViewBathy = [];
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
            if ~app.isAlive(), return; end
            selected = app.Inputs.mode.Value;
            if strcmp(selected, app.Settings.mode), return; end
            app.clearDrag();
            app.releaseScrollTimer();
            previous = app.Settings;
            s = mono_reverb_map_environment('defaults', selected);
            s.computation_mode = previous.computation_mode;
            s.bearing_workers = previous.bearing_workers;
            s.parallel_budget_mib = previous.parallel_budget_mib;
            if isfield(previous, 'source_level_db') && isfinite(previous.source_level_db)
                s.source_level_db = previous.source_level_db;
            end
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
            app.ViewBathy = [];
            app.syncInputs();
            app.showDepth(depth);
            app.settingsChanged();
            app.redrawMap(false);
            app.setStatus('已切换场景和默认参数');
        end

        function settingsChanged(app)
            app.resetPlayback();
            % 只判断会影响传播和功率计算的输入。
            app.Readout = [];
            if ~isempty(app.ResultSettings)
                ignored = {'bounds_deg','bearing_workers','parallel_budget_mib','source_level_db'};
                app.Stale = ~isequaln(stripIgnoredFields(app.Settings, ignored), ...
                    stripIgnoredFields(app.ResultSettings, ignored));
                if ~app.Stale
                    app.Environment = app.ResultEnvironment;
                else
                    app.setProgress(0, '待重算');
                end
            end
            if ~app.Stale && ~isempty(app.ResultSettings) && ~isempty(app.Environment)
                app.redrawEnvironment();
            else
                app.tryRefreshEnvironment();
            end
            app.redrawResults(true);
        end

        function redrawResults(app, keepView, explicitView)
            if ~app.isAlive(), return; end
            if nargin < 3, explicitView = []; end
            app.redrawMap(keepView, explicitView);
            if ~app.isAlive(), return; end
            resultForPlot = app.Result;
            if app.Stale, resultForPlot = []; end
            mono_reverb_map_plot('curves', app.CurveAxes, app.Result, app.WindowIndices, ...
                [], app.Theme, app.currentSourceLevel());
            disableDefaultInteractivity(app.CurveAxes);
            app.redrawDirections();
            if ~isempty(app.WindowIndices) && isempty(app.PlayRange)
                edges = app.Result.map_time_edges_s;
                app.WindowFields(1).Value = edges(app.WindowIndices(1));
                app.WindowFields(2).Value = edges(app.WindowIndices(2)+1);
            end
            if app.Stale
                role = 'brand_text';
                app.ResultLabel.Text = '参数已修改，旧曲线待重算';
            elseif ~isempty(resultForPlot)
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
                role = 'brand_text';
                if verified, role = 'ok_text'; end
            else
                role = 'muted';
                app.ResultLabel.Text = '等待计算';
            end
            if isgraphics(app.ResultLabel)
                app.ResultLabel.UserData = struct('ThemeRole', role);
                app.ResultLabel.FontColor = app.Theme.(role);
            end
            app.refreshButtons();
        end

        function redrawDirections(app)
            if ~app.isAlive() || isempty(app.DirectionAxes) || ~all(isgraphics(app.DirectionAxes)), return; end
            [dirList, yLimits, badges] = app.buildDirectionCurveData();
            result = app.Result;
            window = app.WindowIndices;
            if app.Stale
                result = [];
                window = [];
            end
            for k = 1:4
                app.DirectionStatusLabels(k).Text = badges{k};
                mono_reverb_map_plot('direction_curves', app.DirectionAxes(k), result, ...
                    dirList{k}, window, [], app.Theme, yLimits);
                disableDefaultInteractivity(app.DirectionAxes(k));
                app.DirectionAxes(k).Interactions = [];
                app.DirectionAxes(k).Toolbar.Visible = 'off';
            end
        end

        function [dirList, yLimits, badges] = buildDirectionCurveData(app)
            dirList = cell(1, 4);
            badges = cell(1, 4);
            yLimits = [];
            sl = app.currentSourceLevel();
            isSector = strcmp(app.DirectionNorm, 'sector');
            if isSector
                if sl ~= 0
                    yLabelText = '扇区混响级 (dB re 1 μPa)';
                else
                    yLabelText = '扇区混响级 (dB)';
                end
            else
                if sl ~= 0
                    yLabelText = '混响级 (dB re 1 μPa)';
                else
                    yLabelText = '混响级 (dB)';
                end
            end

            hasRes = ~isempty(app.Result) && ~app.Stale && ...
                isfield(app.Result, 'surface_relative_db_by_bearing') && ...
                isfield(app.Result, 'bottom_relative_db_by_bearing');

            allFinite = [];
            for k = 1:4
                theta = normalizeAngle(app.DirectionAngles(k));
                cName = compassName(theta);
                if isempty(cName)
                    titleText = sprintf('方位 %.4g°', theta);
                else
                    titleText = sprintf('%s (%.4g°)', cName, theta);
                end

                if ~hasRes
                    emptyText = '等待计算后显示该方向混响曲线';
                    if app.Stale
                        emptyText = '参数已修改，请重新计算';
                    end
                    if isempty(cName)
                        badges{k} = '待计算';
                    else
                        badges{k} = [cName ' · 待计算'];
                    end
                    dirList{k} = struct('angle_deg', theta, 'surface_db', [], ...
                        'bottom_db', [], 'total_db', [], 'title_text', titleText, ...
                        'ylabel_text', yLabelText, 'empty_text', emptyText);
                    continue;
                end

                [surfRel, botRel, totRel, badge] = app.evaluateDirectionRelative(theta);
                nb = numel(app.Result.azimuth_deg);
                shift = sl;
                if isSector
                    shift = shift - 10 * log10(nb);
                end
                surfDb = surfRel + shift;
                botDb = botRel + shift;
                totDb = totRel + shift;

                vals = [surfDb(:); botDb(:); totDb(:)];
                vals = vals(isfinite(vals));
                allFinite = [allFinite; vals]; %#ok<AGROW>

                badges{k} = badge;
                dirList{k} = struct('angle_deg', theta, 'surface_db', surfDb, ...
                    'bottom_db', botDb, 'total_db', totDb, 'title_text', titleText, ...
                    'ylabel_text', yLabelText, 'empty_text', '该方向无有效混响贡献');
            end

            if hasRes && isgraphics(app.DirectionSyncYCheck) && app.DirectionSyncYCheck.Value && ~isempty(allFinite)
                lo = min(allFinite);
                hi = max(allFinite);
                span = max(4, hi - lo);
                pad = max(2, 0.08 * span);
                yLimits = [lo - pad, hi + pad];
            end
        end

        function tf = hasExactDirection(app, theta)
            tf = false;
            if isempty(app.Result), return; end
            theta = normalizeAngle(theta);
            bearings = normalizeAngle(app.Result.azimuth_deg(:).');
            if any(angularDiffDeg(bearings, theta) <= 1e-6)
                tf = true;
                return;
            end
            if ~isempty(app.CustomDirections)
                cached = normalizeAngle([app.CustomDirections.angle_deg]);
                if any(angularDiffDeg(cached, theta) <= 1e-6)
                    tf = true;
                end
            end
        end

        function [surfRel, botRel, totRel, badge] = evaluateDirectionRelative(app, theta)
            theta = normalizeAngle(theta);
            cName = compassName(theta);
            prefix = '';
            if ~isempty(cName), prefix = [cName ' · ']; end

            bearings = normalizeAngle(app.Result.azimuth_deg(:).');
            [dmin, idx] = min(angularDiffDeg(bearings, theta));
            if dmin <= 1e-6
                surfRel = app.Result.surface_relative_db_by_bearing(idx, :);
                botRel = app.Result.bottom_relative_db_by_bearing(idx, :);
                totRel = sumDbPair(surfRel, botRel);
                badge = [prefix '已算精确方位'];
                return;
            end

            if ~isempty(app.CustomDirections)
                cached = normalizeAngle([app.CustomDirections.angle_deg]);
                [cmin, cidx] = min(angularDiffDeg(cached, theta));
                if cmin <= 1e-6
                    entry = app.CustomDirections(cidx);
                    surfRel = entry.surface_relative_db;
                    botRel = entry.bottom_relative_db;
                    totRel = entry.total_relative_db;
                    badge = [prefix 'Bellhop 单算精确值'];
                    return;
                end
            end

            [bSorted, order] = sort(bearings);
            if numel(bSorted) == 1
                surfRel = app.Result.surface_relative_db_by_bearing(order(1), :);
                botRel = app.Result.bottom_relative_db_by_bearing(order(1), :);
                totRel = sumDbPair(surfRel, botRel);
                badge = sprintf('%s单方位复用 (%.4g°)', prefix, bSorted(1));
                return;
            end

            i1 = find(bSorted <= theta, 1, 'last');
            if isempty(i1)
                idx1 = order(end); idx2 = order(1);
                a1 = bSorted(end); a2 = bSorted(1);
                span = (a2 + 360) - a1;
                w = ((theta + 360) - a1) / span;
            elseif i1 == numel(bSorted)
                idx1 = order(end); idx2 = order(1);
                a1 = bSorted(end); a2 = bSorted(1);
                span = (a2 + 360) - a1;
                w = (theta - a1) / span;
            else
                idx1 = order(i1); idx2 = order(i1 + 1);
                a1 = bSorted(i1); a2 = bSorted(i1 + 1);
                span = a2 - a1;
                w = (theta - a1) / span;
            end
            w = max(0, min(1, w));

            ps = (1 - w) * dbToLinearPower(app.Result.surface_relative_db_by_bearing(idx1, :)) + ...
                 w * dbToLinearPower(app.Result.surface_relative_db_by_bearing(idx2, :));
            pb = (1 - w) * dbToLinearPower(app.Result.bottom_relative_db_by_bearing(idx1, :)) + ...
                 w * dbToLinearPower(app.Result.bottom_relative_db_by_bearing(idx2, :));
            pt = ps + pb;
            surfRel = linearPowerToDb(ps);
            botRel = linearPowerToDb(pb);
            totRel = linearPowerToDb(pt);
            badge = sprintf('%s功率插值 (%.4g°–%.4g°)', prefix, a1, a2);
        end

        function resizeMap(app, ax)
            if ~app.isAlive() || app.InResize || app.Busy || ~isempty(app.Drag) || ...
                    app.MainTab ~= 1 || ~isgraphics(ax)
                return;
            end
            app.InResize = true;
            resetFlag = onCleanup(@() app.clearResizeFlag());
            try
                mono_reverb_map_plot('refresh', ax);
            catch
            end
        end

        function resizeBothMaps(app)
            if ~app.isAlive(), return; end
            app.resizeMap(app.BathyAxes);
            app.resizeMap(app.MapAxes);
        end

        function clearResizeFlag(app)
            if isvalid(app), app.InResize = false; end
        end

        function clearScrollFlag(app)
            if isvalid(app), app.InScroll = false; end
        end

        function resetMapView(app)
            if ~app.isAlive(), return; end
            app.releaseScrollTimer();
            app.ViewBathy = [];
            app.redrawMap(false);
        end

        function redrawMap(app, keepView, explicitView)
            if ~app.isAlive(), return; end
            oldView = [];
            if nargin >= 3 && ~isempty(explicitView)
                oldView = explicitView;
            elseif keepView && ~isempty(app.Bathy)
                oldView = app.viewport();
            end
            bathy = app.activeBathy();
            result = app.Result;
            if app.Stale, result = []; end
            mono_reverb_map_plot('bathy', app.BathyAxes, bathy, app.Settings, ...
                [], app.Theme, oldView, []);
            mono_reverb_map_plot('map', app.MapAxes, bathy, app.Settings, result, ...
                app.WindowIndices, app.Layer, [], app.Theme, app.Scales, oldView, 1, []);
            app.setMapInteractivity();
            if ~isempty(app.Readout)
                app.inspect(app.Readout.latitude, app.Readout.longitude);
            else
                app.syncInspectMarkers();
                app.updateReadout();
            end
        end

        function syncInspectMarkers(app)
            if ~app.isAlive(), return; end
            if isgraphics(app.BathyAxes)
                mono_reverb_map_plot('marker', app.BathyAxes, app.Readout, app.Settings, app.Theme);
            end
            if isgraphics(app.MapAxes)
                mono_reverb_map_plot('marker', app.MapAxes, app.Readout, app.Settings, app.Theme);
            end
        end

        function redrawEnvironment(app, errorMessage)
            if ~app.isAlive(), return; end
            if nargin < 2, errorMessage = ''; end
            app.plotSspInto(app.SspAxes);
            if ~isfield(app.EnvParamLabels, 'depth'), return; end
            opt = app.Settings.options;
            scatterText = sprintf('面%g / 底%g dB, 粗%.2g', ...
                opt.ReverberationSurfaceMuDb, opt.ReverberationBottomMuDb, ...
                opt.ReverberationBottomRoughness);
            app.EnvParamLabels.scatter.Text = scatterText;
            app.EnvParamLabels.scatter.Tooltip = sprintf('海面系数 %g dB · 海底系数 %g dB · 粗糙度 %.3g', ...
                opt.ReverberationSurfaceMuDb, opt.ReverberationBottomMuDb, ...
                opt.ReverberationBottomRoughness);

            if isempty(app.Environment)
                app.EnvParamLabels.depth.Text = '—';
                if ~isempty(errorMessage)
                    app.EnvParamLabels.ssp.Text = '预览失败（见提示）';
                    app.EnvParamLabels.ssp.Tooltip = errorMessage;
                else
                    app.EnvParamLabels.ssp.Text = '待读取';
                    app.EnvParamLabels.ssp.Tooltip = '';
                end
                app.EnvParamLabels.bottom.Text = '—';
                app.EnvParamLabels.bottom.Tooltip = '';
                app.EnvParamLabels.speed.Text = '—';
                app.EnvParamLabels.rho.Text = '—';
                app.EnvParamLabels.atten.Text = '—';
            else
                e = app.Environment;
                b = e.bottom;
                app.EnvParamLabels.depth.Text = sprintf('%.2f m', e.source_depth_m);
                app.EnvParamLabels.ssp.Text = compactLabel(e.ssp_label, 18);
                app.EnvParamLabels.ssp.Tooltip = e.ssp_label;
                app.EnvParamLabels.bottom.Text = compactLabel(e.bottom_label, 18);
                app.EnvParamLabels.bottom.Tooltip = e.bottom_label;
                app.EnvParamLabels.speed.Text = sprintf('%.1f m/s', b.speed);
                app.EnvParamLabels.rho.Text = sprintf('%.3g g/cm³', b.rho);
                app.EnvParamLabels.atten.Text = sprintf('%.3g dB/波长', b.atten);
                if isfield(e, 'data_sources')
                    tip = strjoin([{e.data_sources.bathymetry}, ...
                        reshape(e.data_sources.ssp, 1, []), ...
                        {e.data_sources.bottom, e.data_sources.bottom_parameters}], newline);
                    app.EnvParamLabels.depth.Tooltip = tip;
                end
            end
        end

        function plotSspInto(app, ax)
            if ~isgraphics(ax), return; end
            legend(ax, 'off');
            cla(ax);
            ax.Color = app.Theme.plot_bg;
            ax.XColor = app.Theme.ink2;
            ax.YColor = app.Theme.ink2;
            ax.GridColor = app.Theme.grid_color;
            ax.YDir = 'reverse';
            grid(ax, 'on');
            hold(ax, 'on');
            if ~isempty(app.Environment) && isfield(app.Environment, 'ssp_m_mps') && ...
                    ~isempty(app.Environment.ssp_m_mps)
                ssp = app.Environment.ssp_m_mps;
                hSsp = plot(ax, ssp(:,2), ssp(:,1), 'Color',app.Theme.accent_hi, ...
                    'LineWidth',2.0, 'DisplayName','声速');
                xLo = min(ssp(:,2));
                xHi = max(ssp(:,2));
                xSpan = max(10, xHi - xLo);
                xPad = [xLo - 0.08 * xSpan, xHi + 0.08 * xSpan];
                xlim(ax, xPad);
                yMax = max(ssp(:,1));
                if yMax > 0, ylim(ax, [0 yMax]); end

                tx = app.Settings.tx_depth_m;
                rx = app.Settings.rx_depth_m;
                handles = hSsp;
                if isfinite(tx) && tx > 0 && tx <= yMax
                    if isfinite(rx) && abs(rx - tx) <= 1e-6
                        hTx = plot(ax, xPad, [tx tx], '--', 'Color',app.Theme.brand_text, ...
                            'LineWidth',1.3, 'DisplayName',sprintf('收发 %.3gm', tx));
                        handles(end+1) = hTx;
                    else
                        hTx = plot(ax, xPad, [tx tx], '--', 'Color',app.Theme.brand_text, ...
                            'LineWidth',1.3, 'DisplayName',sprintf('发射 %.3gm', tx));
                        handles(end+1) = hTx;
                        if isfinite(rx) && rx > 0 && rx <= yMax
                            hRx = plot(ax, xPad, [rx rx], ':', 'Color',app.Theme.ok_text, ...
                                'LineWidth',1.5, 'DisplayName',sprintf('接收 %.3gm', rx));
                            handles(end+1) = hRx;
                        end
                    end
                elseif isfinite(rx) && rx > 0 && rx <= yMax
                    hRx = plot(ax, xPad, [rx rx], ':', 'Color',app.Theme.ok_text, ...
                        'LineWidth',1.5, 'DisplayName',sprintf('接收 %.3gm', rx));
                    handles(end+1) = hRx;
                end
                lgd = legend(ax, handles, 'Location','southwest', 'Box','off', 'AutoUpdate','off');
                lgd.Color = app.Theme.plot_bg;
                lgd.EdgeColor = 'none';
                lgd.TextColor = app.Theme.ink2;
                lgd.FontSize = max(10, ax.FontSize - 2);
            else
                text(ax, 0.5, 0.5, '暂无声速剖面', 'Units','normalized', ...
                    'HorizontalAlignment','center', 'Color',app.Theme.muted, ...
                    'FontSize',ax.FontSize);
            end
            hold(ax, 'off');
            xlabel(ax, '声速 (m/s)');
            ylabel(ax, '深度 (m)');
            ax.XLabel.Color = app.Theme.ink2;
            ax.YLabel.Color = app.Theme.ink2;
        end

        function updateReadout(app)
            if ~app.isAlive() || ~isgraphics(app.ReadoutLabel), return; end
            q = app.Readout;
            if isempty(q)
                app.ReadoutLabel.Text = '选择「点查」并点击左侧水深图或混响地图，查看水深与散射单元贡献。';
                return;
            end
            place = sprintf('经度 %.5f°  纬度 %.5f°  ·  距声源 %.3f km', q.longitude, q.latitude, q.distance_km);
            switch q.status
                case 'cell'
                    slText = '';
                    if isfield(q, 'source_level_db') && isfinite(q.source_level_db) && q.source_level_db ~= 0
                        slText = sprintf('（SL=%.4g dB）', q.source_level_db);
                    end
                    app.ReadoutLabel.Text = sprintf(['%s  ·  方位 %.1f°  距离 %.6g–%.6g km  ·  光标水深 %.1f m / 单元水深 %.1f m\n' ...
                        '海面 %s  |  海底 %s  |  总量 %s%s'], place, q.cell_bearing_deg, ...
                        q.range_edges_km(1), q.range_edges_km(2), q.cursor_depth_m, q.cell_bottom_depth_m, ...
                        powerLabel(q.surface_db), powerLabel(q.bottom_db), powerLabel(q.total_db), slText);
                case 'land'
                    app.ReadoutLabel.Text = sprintf('%s  ·  陆地', place);
                case 'missing'
                    app.ReadoutLabel.Text = sprintf('%s  ·  地形无数据', place);
                otherwise
                    if isfield(q, 'cursor_depth_m') && isfinite(q.cursor_depth_m) && q.cursor_depth_m > 0
                        app.ReadoutLabel.Text = sprintf('%s  ·  光标水深 %.1f m  ·  无当前计算单元', ...
                            place, q.cursor_depth_m);
                    else
                        app.ReadoutLabel.Text = sprintf('%s  ·  无当前计算单元', place);
                    end
            end
        end

        function showDepth(app, depth)
            if ~app.isAlive() || ~isgraphics(app.SourceDepthLabel), return; end
            if ~isfinite(depth)
                app.SourceDepthLabel.Text = '当地水深无数据';
            elseif depth <= 0
                app.SourceDepthLabel.Text = '声源位置为陆地';
            else
                app.SourceDepthLabel.Text = sprintf('当地水深 %.2f m', depth);
            end
        end

        function pointerDown(app)
            if ~app.isAlive() || app.Busy || ~strcmp(app.Figure.SelectionType, 'normal'), return; end
            try
                if app.MainTab == 1
                    [inside, point] = app.pointInAxes(app.MapAxes);
                    if inside
                        app.pausePlayback();
                        app.releaseScrollTimer();
                        app.Drag = struct('tool',app.MapTool, 'point',point, ...
                            'pixel',app.Figure.CurrentPoint, 'axes',app.MapAxes);
                        return;
                    end
                    [inside, point] = app.pointInAxes(app.BathyAxes);
                    if inside
                        app.pausePlayback();
                        app.releaseScrollTimer();
                        app.Drag = struct('tool',app.MapTool, 'point',point, ...
                            'pixel',app.Figure.CurrentPoint, 'axes',app.BathyAxes);
                        return;
                    end
                    [inside, point] = app.pointInAxes(app.CurveAxes);
                    if inside && ~isempty(app.Result)
                        app.pausePlayback();
                        app.Drag = struct('tool','time', 'point',point, ...
                            'pixel',app.Figure.CurrentPoint, 'axes',app.CurveAxes);
                    end
                elseif app.MainTab == 2 && ~isempty(app.Result) && ~app.Stale
                    for k = 1:numel(app.DirectionAxes)
                        [inside, point] = app.pointInAxes(app.DirectionAxes(k));
                        if inside
                            app.pausePlayback();
                            app.Drag = struct('tool','time', 'point',point, ...
                                'pixel',app.Figure.CurrentPoint, 'axes',app.DirectionAxes(k));
                            return;
                        end
                    end
                end
            catch
            end
        end

        function pointerMove(app)
            if ~app.isAlive() || app.Busy || isempty(app.Drag), return; end
            try
                if strcmp(app.Drag.tool, 'navigate')
                    app.panMap(app.Drag.axes, app.Drag.point);
                    return;
                end
                if ~any(strcmp(app.Drag.tool, {'box','time'})), return; end
                origin = app.Drag.point;
                if strcmp(app.Drag.tool, 'box')
                    if ~isgraphics(app.Drag.axes) || ~isgraphics(app.BathyAxes) || ~isgraphics(app.MapAxes)
                        return;
                    end
                    current = app.clampedPoint(app.Drag.axes);
                    xx = [origin(1) current(1) current(1) origin(1) origin(1)];
                    yy = [origin(2) origin(2) current(2) current(2) origin(2)];
                    if numel(app.DragGraphic) == 2 && all(isgraphics(app.DragGraphic))
                        set(app.DragGraphic(1), 'XData',xx, 'YData',yy);
                        set(app.DragGraphic(2), 'XData',xx, 'YData',yy);
                    else
                        app.clearDragGraphic();
                        g1 = line(app.BathyAxes, xx, yy, 'Color',app.Theme.accent_hi, 'LineWidth',1.6, ...
                            'LineStyle','--', 'HitTest','off', 'PickableParts','none', 'HandleVisibility','off');
                        g2 = line(app.MapAxes, xx, yy, 'Color',app.Theme.accent_hi, 'LineWidth',1.6, ...
                            'LineStyle','--', 'HitTest','off', 'PickableParts','none', 'HandleVisibility','off');
                        app.DragGraphic = [g1 g2];
                    end
                else
                    ax = app.Drag.axes;
                    if ~isgraphics(ax), return; end
                    current = app.clampedPoint(ax);
                    xx = [origin(1) current(1) current(1) origin(1) origin(1)];
                    limits = ax.YLim;
                    yy = limits([1 1 2 2 1]);
                    if isscalar(app.DragGraphic) && isgraphics(app.DragGraphic) && isequal(app.DragGraphic.Parent, ax)
                        set(app.DragGraphic, 'XData',xx, 'YData',yy);
                    else
                        app.clearDragGraphic();
                        app.DragGraphic = line(ax, xx, yy, 'Color',app.Theme.accent_hi, 'LineWidth',1.6, ...
                            'LineStyle','--', 'HitTest','off', 'PickableParts','none', 'HandleVisibility','off');
                    end
                end
            catch
            end
        end

        function pointerUp(app)
            if ~isvalid(app), return; end
            drag = app.Drag;
            app.clearDrag();
            if isempty(drag) || ~app.isAlive() || app.Busy
                return;
            end
            app.guard(@() app.finishPointerUp(drag));
        end

        function finishPointerUp(app, drag)
            if ~app.isAlive() || ~isgraphics(drag.axes), return; end
            if strcmp(drag.tool, 'navigate')
                app.panMap(drag.axes, drag.point);
                app.updateViewBathy();
            elseif strcmp(drag.tool, 'time')
                point = app.clampedPoint(drag.axes);
                app.selectWindow(drag.point(1), point(1));
            elseif strcmp(drag.tool, 'box')
                if all(abs(app.Figure.CurrentPoint - drag.pixel) >= 5)
                    point = app.clampedPoint(drag.axes);
                    rawLon = sort([drag.point(1) point(1)]);
                    lon = wrapLongitude(rawLon);
                    if lon(2) == -180 && (lon(1) > -180 || diff(rawLon) > 0)
                        lon(2) = 180;
                    end
                    lat = sort([drag.point(2) point(2)]);
                    app.setBounds([lon lat]);
                    app.selectTool('inspect');
                end
            else
                [inside, point] = app.pointInAxes(drag.axes);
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
            inside = false;
            point = [NaN NaN];
            if ~app.isAlive() || ~isgraphics(ax), return; end
            cp = ax.CurrentPoint;
            point = cp(1,1:2);
            p = app.Figure.CurrentPoint;
            a = getpixelposition(ax, true);
            inside = all(p >= a(1:2) & p <= a(1:2)+a(3:4)) && ...
                point(1) >= ax.XLim(1) && point(1) <= ax.XLim(2) && ...
                point(2) >= ax.YLim(1) && point(2) <= ax.YLim(2);
        end

        function panMap(app, ax, origin)
            if ~app.isAlive() || ~isgraphics(ax), return; end
            cp = ax.CurrentPoint;
            shift = origin - cp(1,1:2);
            limits = clampViewportY(app.viewport() + shift([1 1 2 2]));
            app.applyViewportAll(limits);
        end

        function scrollMap(app, event)
            if ~app.isAlive() || app.Busy || app.InScroll || app.MainTab ~= 1 || ~strcmp(app.MapTool, 'navigate')
                return;
            end
            app.InScroll = true;
            resetFlag = onCleanup(@() app.clearScrollFlag());
            try
                [inside, point] = app.pointInAxes(app.MapAxes);
                if ~inside
                    [inside, point] = app.pointInAxes(app.BathyAxes);
                end
                if ~inside, return; end
                app.pausePlayback();
                anchor = point([1 1 2 2]);
                factor = 1.2^max(-10, min(10, event.VerticalScrollCount));
                limits = clampViewportY(anchor + (app.viewport() - anchor) * factor);
                span = limits([2 4]) - limits([1 3]);
                if all(span >= 1e-5 & span <= 180)
                    app.applyViewportAll(limits);
                    app.scheduleViewBathyUpdate();
                end
            catch
            end
        end

        function updateViewBathy(app)
            if ~app.isAlive() || ~strcmp(app.Settings.mode, 'gebco') || isempty(app.Bathy)
                return;
            end
            view = app.viewport();
            try
                vb = mono_reverb_map_environment('view_map', app.Settings, view);
            catch
                vb = [];
            end
            if ~app.isAlive(), return; end
            if ~isempty(vb)
                app.ViewBathy = vb;
                app.redrawMap(true);
            end
        end

        function point = clampedPoint(~, ax)
            cp = ax.CurrentPoint;
            point = max([ax.XLim(1) ax.YLim(1)], min([ax.XLim(2) ax.YLim(2)], cp(1,1:2)));
        end

        function clearDrag(app)
            if ~isvalid(app), return; end
            app.Drag = [];
            app.clearDragGraphic();
        end

        function clearDragGraphic(app)
            if ~isvalid(app), return; end
            if ~isempty(app.DragGraphic)
                valid = isgraphics(app.DragGraphic);
                if any(valid), delete(app.DragGraphic(valid)); end
            end
            app.DragGraphic = [];
        end

        function keyPress(app, event)
            if ~app.isAlive() || app.Busy, return; end
            try
                if strcmp(event.Key, 'escape')
                    app.pausePlayback();
                    app.clearDrag();
                    if isgraphics(app.BathyAxes), mono_reverb_map_plot('refresh', app.BathyAxes); end
                    if isgraphics(app.MapAxes), mono_reverb_map_plot('refresh', app.MapAxes); end
                    app.selectTool('inspect');
                end
            catch
            end
        end

        function selectTool(app, tool)
            if ~app.isAlive(), return; end
            app.MapTool = tool;
            app.setMapInteractivity();
            app.styleButtons();
            messages = struct('box','在任一地图上拖动框选显示海域', 'source','点击水域设置声源位置', ...
                'inspect','点击地图查看水深与散射单元', 'navigate','滚轮缩放，拖动平移（双图同步）');
            app.setStatus(messages.(tool));
        end

        function setMapInteractivity(app)
            for ax = [app.BathyAxes app.MapAxes]
                if isgraphics(ax)
                    disableDefaultInteractivity(ax);
                    ax.Interactions = [];
                    ax.Toolbar.Visible = 'off';
                end
            end
        end

        function limits = viewport(app)
            if isgraphics(app.MapAxes)
                limits = [app.MapAxes.XLim app.MapAxes.YLim];
            else
                limits = app.Settings.bounds_deg;
            end
        end

        function applyViewportAll(app, limits)
            if ~app.isAlive(), return; end
            for ax = [app.BathyAxes app.MapAxes]
                if isgraphics(ax)
                    ax.XLim = limits(1:2);
                    ax.YLim = limits(3:4);
                end
            end
            % 拖动期间平移现有图像，松开鼠标后再对新视野取样。
            if isempty(app.Drag)
                if isgraphics(app.BathyAxes), mono_reverb_map_plot('refresh', app.BathyAxes); end
                if isgraphics(app.MapAxes), mono_reverb_map_plot('refresh', app.MapAxes); end
            end
        end

        function setProgress(app, fraction, labelText)
            if ~app.isAlive(), return; end
            fraction = max(0, min(1, double(fraction)));
            app.ProgressFraction = fraction;
            if isgraphics(app.ProgressFill)
                if fraction <= 0
                    app.ProgressFill.Visible = 'off';
                    app.ProgressFill.Position = [0 0 0.005 1];
                else
                    app.ProgressFill.Position = [0 0 max(0.005, fraction) 1];
                    app.ProgressFill.Visible = 'on';
                end
            end
            if nargin >= 3 && ~isempty(labelText) && isgraphics(app.ProgressLabel)
                app.ProgressLabel.Text = labelText;
            end
        end

        function progress(app, completed, count)
            if ~app.isAlive() || app.CancelRequested
                error('mono:AppCancelled', '计算已取消。');
            end
            frac = 0.05 + 0.95 * (completed / max(1, count));
            pct = round(100 * frac);
            app.setProgress(frac, sprintf('%d%% · 方位 %d/%d', pct, completed, count));
            if completed == count
                app.setStatus('方位计算完成，正在生成地图和曲线');
            else
                app.setStatus('正在计算逐方位混响');
            end
            drawnow;
            if ~app.isAlive() || app.CancelRequested
                error('mono:AppCancelled', '计算已取消。');
            end
        end

        function checkCancelled(app)
            if ~app.isAlive() || app.CancelRequested
                error('mono:AppCancelled', '计算已取消。');
            end
            drawnow;
            if ~app.isAlive() || app.CancelRequested
                error('mono:AppCancelled', '计算已取消。');
            end
        end

        function pollWorkers(app, message)
            if ~app.isAlive() || app.CancelRequested
                error('mono:AppCancelled', '计算已取消。');
            end
            if ~isempty(message), app.setStatus(message); end
            drawnow;
            if ~app.isAlive() || app.CancelRequested
                error('mono:AppCancelled', '计算已取消。');
            end
        end

        function cancel(app)
            if ~isvalid(app), return; end
            app.CancelRequested = true;
            if isgraphics(app.CancelButton), app.CancelButton.Enable = 'off'; end
            app.setStatus('正在停止本次计算并释放临时文件');
        end

        function closeApp(app)
            if ~isvalid(app), return; end
            if app.Busy
                app.CloseRequested = true;
                app.cancel();
            else
                delete(app);
            end
        end

        function finishRun(app)
            if ~isvalid(app), return; end
            app.Busy = false;
            if isgraphics(app.RunButton), app.RunButton.Enable = 'on'; end
            if isgraphics(app.CancelButton), app.CancelButton.Enable = 'off'; end
            if app.isAlive()
                app.enableInputs(true);
                app.refreshButtons();
            end
            if app.CloseRequested || ~isgraphics(app.Figure)
                delete(app);
            end
        end

        function beginBusyLock(app)
            app.Busy = true;
            app.clearDrag();
            app.releaseScrollTimer();
            if isgraphics(app.RunButton), app.RunButton.Enable = 'off'; end
            app.enableInputs(false);
            app.refreshButtons();
        end

        function endBusyLock(app)
            if ~isvalid(app), return; end
            app.Busy = false;
            if isgraphics(app.RunButton), app.RunButton.Enable = 'on'; end
            if app.isAlive()
                app.enableInputs(true);
                app.refreshButtons();
            end
            if app.CloseRequested || ~isgraphics(app.Figure)
                delete(app);
            end
        end

        function refreshButtons(app)
            if ~app.isAlive(), return; end
            result = ~isempty(app.Result) && ~app.Busy;
            ready = result && ~app.Stale;
            btns = [app.SaveButton app.CsvButton app.PngButton];
            if all(isgraphics(btns)), set(btns, 'Enable',toggle(ready)); end
            if ~isempty(app.WindowFields) && all(isgraphics(app.WindowFields))
                set(app.WindowFields, 'Enable',toggle(result));
            end
            if isgraphics(app.WindowButton), app.WindowButton.Enable = toggle(result); end
            playBtns = [app.PlayButton app.FullPlayButton];
            if all(isgraphics(playBtns)), set(playBtns, 'Enable',toggle(ready)); end
            if isgraphics(app.FrameRate), app.FrameRate.Enable = toggle(ready); end
            if isgraphics(app.StopButton), app.StopButton.Enable = toggle(ready && ~isempty(app.PlayRange)); end
            if isgraphics(app.DirectionCalcButton)
                app.DirectionCalcButton.Enable = toggle(ready);
            end
        end

        function enableInputs(app, on)
            if ~app.isAlive(), return; end
            names = fieldnames(app.Inputs);
            for k = 1:numel(names)
                if isgraphics(app.Inputs.(names{k}))
                    app.Inputs.(names{k}).Enable = toggle(on);
                end
            end
            if isgraphics(app.LayerField), app.LayerField.Enable = toggle(on); end
            if ~isempty(app.DirectionAngleFields) && all(isgraphics(app.DirectionAngleFields))
                set(app.DirectionAngleFields, 'Enable',toggle(on));
            end
            if isgraphics(app.DirectionNormField), app.DirectionNormField.Enable = toggle(on); end
            if isgraphics(app.DirectionSyncYCheck), app.DirectionSyncYCheck.Enable = toggle(on); end
            if isgraphics(app.DirectionResetButton), app.DirectionResetButton.Enable = toggle(on); end
            if on, app.toggleBottomFields(); app.toggleComputationMode(); end
        end

        function toggleComputationMode(app)
            if ~app.isAlive() || ~isfield(app.Inputs, 'computation_mode') || ~isgraphics(app.Inputs.computation_mode)
                return;
            end
            analytic = strcmp(app.Settings.mode, 'flat') && strlength(string(app.Settings.ssp_file)) == 0;
            app.Inputs.computation_mode.Enable = toggle(~analytic);
        end

        function requireCurrentResult(app)
            assert(~isempty(app.Result) && ~app.Stale && ~app.Busy, '请先完成当前参数的混响计算。');
        end

        function openDialog(app)
            if ~app.isAlive() || app.Busy, return; end
            app.pausePlayback();
            [file, folder] = mapFileDialog('uigetfile', '*.mat', '打开混响结果');
            if ~app.isAlive() || app.Busy || ~ischar(file), return; end
            filename = fullfile(folder, file);
            app.beginBusyLock();
            unlock = onCleanup(@() app.endBusyLock());
            app.openResult(filename);
        end

        function exportDialog(app, kind)
            if ~app.isAlive() || app.Busy, return; end
            app.requireCurrentResult();
            app.pausePlayback();
            app.setStatus(['请选择 ' kind ' 保存位置']);
            drawnow nocallbacks;
            [file, folder] = mapFileDialog('uiputfile', ['*.' lower(kind)], ['导出 ' kind], ['reverberation.' lower(kind)]);
            if ~app.isAlive(), return; end
            if ~ischar(file)
                app.setStatus(['已取消保存 ' kind]);
                return;
            end
            if app.Busy || isempty(app.Result) || app.Stale
                return;
            end
            filename = fullfile(folder, file);
            app.beginBusyLock();
            unlock = onCleanup(@() app.endBusyLock());
            app.setStatus(['正在保存 ' kind ' · ' filename]);
            drawnow nocallbacks;
            switch kind
                case 'MAT', app.doSaveResult(filename);
                case 'CSV', app.doExportCurves(filename);
                case 'PNG', app.doExportFigure(filename);
            end
            if app.isAlive()
                app.setStatus(['已保存 ' kind ' · ' filename]);
            end
        end

        function updateDataLabel(app)
            if ~app.isAlive() || ~isgraphics(app.DataLabel), return; end
            if strcmp(app.Settings.mode, 'flat')
                app.DataLabel.Text = '地形：平底演示';
            else
                app.DataLabel.Text = '地形：GEBCO';
            end
        end

        function switchTab(app, k)
            if ~app.isAlive(), return; end
            app.SidePanels(app.SidebarTab).Visible = 'off';
            app.SidebarTab = k;
            app.SidePanels(k).Visible = 'on';
            app.styleButtons();
        end

        function setTheme(app, mode)
            if ~app.isAlive(), return; end
            app.pausePlayback();
            app.ThemeMode = mode;
            app.updateTheme();
        end

        function updateTheme(app, explicitView)
            if ~app.isAlive(), return; end
            if nargin < 2, explicitView = []; end
            app.Theme = app.styleButtons();
            app.redrawEnvironment();
            app.redrawResults(~isempty(app.Bathy), explicitView);
        end

        function theme = styleButtons(app)
            theme = app.Theme;
            if ~app.isAlive(), return; end
            activation(app.SideButtons, app.SidebarTab);
            activation(app.MainTabButtons, app.MainTab);
            activation(app.ThemeButtons, 1 + strcmp(app.ThemeMode, 'light'));
            activation(app.MapButtons, find(strcmp(app.MapTool, {'box','source','inspect','navigate'})));
            theme = mono_reverb_map_theme(app.ThemeMode, app.Figure);
        end

        function toggleBottomFields(app)
            if ~app.isAlive(), return; end
            enable = toggle(app.Inputs.useBottom.Value);
            app.Inputs.bottomSpeed.Enable = enable;
            app.Inputs.bottomDensity.Enable = enable;
            app.Inputs.bottomAtten.Enable = enable;
        end

        function guard(app, work)
            if ~isvalid(app) || ~isgraphics(app.Figure) || app.Busy, return; end
            try
                work();
            catch err
                if ~isvalid(app) || ~isgraphics(app.Figure)
                    return;
                end
                app.setStatus(err.message);
                if strcmp(app.Figure.Visible, 'on')
                    uialert(app.Figure, err.message, '海域混响地图');
                else
                    rethrow(err);
                end
            end
        end

        function setStatus(app, message)
            if ~app.isAlive() || ~isgraphics(app.StatusLabel), return; end
            app.StatusLabel.Text = message;
            app.StatusLabel.Tooltip = message;
        end

        function g = sidebarGrid(app, parent, rows)
            g = app.grid(parent, [num2cell(rows) {'1x'}], {162,'1x'}, 'panel');
            g.Scrollable = 'on';
            g.RowSpacing = 5;
        end

        function g = grid(~, parent, rows, columns, role)
            g = uigridlayout(parent, [numel(rows) numel(columns)], 'RowHeight',rows, ...
                'ColumnWidth',columns, 'Padding',[8 6 8 6], 'RowSpacing',5, 'ColumnSpacing',6, ...
                'UserData',struct('ThemeRole',role));
        end

        function heading(~, parent, row, titleText, columns)
            if nargin < 5, columns = [1 2]; end
            label = uilabel(parent, 'Text',titleText, 'FontSize',15, 'FontWeight','bold', ...
                'UserData',struct('ThemeRole','accent2'));
            label.Layout.Row = row;
            label.Layout.Column = columns;
        end

        function label = labelFor(~, g, row, titleText)
            label = uilabel(g, 'Text',titleText, 'FontSize',14);
            label.Layout.Row = row; label.Layout.Column = 1;
        end

        function number(app, g, row, titleText, key, limits, callback)
            app.labelFor(g, row, titleText);
            field = uieditfield(g, 'numeric', 'FontSize',14, 'Limits',limits, 'Value',max(0, limits(1)));
            field.Layout.Row = row; field.Layout.Column = 2;
            if any(strcmp(key, {'west','east','south','north','longitude','latitude'}))
                field.ValueDisplayFormat = '%.5f';
            end
            if ~isempty(callback), field.ValueChangedFcn = @(~,~) app.guard(callback); end
            app.Inputs.(key) = field;
        end

        function dropdown(app, g, row, titleText, key, items, data, callback)
            app.labelFor(g, row, titleText);
            if all(cellfun(@isnumeric, data)), data = cell2mat(data); end
            f = uidropdown(g, 'FontSize',14, 'Items',items, 'ItemsData',data, ...
                'ValueChangedFcn',@(~,~) app.guard(callback));
            f.Layout.Row = row; f.Layout.Column = 2;
            app.Inputs.(key) = f;
        end

        function pathField(app, g, row, titleText, key, kind)
            app.labelFor(g, row, titleText);
            child = app.grid(g, {'1x'}, {'1x',38}, 'panel');
            child.Layout.Row = row; child.Layout.Column = 2; child.Padding = [0 0 0 0];
            child.ColumnSpacing = 3;
            app.Inputs.(key) = uieditfield(child, 'text', 'FontSize',14, ...
                'ValueChangedFcn',@(~,~) app.guard(@() app.editInputs()));
            b = app.button(child, '…', @() app.browsePath(key, kind));
            b.Tooltip = ['选择' titleText];
        end

        function browsePath(app, key, kind)
            if ~app.isAlive() || app.Busy, return; end
            switch kind
                case 'folder'
                    selection = mapFileDialog('uigetdir', app.Inputs.(key).Value);
                case 'profile'
                    [file, folder] = mapFileDialog('uigetfile', {'*.txt;*.csv;*.dat','两列无表头的声速剖面'}, '选择自备剖面');
                    selection = fileSelection(file, folder);
                case 'netcdf'
                    [file, folder] = mapFileDialog('uigetfile', '*.nc', '选择离线地形文件');
                    selection = fileSelection(file, folder);
                otherwise
                    [file, folder] = mapFileDialog('uigetfile', {'*.exe;*','Bellhop 可执行文件'}, '选择 Bellhop');
                    selection = fileSelection(file, folder);
            end
            if ~app.isAlive() || app.Busy || ~ischar(selection), return; end
            if ~isfield(app.Inputs, key) || ~isgraphics(app.Inputs.(key)), return; end
            app.Inputs.(key).Value = selection;
            app.editInputs();
        end

        function b = button(app, parent, text, callback)
            b = uibutton(parent, 'Text',text, 'FontSize',14, ...
                'ButtonPushedFcn',@(~,~) app.guard(callback));
        end

        function keys = optionInputs(~)
            keys = {'CenterFrequencyHz','PulseDurationS','ReverberationTimeStepS', ...
                'ReverberationSurfaceMuDb','ReverberationBottomMuDb','ReverberationBottomRoughness'};
        end
    end
end

function indices = windowIndices(edges, startTime, endTime)
    % 播放与静态时窗使用相同的左右边界规则，末帧可以短于标称步长。
    validateattributes([startTime endTime], {'numeric'}, {'real','finite','numel',2});
    times = sort(max(edges(1), min(edges(end), [startTime endTime])));
    tol = 32 * eps(max(1, edges(end)));
    first = find(edges(1:end-1) <= times(1) + tol, 1, 'last');
    last = first;
    if times(2) - times(1) > tol
        last = max(first, find(edges(1:end-1) < times(2) - tol, 1, 'last'));
    end
    indices = [first last];
end

function varargout = mapFileDialog(name, varargin)
    % 其他工程的测试替身可能遮蔽系统对话框，直接返回“取消”。
    % 只在有冲突时临时调整优先级，取消、报错和成功返回都恢复用户路径。
    if ~isdeployed
        toolbox = fullfile(matlabroot, 'toolbox', 'matlab', 'uitools');
        if ~strcmpi(fileparts(which(name)), toolbox)
            oldPath = path;
            restore = onCleanup(@() path(oldPath));
            addpath(toolbox, '-begin');
            assert(strcmpi(fileparts(which(name)), toolbox), ...
                'mono:DialogShadowed', '系统文件选择框 %s 仍被 %s 遮蔽，请检查当前目录。', name, which(name));
        end
    end
    [varargout{1:nargout}] = feval(name, varargin{:});
end

function removePartialSnapshot(filename)
    if isfile(filename), delete(filename); end
end

function removeEmptyDir(folder)
    try
        if isfolder(folder)
            entries = dir(folder);
            names = {entries.name};
            if all(ismember(names, {'.','..'}))
                rmdir(folder);
            end
        end
    catch
    end
end

function deleteFigureIfValid(fig)
    if isgraphics(fig)
        delete(fig);
    end
end

function stopAndDeleteTimer(t)
    if ~isempty(t) && isvalid(t)
        try stop(t); catch, end
        try delete(t); catch, end
    end
end

function a = normalizeAngle(a)
    a = mod(double(a), 360);
    a(a >= 360 | a < 0) = 0;
end

function limits = clampViewportY(limits)
    yMin = -89.9;
    yMax = 89.9;
    maxSpan = yMax - yMin;
    span = limits(4) - limits(3);
    if ~isfinite(span) || span <= 0
        return;
    end
    if span >= maxSpan
        limits(3:4) = [yMin yMax];
    elseif limits(3) < yMin
        limits(3:4) = [yMin, yMin + span];
    elseif limits(4) > yMax
        limits(3:4) = [yMax - span, yMax];
    end
end

function selection = fileSelection(file, folder)
    selection = file;
    if ischar(file), selection = fullfile(folder, file); end
end

function longitude = wrapLongitude(longitude)
    outside = longitude < -180 | longitude > 180;
    longitude(outside) = mod(longitude(outside) + 180, 360) - 180;
end

function lon = wrapForView(lon, bounds)
    center = mean(bounds(1:2));
    lon = center + mod(lon - center + 180, 360) - 180;
end

function key = envPreviewKey(s)
    key = {s.mode, s.longitude, s.latitude, s.gebco_file, s.database_root, s.woa_period, ...
        s.ssp_file, s.bottom_override, s.flat_depth_m, s.flat_speed_mps, ...
        s.options.BottomSoundSpeedMps, s.options.BottomDensityGcm3, s.options.BottomAttenuationDbPerWavelength};
end

function out = stripIgnoredFields(s, ignored)
    present = ignored(isfield(s, ignored));
    out = rmfield(s, present);
end

function d = angularDiffDeg(a, b)
    d = abs(mod(a - b + 180, 360) - 180);
end

function p = dbToLinearPower(db)
    p = zeros(size(db));
    pos = isfinite(db);
    p(pos) = 10.^(db(pos) / 10);
    p(isnan(db)) = NaN;
end

function db = linearPowerToDb(p)
    db = -Inf(size(p));
    pos = isfinite(p) & p > 0;
    db(pos) = 10 * log10(p(pos));
    db(isnan(p)) = NaN;
end

function tot = sumDbPair(a, b)
    pa = dbToLinearPower(a);
    pb = dbToLinearPower(b);
    tot = linearPowerToDb(pa + pb);
end

function name = compassName(angle)
    theta = normalizeAngle(angle);
    if angularDiffDeg(theta, 0) <= 1e-6
        name = '正北';
    elseif angularDiffDeg(theta, 90) <= 1e-6
        name = '正东';
    elseif angularDiffDeg(theta, 180) <= 1e-6
        name = '正南';
    elseif angularDiffDeg(theta, 270) <= 1e-6
        name = '正西';
    else
        name = '';
    end
end

function textOut = compactLabel(textIn, maxChars)
    s = char(string(textIn));
    if numel(s) <= maxChars
        textOut = s;
    else
        textOut = [s(1:maxChars-1) '…'];
    end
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
