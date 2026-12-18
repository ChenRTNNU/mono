function validate_seven_optimizations(screenshot_dir)
%VALIDATE_SEVEN_OPTIMIZATIONS 全面验证单声源海域混响地图 App 的 7 项优化并导出全窗口截图。
    root = fileparts(fileparts(mfilename('fullpath')));
    if nargin < 1 || isempty(screenshot_dir)
        screenshot_dir = fullfile(tempdir, 'mono_seven_opt_screenshots');
    end
    if ~isfolder(screenshot_dir), mkdir(screenshot_dir); end

    out = tempname;
    mkdir(out);
    cleanOut = onCleanup(@() safeRmdir(out));

    oldPath = path;
    restorePath = onCleanup(@() path(oldPath));
    addpath(root, fullfile(root, 'validation'), fullfile(root, 'Mono_Rev_code_physical'), '-begin');

    %% 1. Req 1, Req 2, Req 3, Req 5, Req 7: GEBCO 默认启动、双图联动、50 km 自动同步、右侧 SSP/底质面板
    fprintf('=== [1] GEBCO 默认启动、双图布局与联动、50 km 自动同步、SSP 面板 ===\n');
    app = mono_reverb_map_app('gebco', 'off');
    cleanApp = onCleanup(@() closeIfValid(app));

    % Req 1: 默认 GEBCO 范围与声源
    assert(isequal(app.Settings.bounds_deg, [105 122 4 23]), ...
        '默认 GEBCO bounds_deg 应为 [105 122 4 23]，实际为 %s', mat2str(app.Settings.bounds_deg));
    assert(abs(app.Settings.longitude - 112) < 1e-12 && abs(app.Settings.latitude - 15) < 1e-12, ...
        '默认 GEBCO 声源应为 (112, 15)');
    assert(app.Settings.source_level_db == 200, ...
        '默认 source_level_db 应为 200，实际为 %g', app.Settings.source_level_db);
    slField = findobj(app.Figure, 'Tag', 'SourceLevelField');
    assert(isscalar(slField) && slField.Value == 200, 'SourceLevelField 默认值应为 200');

    bathyAx = findobj(app.Figure, 'Tag', 'BathyMap');
    mapAx = findobj(app.Figure, 'Tag', 'ReverbMap');
    sspAx = findobj(app.Figure, 'Tag', 'SspAxes');
    curveAx = findobj(app.Figure, 'Tag', 'ReverbCurves');
    envPanel = findobj(app.Figure, 'Tag', 'EnvDisplayPanel');
    assert(isscalar(bathyAx) && isscalar(mapAx) && isscalar(sspAx) && isscalar(curveAx) && isscalar(envPanel));

    % 初始未计算状态进度条检查 (Req 6)
    progTrack = findobj(app.Figure, 'Tag', 'ProgressTrack');
    progFill = findobj(app.Figure, 'Tag', 'ProgressFill');
    progLabel = findobj(app.Figure, 'Tag', 'ProgressLabel');
    assert(isscalar(progTrack) && isscalar(progFill) && isscalar(progLabel));
    assert(strcmp(progFill.Visible, 'off'), '初始状态 ProgressFill 应隐藏');

    % Req 5: 字号检查（所有坐标轴 >= 13，所有控件 >= 14）
    verifyFontSizes(app.Figure);

    % 验证网格列顺序（左 BathyAxes、中 MapAxes、右 EnvDisplayPanel）
    assert(bathyAx.Layout.Column < mapAx.Layout.Column && mapAx.Layout.Column < envPanel.Layout.Column, ...
        '三列布局顺序应为 BathyAxes < MapAxes < EnvDisplayPanel');

    % 显示窗口并等待 uifigure WebView 网格布局就绪，再检查真实像素位置并截南海默认启动图
    app.Figure.Visible = 'on';
    tLay = tic;
    bathyPos = getpixelposition(bathyAx, true);
    mapPos = getpixelposition(mapAx, true);
    sspPos = getpixelposition(sspAx, true);
    envPos = getpixelposition(envPanel, true);
    while (mapPos(1) <= bathyPos(1) || sspPos(1) <= mapPos(1)) && toc(tLay) < 6
        drawnow;
        pause(0.15);
        bathyPos = getpixelposition(bathyAx, true);
        mapPos = getpixelposition(mapAx, true);
        sspPos = getpixelposition(sspAx, true);
        envPos = getpixelposition(envPanel, true);
    end
    drawnow;
    pause(0.4);
    fprintf('POSITIONS bathy=%s map=%s ssp=%s envPanel=%s\n', ...
        mat2str(round(bathyPos)), mat2str(round(mapPos)), mat2str(round(sspPos)), mat2str(round(envPos)));
    assert(bathyPos(1) + bathyPos(3) <= mapPos(1) + 20 && bathyPos(1) < mapPos(1), ...
        'BathyAxes 应位于 MapAxes 左侧');
    assert(sspPos(1) > mapPos(1) && envPos(1) >= mapPos(1) + mapPos(3) - 20, ...
        'SspAxes 和底质参数面板应位于 MapAxes 右侧');

    % Req 3: 启动即自动填充 SSP 与底质参数
    assert(~isempty(app.Environment) && isfield(app.Environment, 'ssp_m_mps') && size(app.Environment.ssp_m_mps, 1) >= 2, ...
        '启动时应自动填充 app.Environment.ssp_m_mps');
    sspLines = findobj(sspAx, 'Type', 'Line');
    assert(numel(sspLines) >= 2, 'SspAxes 启动时应绘制声速剖面及收发深度线');
    envLabels = findall(envPanel, 'Type', 'uilabel');
    envTexts = string({envLabels.Text});
    assert(any(contains(envTexts, 'm/s')) && any(contains(envTexts, 'g/cm')), ...
        '底质参数面板应已自动填充声速和密度参数');
    assert(~any(envTexts == "待读取"), '底质参数不应仍为待读取');

    % 导出南海默认启动截图（暗色）
    scsShot = fullfile(screenshot_dir, 'tab1_scs_startup_dark.png');
    exportapp(app.Figure, scsShot);
    assert(isfile(scsShot));

    % 验证 BathyRaster 与双图初始视口/声源星标同步
    bathyImg = findobj(bathyAx, 'Tag', 'BathyRaster');
    assert(isscalar(bathyImg) && strcmp(bathyImg.Visible, 'on'));
    assert(isequal(bathyAx.XLim, mapAx.XLim) && isequal(bathyAx.YLim, mapAx.YLim));
    srcB = findobj(bathyAx, 'Tag', 'SourceMarker');
    srcM = findobj(mapAx, 'Tag', 'SourceMarker');
    assert(isscalar(srcB) && isscalar(srcM));
    assert(abs(srcB.XData - 112) < 1e-9 && abs(srcB.YData - 15) < 1e-9);
    assert(abs(srcM.XData - 112) < 1e-9 && abs(srcM.YData - 15) < 1e-9);

    % Req 1: 测试双图点查同步（无 Result 时亦显示光标水深与同步 InspectMarker）
    q0 = app.inspect(15.2, 112.5);
    assert(isfinite(q0.cursor_depth_m) && q0.cursor_depth_m > 0, '无 Result 时点查应返回有效水深');
    mkB = findobj(bathyAx, 'Tag', 'InspectMarker');
    mkM = findobj(mapAx, 'Tag', 'InspectMarker');
    assert(isscalar(mkB) && isscalar(mkM), '点查后双图均应绘制 InspectMarker');
    assert(abs(mkB.XData - mkM.XData) < 1e-10 && abs(mkB.YData - mkM.YData) < 1e-10, ...
        '双图 InspectMarker 位置必须一致');

    % Req 1: 测试双图工具栏按钮、视野设置、缩放刷新与还原视图同步
    btnNav = findobj(app.Figure, 'Type', 'uibutton', 'Text', '缩放平移');
    btnReset = findobj(app.Figure, 'Type', 'uibutton', 'Text', '还原视图');
    btnBox = findobj(app.Figure, 'Type', 'uibutton', 'Text', '框选海域');
    btnSrc = findobj(app.Figure, 'Type', 'uibutton', 'Text', '点选声源');
    assert(isscalar(btnNav) && isscalar(btnReset) && isscalar(btnBox) && isscalar(btnSrc));
    assert(~isempty(app.Figure.WindowButtonDownFcn) && ~isempty(app.Figure.WindowButtonMotionFcn) && ...
        ~isempty(app.Figure.WindowButtonUpFcn) && ~isempty(app.Figure.WindowScrollWheelFcn));

    % 激活各地图工具按钮并确认交互状态正常
    btnNav.ButtonPushedFcn(btnNav, []);
    btnBox.ButtonPushedFcn(btnBox, []);
    btnSrc.ButtonPushedFcn(btnSrc, []);

    % 模拟缩放视口并验证 BathyRaster / MapAxes 同步刷新与 view_map 高分水深读取，以及「还原视图」同步还原双图
    zoomView = [110.5 113.5 13.5 16.5];
    bathyAx.XLim = zoomView(1:2); bathyAx.YLim = zoomView(3:4);
    mapAx.XLim = zoomView(1:2); mapAx.YLim = zoomView(3:4);
    mono_reverb_map_plot('refresh', bathyAx);
    mono_reverb_map_plot('refresh', mapAx);
    vb = mono_reverb_map_environment('view_map', app.Settings, zoomView);
    assert(~isempty(vb) && max(abs(vb.bounds_deg - zoomView)) < 0.05, 'view_map 应返回缩放区域的局部高分辨率水深');
    assert(max(abs([bathyAx.XLim bathyAx.YLim] - zoomView)) < 1e-10);
    assert(max(abs([mapAx.XLim mapAx.YLim] - zoomView)) < 1e-10);

    % 还原视图按钮同步恢复双图至 bounds_deg
    btnReset.ButtonPushedFcn(btnReset, []);
    drawnow;
    assert(max(abs([bathyAx.XLim bathyAx.YLim] - [105 122 4 23])) < 1e-9, '还原视图后 BathyAxes 应回到 bounds_deg');
    assert(max(abs([mapAx.XLim mapAx.YLim] - [105 122 4 23])) < 1e-9, '还原视图后 MapAxes 应回到 bounds_deg');

    % 通过 setBounds（与框选海域相同路径）验证双图同步更新
    app.setBounds([110 115 12 17]);
    drawnow;
    assert(max(abs(app.Settings.bounds_deg - [110 115 12 17])) < 1e-9, 'setBounds 后应更新 bounds_deg');
    assert(max(abs([bathyAx.XLim bathyAx.YLim] - [110 115 12 17])) < 1e-9);
    assert(max(abs([mapAx.XLim mapAx.YLim] - [110 115 12 17])) < 1e-9);

    % 验证 Escape 键可干净退出并刷新双图
    app.Figure.WindowKeyPressFcn(app.Figure, struct('Key', 'escape'));

    % 视野内移动声源：保持当前视野范围不变，双图星标更新
    prevDepth = app.Environment.source_depth_m;
    app.setSource(113.0, 14.5);
    assert(max(abs(app.Settings.bounds_deg - [110 115 12 17])) < 1e-9, '视野内移动声源不应重置 bounds_deg');
    srcB = findobj(bathyAx, 'Tag', 'SourceMarker');
    srcM = findobj(mapAx, 'Tag', 'SourceMarker');
    assert(abs(srcB.XData - 113.0) < 1e-9 && abs(srcM.XData - 113.0) < 1e-9);
    assert(abs(app.Environment.source_depth_m - prevDepth) > 1e-3, '声源移动后应自动刷新环境水深与剖面');

    % Req 2: 声源移出当前视野（(126, 26) 在冲绳海槽/东海）立即自动同步至 50 km 半径
    app.setSource(126.0, 26.0);
    drawnow;
    b50 = app.Settings.bounds_deg;
    assert(max(abs([bathyAx.XLim bathyAx.YLim] - b50)) < 1e-9, '50 km 自动同步后左图应匹配新 bounds_deg');
    assert(max(abs([mapAx.XLim mapAx.YLim] - b50)) < 1e-9, '50 km 自动同步后右图应匹配新 bounds_deg');
    [halfEW, halfNS] = verifyRadius50Km(126.0, 26.0, b50);
    fprintf('REQ2_OUTSIDE_FULL_SYNC lon=126 lat=26 halfEW=%.3f km halfNS=%.3f km bounds=%s\n', ...
        halfEW, halfNS, mat2str(b50, 6));

    % Req 2 Case B: 在放大后的窄视口内再将声源移出缩放视口，也应立即同步至 50 km
    narrowView = [125.95 126.05 25.95 26.05];
    bathyAx.XLim = narrowView(1:2); bathyAx.YLim = narrowView(3:4);
    mapAx.XLim = narrowView(1:2); mapAx.YLim = narrowView(3:4);
    app.setSource(126.25, 26.15);
    drawnow;
    b50b = app.Settings.bounds_deg;
    assert(max(abs([bathyAx.XLim bathyAx.YLim] - b50b)) < 1e-9);
    assert(max(abs([mapAx.XLim mapAx.YLim] - b50b)) < 1e-9);
    [halfEWb, halfNSb] = verifyRadius50Km(126.25, 26.15, b50b);
    fprintf('REQ2_OUTSIDE_ZOOM_SYNC lon=126.25 lat=26.15 halfEW=%.3f km halfNS=%.3f km\n', halfEWb, halfNSb);

    app.Figure.Visible = 'off';
    delete(app);
    fprintf('REQ1_REQ2_REQ3_GEBCO_PASS\n');

    %% 2. Req 4, Req 6, Req 7: 真实平底计算进度条监控 + SL 实时切换 + CSV 导出 + 4方向曲线精确重算
    fprintf('=== [2] 平底实算进度条、SL 实时刷新、CSV 导出、单方位精确重算 ===\n');
    sFlat = mono_reverb_map_environment('defaults', 'flat');
    sFlat.bearing_count = 8;
    sFlat.duration_s = 2.5;
    sFlat.display_window_s = 0.25;
    sFlat.options.PulseDurationS = 0.05;
    appFlat = mono_reverb_map_app(sFlat, 'off');
    cleanFlat = onCleanup(@() closeIfValid(appFlat));

    assert(appFlat.Settings.source_level_db == 200);
    assert(isequal(appFlat.DirectionAngles, [0 90 180 270]));
    assert(strcmp(appFlat.DirectionNorm, 'profile'));

    % Req 6: 使用高频定时器在 run 的 drawnow 期间实时采样进度条与标签变化
    progFillF = findobj(appFlat.Figure, 'Tag', 'ProgressFill');
    progLabelF = findobj(appFlat.Figure, 'Tag', 'ProgressLabel');
    seenFracs = [];
    probeTimer = timer('ExecutionMode', 'fixedRate', 'Period', 0.01, ...
        'BusyMode', 'drop', 'TimerFcn', @(~,~) recordProgress());
    stopProbe = onCleanup(@() deleteTimerIfValid(probeTimer));
    start(probeTimer);
    appFlat.run(fullfile(out, 'flat_run'));
    clear stopProbe;

    assert(any(seenFracs > 0 & seenFracs < 1), ...
        '计算过程中应记录到中间进度 (0 < frac < 1)，实际记录: %s', mat2str(seenFracs));
    assert(strcmp(progFillF.Visible, 'on') && abs(progFillF.Position(3) - 1) < 1e-9, ...
        '计算完成后 ProgressFill.Position(3) 应为 1');
    assert(contains(progLabelF.Text, '100%'), ...
        '计算完成后 ProgressLabel 应包含 100%%，实际为 %s', progLabelF.Text);
    fprintf('REQ6_PROGRESS_PASS intermediate_samples=%d final_label="%s"\n', ...
        nnz(seenFracs > 0 & seenFracs < 1), progLabelF.Text);

    % Req 7: 声源级 200 -> 220 -> 0 实时切换验证（Stale=false，地图 CLim / 点查 / 全向曲线 / 4方向曲线精确平移）
    mapAxF = findobj(appFlat.Figure, 'Tag', 'ReverbMap');
    curveAxF = findobj(appFlat.Figure, 'Tag', 'ReverbCurves');
    dirAxesF = arrayfun(@(k) findobj(appFlat.Figure, 'Tag', sprintf('DirectionAxes%d', k)), 1:4);

    appFlat.selectWindow(1.0, 1.5);
    q200 = appFlat.inspect(sFlat.latitude + 0.005, sFlat.longitude + 0.005);
    assert(strcmp(q200.status, 'cell') && isfinite(q200.total_db) && q200.source_level_db == 200);
    clim200 = mapAxF.CLim;
    omni200 = getStairY(curveAxF);
    dir200 = arrayfun(@(ax) getStairY(ax), dirAxesF, 'UniformOutput', false);

    % 通过 UI 控件把 SL 改为 220
    slFieldF = findobj(appFlat.Figure, 'Tag', 'SourceLevelField');
    slFieldF.Value = 220;
    slFieldF.ValueChangedFcn(slFieldF, []);
    assert(~appFlat.Stale, '修改声源级不应导致 Stale=true');
    assert(appFlat.Settings.source_level_db == 220);
    q220 = appFlat.Readout;
    assert(q220.source_level_db == 220);
    assert(abs(q220.total_power - q200.total_power) < 1e-15, '线性功率 *_power 不应随 SL 改变');
    assert(max(abs(mapAxF.CLim - (clim200 + 20))) < 1e-10, 'MapAxes.CLim 应精确平移 +20 dB');
    assertDbShift(q220.surface_db, q200.surface_db, 20, 'inspect.surface_db (+20)');
    assertDbShift(q220.bottom_db, q200.bottom_db, 20, 'inspect.bottom_db (+20)');
    assertDbShift(q220.total_db, q200.total_db, 20, 'inspect.total_db (+20)');
    assertDbShift(getStairY(curveAxF), omni200, 20, 'CurveAxes (+20)');
    for k = 1:4
        assertDbShift(getStairY(dirAxesF(k)), dir200{k}, 20, sprintf('DirectionAxes%d (+20)', k));
    end

    % 切换 SL 为 0
    appFlat.setSourceLevel(0);
    assert(~appFlat.Stale);
    q0sl = appFlat.Readout;
    assert(q0sl.source_level_db == 0);
    assert(max(abs(mapAxF.CLim - (clim200 - 200))) < 1e-10, 'MapAxes.CLim 应精确平移 -200 dB');
    assertDbShift(q0sl.total_db, q200.total_db, -200, 'inspect.total_db (-200)');
    assertDbShift(getStairY(curveAxF), omni200, -200, 'CurveAxes (-200)');
    for k = 1:4
        assertDbShift(getStairY(dirAxesF(k)), dir200{k}, -200, sprintf('DirectionAxes%d (-200)', k));
    end
    assert(strcmp(curveAxF.YLabel.String, '混响级 (dB)'), 'SL=0 时全向曲线纵轴应为 混响级 (dB)');

    % 切回 SL=200 并导出 CSV 核对 *_relative_db、source_level_db、*_rl_db
    appFlat.setSourceLevel(200);
    assert(contains(curveAxF.YLabel.String, 'μPa'), 'SL=200 时全向曲线纵轴应含 dB re 1 μPa');
    csvPath = fullfile(out, 'sl_curves.csv');
    appFlat.exportCurves(csvPath);
    tbl = readtable(csvPath);
    reqCols = {'time_s','surface_relative_db','bottom_relative_db','total_relative_db', ...
        'source_level_db','surface_rl_db','bottom_rl_db','total_rl_db'};
    assert(all(ismember(reqCols, tbl.Properties.VariableNames)), 'CSV 缺少声源级导出列');
    assert(all(tbl.source_level_db == 200));
    finS = isfinite(tbl.surface_relative_db);
    finB = isfinite(tbl.bottom_relative_db);
    finT = isfinite(tbl.total_relative_db);
    assert(max(abs(tbl.surface_rl_db(finS) - (tbl.surface_relative_db(finS) + 200))) < 1e-9);
    assert(max(abs(tbl.bottom_rl_db(finB) - (tbl.bottom_relative_db(finB) + 200))) < 1e-9);
    assert(max(abs(tbl.total_rl_db(finT) - (tbl.total_relative_db(finT) + 200))) < 1e-9);
    fprintf('REQ7_SOURCE_LEVEL_AND_CSV_PASS\n');

    % 测试平底模式下 computeCustomDirections() 单方位精确计算
    appFlat.setMainTab(2);
    appFlat.setDirectionAngles([0 37 180 270]);
    assert(isempty(appFlat.CustomDirections));
    appFlat.computeCustomDirections(fullfile(out, 'flat_custom_dir'));
    assert(numel(appFlat.CustomDirections) == 1 && abs(appFlat.CustomDirections(1).angle_deg - 37) < 1e-9);
    assert(contains(progLabelF.Text, '100%'));

    % 测试 exportFigure 对 Tab 1 和 Tab 2 均有效
    pngTab2 = fullfile(out, 'export_tab2.png');
    appFlat.exportFigure(pngTab2);
    im2 = imfinfo(pngTab2);
    assert(im2.Width > 800 && im2.Height > 500);
    appFlat.setMainTab(1);
    pngTab1 = fullfile(out, 'export_tab1.png');
    appFlat.exportFigure(pngTab1);
    im1 = imfinfo(pngTab1);
    assert(im1.Width > 800 && im1.Height > 500);

    % 参数变更后进度条回到待重算状态
    appFlat.setSource(sFlat.longitude + 0.001, sFlat.latitude);
    assert(appFlat.Stale && strcmp(progFillF.Visible, 'off') && strcmp(progLabelF.Text, '待重算'));
    delete(appFlat);

    %% 3. Req 4 & Req 5 & Backward Compat: 真实 GEBCO 非对称 24 方位快照，验证插值/口径/重算/全窗口暗亮截图
    fprintf('=== [3] 真实 GEBCO 24 方位快照：兼容加载、线性功率插值、profile/sector 口径、Bellhop 单算、全窗口截图 ===\n');
    snapshot = fullfile(root, 'validation', 'save_112_15_100', 'map_112E_15N_100m_quick.mat');
    assert(isfile(snapshot), '找不到实海快照 %s', snapshot);

    appGeo = mono_reverb_map_app('flat', 'off');
    cleanGeo = onCleanup(@() closeIfValid(appGeo));
    appGeo.openResult(snapshot);

    % 旧 MAT 兼容默认 SL=200，进度条 100%
    assert(appGeo.Settings.source_level_db == 200, '旧 MAT 打开后应默认 source_level_db == 200');
    assert(~appGeo.Stale);
    progFillG = findobj(appGeo.Figure, 'Tag', 'ProgressFill');
    progLabelG = findobj(appGeo.Figure, 'Tag', 'ProgressLabel');
    assert(strcmp(progFillG.Visible, 'on') && abs(progFillG.Position(3) - 1) < 1e-9);
    assert(contains(progLabelG.Text, '100%'));

    % 选一个有清晰信号的时间窗并点查一个有效海域单元，用于美观真实截图
    appGeo.selectWindow(7.0, 7.5);
    appGeo.inspect(appGeo.Settings.latitude + 0.02, appGeo.Settings.longitude + 0.03);

    % 全窗口 Tab 1 深色截图
    appGeo.Figure.Visible = 'on';
    appGeo.setMainTab(1);
    drawnow;
    pause(0.8);
    tab1DarkShot = fullfile(screenshot_dir, 'tab1_map_dark.png');
    exportapp(appGeo.Figure, tab1DarkShot);
    assert(isfile(tab1DarkShot));

    % Req 4: 切换到 Tab 2「方向混响曲线」验证默认 [0 90 180 270]、非对称线性功率插值、352° 跨 0° 环绕插值、profile vs sector
    appGeo.setMainTab(2);
    drawnow;
    assert(appGeo.MainTab == 2);
    assert(isequal(appGeo.DirectionAngles, [0 90 180 270]));
    dirAxesG = arrayfun(@(k) findobj(appGeo.Figure, 'Tag', sprintf('DirectionAxes%d', k)), 1:4);
    dirFieldsG = arrayfun(@(k) findobj(appGeo.Figure, 'Tag', sprintf('DirectionAngle%d', k)), 1:4);
    assert(isequal([dirFieldsG.Value], [0 90 180 270]));

    % 测试 UI 控件修改角度为 [0 37 180 352]
    dirFieldsG(2).Value = 37;
    dirFieldsG(2).ValueChangedFcn(dirFieldsG(2), []);
    dirFieldsG(4).Value = 352;
    dirFieldsG(4).ValueChangedFcn(dirFieldsG(4), []);
    assert(isequal(appGeo.DirectionAngles, [0 37 180 352]));

    % 精确核对 37°（位于 30° 与 45° 之间，权重 w = 7/15）与 352°（位于 345° 与 0° 之间，权重 w = 7/15）的线性功率插值
    sl = appGeo.Settings.source_level_db;
    verifyInterpolatedDirection(appGeo.Result, dirAxesG(2), 37, sl, 0);
    verifyInterpolatedDirection(appGeo.Result, dirAxesG(4), 352, sl, 0);

    % 核对 profile vs sector 精确差值 10*log10(N)
    N = numel(appGeo.Result.azimuth_deg);
    profY = arrayfun(@(ax) getStairY(ax), dirAxesG, 'UniformOutput', false);
    normDD = findobj(appGeo.Figure, 'Tag', 'DirectionNorm');
    normDD.Value = 'sector';
    normDD.ValueChangedFcn(normDD, []);
    assert(strcmp(appGeo.DirectionNorm, 'sector'));
    deltaSector = -10 * log10(N);
    for k = 1:4
        assertDbShift(getStairY(dirAxesG(k)), profY{k}, deltaSector, ...
            sprintf('DirectionAxes%d profile->sector', k));
    end
    appGeo.setDirectionNorm('profile');
    for k = 1:4
        assertDbShift(getStairY(dirAxesG(k)), profY{k}, 0, ...
            sprintf('DirectionAxes%d sector->profile', k));
    end

    % 验证统一纵坐标开关
    syncYCheck = findobj(appGeo.Figure, 'Tag', 'DirectionSyncY');
    assert(syncYCheck.Value == true);
    yl1 = dirAxesG(1).YLim;
    for k = 2:4
        assert(max(abs(dirAxesG(k).YLim - yl1)) < 1e-10, '统一纵坐标开启时 4 图 YLim 必须一致');
    end

    % 将 4 个角改为 [0 37 180 270] 并测试真实 Bellhop 单方位精确重算 computeCustomDirections()
    appGeo.setDirectionAngles([0 37 180 270]);
    drawnow;
    pause(0.5);
    tab2DarkShot = fullfile(screenshot_dir, 'tab2_directions_dark.png');
    exportapp(appGeo.Figure, tab2DarkShot);
    assert(isfile(tab2DarkShot));

    % 截完插值态后再真实调用 Bellhop 单方位精确重算 37°
    tCalc = tic;
    appGeo.computeCustomDirections(fullfile(out, 'geo_custom_dir'));
    fprintf('REQ4_BELLHOP_CUSTOM_DIR_PASS angle=37 elapsed=%.2fs\n', toc(tCalc));
    assert(numel(appGeo.CustomDirections) == 1 && abs(appGeo.CustomDirections(1).angle_deg - 37) < 1e-9);
    entry37 = appGeo.CustomDirections(1);
    plotted37 = getStairY(dirAxesG(2));
    expected37 = [entry37.surface_relative_db(:), entry37.bottom_relative_db(:), entry37.total_relative_db(:)] + sl;
    expected37 = [expected37; expected37(end, :)];
    assertDbShift(plotted37, expected37, 0, 'DirectionAxes2 Bellhop 精确单算 37°');

    % 测试重置按钮恢复 [0 90 180 270]
    resetDirBtn = findobj(appGeo.Figure, 'Tag', 'DirectionResetButton');
    resetDirBtn.ButtonPushedFcn(resetDirBtn, []);
    assert(isequal(appGeo.DirectionAngles, [0 90 180 270]));

    % 切回 Tab 1 并切换浅色主题，核对 SspAxes 图例底色非深色，并截取全窗口浅色图
    appGeo.setMainTab(1);
    btnLight = findobj(appGeo.Figure, 'Type', 'uibutton', 'Text', '浅色');
    btnLight.ButtonPushedFcn(btnLight, []);
    drawnow;
    pause(0.8);
    sspAxG = findobj(appGeo.Figure, 'Tag', 'SspAxes');
    if ~isempty(sspAxG) && ~isempty(sspAxG.Legend) && isvalid(sspAxG.Legend)
        lgdColor = sspAxG.Legend.Color;
        assert(isequal(lgdColor, 'none') || (isnumeric(lgdColor) && mean(lgdColor) > 0.8), ...
            '浅色主题下 SspAxes 图例背景色应为浅色或透明，实际为 %s', mat2str(lgdColor));
    end
    tab1LightShot = fullfile(screenshot_dir, 'tab1_map_light.png');
    exportapp(appGeo.Figure, tab1LightShot);
    assert(isfile(tab1LightShot));

    appGeo.Figure.Visible = 'off';
    delete(appGeo);

    fprintf('SEVEN_OPTIMIZATIONS_ALL_PASS\n');
    fprintf('SCREENSHOT %s\n', scsShot);
    fprintf('SCREENSHOT %s\n', tab1DarkShot);
    fprintf('SCREENSHOT %s\n', tab2DarkShot);
    fprintf('SCREENSHOT %s\n', tab1LightShot);

    function recordProgress()
        if isgraphics(progFillF) && strcmp(progFillF.Visible, 'on')
            seenFracs(end+1) = progFillF.Position(3);
        end
    end
end

function verifyFontSizes(fig)
    axesList = findall(fig, 'Type', 'axes');
    assert(~isempty(axesList), '未找到坐标轴');
    for k = 1:numel(axesList)
        assert(axesList(k).FontSize >= 13, ...
            '坐标轴 %s 字号 %g < 13', axesList(k).Tag, axesList(k).FontSize);
    end
    ctrlTypes = {'uilabel','uibutton','uinumericeditfield','uieditfield','uidropdown','uicheckbox'};
    totalCtrl = 0;
    for t = 1:numel(ctrlTypes)
        objs = findall(fig, 'Type', ctrlTypes{t});
        for k = 1:numel(objs)
            totalCtrl = totalCtrl + 1;
            assert(objs(k).FontSize >= 14, ...
                '控件 %s (%s) 字号 %g < 14', ctrlTypes{t}, objs(k).Tag, objs(k).FontSize);
        end
    end
    fprintf('REQ5_FONT_SIZES_PASS axes=%d (>=13) controls=%d (>=14)\n', numel(axesList), totalCtrl);
end

function [halfEW, halfNS] = verifyRadius50Km(lon, lat, bounds)
    R = 6371.0088;
    dLat = (bounds(4) - bounds(3)) / 2;
    dLon = (bounds(2) - bounds(1)) / 2;
    if dLon < 0, dLon = dLon + 180; end
    halfNS = R * deg2rad(dLat);
    halfEW = R * cosd(lat) * deg2rad(dLon);
    assert(abs(halfNS - 50) < 0.5, '南北半宽 %.3f km 超出 50 ± 0.5 km', halfNS);
    assert(abs(halfEW - 50) < 0.5, '东西半宽 %.3f km 超出 50 ± 0.5 km', halfEW);
    assert(abs((bounds(3) + bounds(4))/2 - lat) < 0.01, '纬度中心未对齐声源');
    assert(abs((bounds(1) + bounds(2))/2 - lon) < 0.01, '经度中心未对齐声源');
end

function Y = getStairY(ax)
    h = flipud(findobj(ax, 'Type', 'Stair'));
    assert(numel(h) == 3, '坐标轴 %s 应包含 3 条混响曲线，实际 %d 条', ax.Tag, numel(h));
    Y = [h(1).YData(:), h(2).YData(:), h(3).YData(:)];
end

function assertDbShift(actual, baseline, delta, label)
    assert(isequal(size(actual), size(baseline)), '%s 尺寸不匹配', label);
    finA = isfinite(actual);
    finB = isfinite(baseline);
    assert(isequal(finA, finB), '%s 有限值掩码不匹配', label);
    if any(finA(:))
        err = max(abs(actual(finA) - (baseline(finB) + delta)));
        assert(err < 1e-9, '%s 平移偏差 %.3g dB (期望 %g dB)', label, err, delta);
    end
end

function verifyInterpolatedDirection(result, ax, theta, sl, sectorShift)
    bearings = mod(result.azimuth_deg(:).', 360);
    [bSorted, order] = sort(bearings);
    i1 = find(bSorted <= theta, 1, 'last');
    if isempty(i1)
        idx1 = order(end); idx2 = order(1);
        a1 = bSorted(end); a2 = bSorted(1);
        w = ((theta + 360) - a1) / ((a2 + 360) - a1);
    elseif i1 == numel(bSorted)
        idx1 = order(end); idx2 = order(1);
        a1 = bSorted(end); a2 = bSorted(1);
        w = (theta - a1) / ((a2 + 360) - a1);
    else
        idx1 = order(i1); idx2 = order(i1 + 1);
        a1 = bSorted(i1); a2 = bSorted(i1 + 1);
        w = (theta - a1) / (a2 - a1);
    end
    ps = (1 - w) * dbToLin(result.surface_relative_db_by_bearing(idx1, :)) + ...
         w * dbToLin(result.surface_relative_db_by_bearing(idx2, :));
    pb = (1 - w) * dbToLin(result.bottom_relative_db_by_bearing(idx1, :)) + ...
         w * dbToLin(result.bottom_relative_db_by_bearing(idx2, :));
    pt = ps + pb;
    toDb = @(p) arrayfun(@(v) iffPos(v), p);
    surfDb = toDb(ps) + sl + sectorShift;
    botDb = toDb(pb) + sl + sectorShift;
    totDb = toDb(pt) + sl + sectorShift;
    expected = [surfDb(:), botDb(:), totDb(:)];
    expected = [expected; expected(end, :)];
    actual = getStairY(ax);
    assertDbShift(actual, expected, 0, sprintf('线性功率插值 %.4g° (%.4g°–%.4g°)', theta, a1, a2));
    fprintf('REQ4_INTERP_PASS theta=%.4g bracket=[%.4g,%.4g] w=%.4f\n', theta, a1, a2, w);
end

function p = dbToLin(db)
    p = zeros(size(db));
    fin = isfinite(db);
    p(fin) = 10.^(db(fin) / 10);
    p(isnan(db)) = NaN;
end

function v = iffPos(p)
    if p > 0
        v = 10 * log10(p);
    else
        v = NaN;
    end
end

function deleteTimerIfValid(t)
    if ~isempty(t) && isvalid(t)
        try stop(t); catch, end
        delete(t);
    end
end

function closeIfValid(app)
    if ~isempty(app) && isvalid(app), delete(app); end
end

function safeRmdir(folder)
    if isfolder(folder)
        try rmdir(folder, 's'); catch, end
    end
end
