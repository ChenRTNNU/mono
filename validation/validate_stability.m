function validate_stability(out)
%VALIDATE_STABILITY Deterministic stability, lifecycle, edge-case & long-session stress suite.
    if nargin < 1 || isempty(out), out = tempname; end
    if ~isfolder(out), mkdir(out); end
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(root, '-begin');

    origPwd = pwd;
    origPath = path;
    cleanup = onCleanup(@() restore_env(origPwd, origPath));

    matQuick = fullfile(root, 'validation', 'save_112_15_100', 'map_112E_15N_100m_quick.mat');
    assert(isfile(matQuick), 'Reference snapshot not found: %s', matQuick);

    %% C1: CloseRequested + non-cancel error in guard(@() app.run())
    sErr = mono_reverb_map_environment('defaults', 'flat');
    sErr.ssp_file = fullfile(out, 'missing_ssp_c1.txt');
    figs0 = numel(findall(groot, 'Type', 'figure'));
    app = MonoReverbMapApp(sErr, 'off');
    pFill = findall(app.Figure, 'Tag', 'ProgressFill');
    firedClose = false;
    lhClose = addlistener(pFill, 'Visible', 'PostSet', @(~,~) close_once()); %#ok<NASGU>
    runBtn = findall(app.Figure, 'Type', 'uibutton', 'Text', '开始计算');
    runBtn.ButtonPushedFcn(runBtn, []);
    assert(~isvalid(app), 'C1: app should be deleted after CloseRequested + error.');
    assert(numel(findall(groot, 'Type', 'figure')) == figs0, 'C1: figure leaked.');
    assert_no_app_timers('C1');
    fprintf('C1_PASS [CloseRequested + non-cancel error in guard(run)]\n');

    %% C2: External delete(app.Figure) mid-run and mid-playback
    sRun = mono_reverb_map_environment('defaults', 'flat');
    sRun.bearing_count = 8;
    sRun.duration_s = 6;
    app2 = MonoReverbMapApp(sRun, 'off');
    pFill2 = findall(app2.Figure, 'Tag', 'ProgressFill');
    killed = false;
    tKill = [];
    lhKill = addlistener(pFill2, 'Visible', 'PostSet', @(~,~) schedule_kill_fig_once()); %#ok<NASGU>
    cKill = onCleanup(@() stop_delete_timer(tKill));
    pwdBefore = pwd;
    pathBefore = path;
    app2.run(out);
    clear cKill;
    assert(killed, 'C2a: scheduled figure deletion did not fire during run.');
    assert(~isvalid(app2), 'C2a: app should be deleted when Figure is externally deleted mid-run.');
    assert(strcmp(pwd, pwdBefore) && strcmp(path, pathBefore), 'C2a: pwd/path not restored.');
    assert_no_app_timers('C2a');

    app2b = MonoReverbMapApp(mono_reverb_map_environment('defaults', 'flat'), 'off');
    app2b.openResult(matQuick);
    app2b.play();
    pause(0.2);
    delete(app2b.Figure);
    pause(0.25);
    assert(~isvalid(app2b), 'C2b: app should be deleted when Figure is deleted mid-playback.');
    assert_no_app_timers('C2b');
    fprintf('C2_PASS [External delete(Figure) mid-run & mid-playback]\n');

    %% C3: IEEE-754 wrap seam mod(-eps,360)==360, bearing_index & bearing_count=1
    sB1 = mono_reverb_map_environment('defaults', 'flat');
    sB1.bearing_count = 1;
    sB1.duration_s = 4;
    sB1.maximum_range_km = 2;
    app3 = MonoReverbMapApp(sB1, 'off');
    c3 = onCleanup(@() safe_delete(app3));
    runOut3 = fullfile(out, 'c3_out');
    mkdir(runOut3);
    app3.run(runOut3);
    % L2 check: empty tp* directory removed after run()
    tpDirs = dir(fullfile(runOut3, 'tp*'));
    assert(isempty(tpDirs), 'L2: run() left %d empty temp dirs.', numel(tpDirs));

    app3.setMainTab(2);
    app3.setDirectionAngles([-1e-14 360 -45 720]);
    assert(isequal(app3.DirectionAngles, [0 0 315 0]), ...
        'C3: DirectionAngles wrap failed: %s', mat2str(app3.DirectionAngles));
    assert(all(app3.DirectionAngles >= 0 & app3.DirectionAngles < 360), ...
        'C3: DirectionAngles out of [0, 360).');

    % Trigger custom direction calc for bearing_count=1 + all-exact second click + L2 cleanup
    app3.setDirectionAngles([0 45 90 180]);
    app3.computeCustomDirections(runOut3);
    assert(numel(app3.CustomDirections) == 3, 'C3: expected 3 custom directions.');
    tpDirs2 = dir(fullfile(runOut3, 'tp*'));
    assert(isempty(tpDirs2), 'L2: computeCustomDirections left %d empty temp dirs.', numel(tpDirs2));
    app3.computeCustomDirections(runOut3); % all-exact no-op

    % Check bearing_index seam around due-north and due-south for nb=1
    app3.setMainTab(1);
    app3.selectWindow(0.5, 2.5);
    qN = app3.inspect(sB1.latitude + 0.005, sB1.longitude - 1e-12);
    qS = app3.inspect(sB1.latitude - 0.005, sB1.longitude + 1e-12);
    assert(strcmp(qN.status, 'cell') && strcmp(qS.status, 'cell'), 'C3: nb=1 seam lookup failed.');

    % Check M2 UI field limits (bearing_count & latitude)
    fAll = findall(app3.Figure, 'Type', 'uinumericeditfield');
    foundBearing = false;
    foundLat = false;
    for ii = 1:numel(fAll)
        if isequal(fAll(ii).Limits, [1 Inf]) && strcmp(fAll(ii).RoundFractionalValues, 'on') && ...
                isequal(fAll(ii).Value, 1) && ~strcmp(fAll(ii).Tag, 'BearingWorkers')
            foundBearing = true;
        end
        if isequal(fAll(ii).Limits, [-89.999 89.999])
            foundLat = true;
        end
    end
    assert(foundBearing, 'M2: bearing_count field missing Limits=[1 Inf] or RoundFractionalValues=on.');
    assert(foundLat, 'M2: latitude field missing Limits=[-89.999 89.999].');
    delete(app3);
    clear c3;
    fprintf('C3_M2_L2_PASS [angle seam, bearing_count=1, UI limits, empty tp* cleanup]\n');

    %% C4: Polar latitude terrain sampling cap, real asind & poll cancellation
    sArc = mono_reverb_map_environment('defaults', 'gebco');
    sArc.longitude = 0;
    sArc.latitude = 89.99;
    sArc.range_step_km = 0.1;
    tArc = tic;
    bearings24 = (0:23) * 15;
    [terrArc, extArc] = mono_reverb_map_environment('terrain', sArc, bearings24, 20);
    dtArc = toc(tArc);
    maxPts = max(cellfun(@(m) size(m, 1), terrArc));
    assert(dtArc < 10 && maxPts < 5000 && all(extArc > 0), ...
        'C4: polar terrain too slow/large (%.2fs, maxPts=%d).', dtArc, maxPts);
    % Check poll cancellation in geographic_terrain
    cancelledPolar = false;
    try
        mono_reverb_map_environment('terrain', sArc, bearings24, 20, @(~) error('mono:AppCancelled', 'stop'));
    catch err
        cancelledPolar = strcmp(err.identifier, 'mono:AppCancelled');
    end
    assert(cancelledPolar, 'C4/H6: geographic_terrain did not honor poll cancellation.');
    % Check M3 +180 wrap consistency
    b180 = mono_reverb_map_environment('radius_bounds', 180, 15, 50);
    assert(all(isfinite(b180)) && all(abs(b180(1:2)) <= 180), 'M3: radius_bounds at +180 failed.');
    fprintf('C4_PASS [polar lat=89.99, 24 bearings, r=20km: %.3fs, maxPts=%d]\n', dtArc, maxPts);

    %% H1 & H2 & H3: Debounced scrollMap, >180 deg pan wrapping, YLim clamp, Drag & MarkedClean
    appH = MonoReverbMapApp(mono_reverb_map_environment('defaults', 'gebco'), 'off');
    cH = onCleanup(@() safe_delete(appH));
    appH.openResult(matQuick);

    % H2: Pan >180 deg west (SCS -> Atlantic)
    bathyAx = findall(appH.Figure, 'Tag', 'BathyMap');
    mapAx = findall(appH.Figure, 'Tag', 'ReverbMap');
    vbAtl = mono_reverb_map_environment('view_map', appH.Settings, [-75 -65 15 25]);
    assert(~isempty(vbAtl), 'H2: view_map failed for Atlantic.');
    mono_reverb_map_plot('bathy', bathyAx, vbAtl, appH.Settings, [], ...
        mono_reverb_map_theme('dark'), [-75 -65 15 25], []);
    cacheB = getappdata(bathyAx, 'BathyPixelCache');
    insideFrac = mean(cacheB.inside(:));
    assert(insideFrac > 0.99, 'H2: Atlantic pan torn/blank (insideFrac=%.4f).', insideFrac);
    qAtl = mono_reverb_map_plot('lookup', [], appH.Settings, [], 20, -70, vbAtl, [-75 -65 15 25]);
    assert(isfinite(qAtl.bottom_depth_m) && qAtl.bottom_depth_m > 0, 'H2: Atlantic lookup failed.');

    % M2: Degenerate CLim in mono_reverb_map_plot('map')
    degScales = struct('total', [-50 -50], 'surface', [-50 -50], 'bottom', [-50 -50]);
    mono_reverb_map_plot('map', mapAx, [], appH.Settings, appH.Result, ...
        appH.WindowIndices, 'total', [], mono_reverb_map_theme('dark'), degScales);
    assert(diff(mapAx.CLim) > 0, 'M2: degenerate CLim not guarded.');

    % H1: Rapid 5-tick scrollMap burst must be fast (debounced) and pause playback
    appH.openResult(matQuick);
    click_button(appH.Figure, '缩放平移');
    appH.play();
    pause(0.15);
    assert(~isempty(timerfindall('Name', 'MonoReverbMapPlayback')), 'H1/H5: playback did not start.');
    aPos = getpixelposition(mapAx, true);
    appH.Figure.CurrentPoint = aPos(1:2) + aPos(3:4) * 0.5;
    evZoom = struct('VerticalScrollCount', -1);
    tScroll = tic;
    for k = 1:5
        appH.Figure.WindowScrollWheelFcn(appH.Figure, evZoom);
    end
    dtScroll = toc(tScroll);
    assert(dtScroll < 1.5, 'H1: 5 scroll ticks too slow (%.3fs) - debounce broken?', dtScroll);
    assert(isempty(timerfindall('Name', 'MonoReverbMapPlayback')), 'H5: scrollMap did not pause playback.');
    pause(0.45); % allow debounced ScrollTimer to fire and settle

    % H3: Zooming far out clamps YLim inside [-89.9, 89.9]
    evOut = struct('VerticalScrollCount', 10);
    for k = 1:6
        appH.Figure.WindowScrollWheelFcn(appH.Figure, evOut);
    end
    assert(mapAx.YLim(1) >= -89.9 - 1e-9 && mapAx.YLim(2) <= 89.9 + 1e-9, ...
        'H3: YLim escaped [-89.9, 89.9]: %s', mat2str(mapAx.YLim));

    % H3: Hidden Tab 2 resize & tiny figure resize
    appH.setMainTab(2);
    appH.Figure.Position = [60 60 1100 720];
    drawnow;
    appH.Figure.Position = [60 60 320 220];
    drawnow;
    appH.setMainTab(1);
    drawnow;
    hB = findobj(bathyAx, 'Tag', 'BathyRaster');
    hR = findobj(mapAx, 'Tag', 'ReverbRaster');
    assert(isscalar(hB) && isscalar(hR) && min(size(hB.CData,1), size(hB.CData,2)) >= 96, ...
        'H3: tiny/hidden resize broke raster.');

    % L1: ResultLabel FontColor preserved when clicking tool/tab
    rLbl = find_result_label(appH.Figure);
    colBefore = rLbl.FontColor;
    click_button(appH.Figure, '框选海域');
    assert(isequal(rLbl.FontColor, colBefore), 'L1: styleButtons clobbered ResultLabel color.');

    delete(appH);
    clear cH;
    assert_no_app_timers('H1/H2/H3');
    fprintf('H1_H2_H3_L1_PASS [scroll 5-ticks=%.3fs, Atlantic inside=%.4f, YLim clamped, ResultLabel intact]\n', ...
        dtScroll, insideFrac);

    %% H4: Constructor failure leaks 0 hidden figures and 0 timers
    sMissing = mono_reverb_map_environment('defaults', 'gebco');
    sMissing.gebco_file = fullfile(out, 'NO_SUCH_GEBCO.nc');
    figsBefore = numel(findall(groot, 'Type', 'figure'));
    threwH4 = false;
    try
        badApp = MonoReverbMapApp(sMissing, 'off'); %#ok<NASGU>
    catch
        threwH4 = true;
    end
    assert(threwH4, 'H4: expected constructor to throw on missing GEBCO.');
    assert(numel(findall(groot, 'Type', 'figure')) == figsBefore, 'H4: constructor failure leaked figure.');
    assert_no_app_timers('H4');
    fprintf('H4_PASS [constructor failure leaked 0 figures, 0 timers]\n');

    %% H5: Playback paused by theme/SL/layer/bounds/Tab2 + Offline MAT replay & export errors
    S = load(matQuick, 'snapshot');
    S.snapshot.settings.gebco_file = fullfile(out, 'NO_SUCH_GEBCO.nc');
    S.snapshot.settings.database_root = fullfile(out, 'NO_SUCH_DB');
    S.snapshot.settings.bellhop_executable = fullfile(out, 'NO_SUCH_BELLHOP.exe');
    S.snapshot.result.params.bellhop_executable = fullfile(out, 'NO_SUCH_BELLHOP.exe');
    offlineMat = fullfile(out, 'offline_snapshot.mat');
    snapshot = S.snapshot;
    save(offlineMat, 'snapshot', '-v7');

    appOff = MonoReverbMapApp(mono_reverb_map_environment('defaults', 'flat'), 'off');
    cOff = onCleanup(@() safe_delete(appOff));
    appOff.openResult(offlineMat);

    % Verify playback pauses on each mutation
    ops = { ...
        @() click_button(appOff.Figure, '浅色'), ...
        @() appOff.setSourceLevel(215), ...
        @() appOff.setLayer('bottom'), ...
        @() appOff.setMainTab(2)};
    for k = 1:numel(ops)
        appOff.setMainTab(1);
        appOff.play();
        pause(0.1);
        assert(~isempty(timerfindall('Name', 'MonoReverbMapPlayback')), 'H5: timer not running before op %d.', k);
        ops{k}();
        assert(isempty(timerfindall('Name', 'MonoReverbMapPlayback')), 'H5: playback not paused by op %d.', k);
    end
    appOff.setMainTab(1);
    click_button(appOff.Figure, '深色');
    appOff.setLayer('total');

    % Export & save error cleanup (L3)
    saveTarget = fullfile(out, 'off_save.mat');
    appOff.saveResult(saveTarget);
    appOff.saveResult(saveTarget);
    fileattrib(saveTarget, '-w');
    threwRO = false;
    try
        appOff.saveResult(saveTarget);
    catch
        threwRO = true;
    end
    fileattrib(saveTarget, '+w');
    assert(threwRO, 'H5: expected read-only saveResult to error.');
    assert(isempty(dir(fullfile(out, 'tp*.mat'))), 'H5: read-only saveResult left partial mat.');

    figsBeforeExp = numel(findall(groot, 'Type', 'figure'));
    threwPng = false;
    try
        appOff.exportFigure(fullfile(out, 'nonexistent_dir', 'bad.png'));
    catch
        threwPng = true;
    end
    assert(threwPng && numel(findall(groot, 'Type', 'figure')) == figsBeforeExp, ...
        'L3: exportFigure error leaked hidden figure.');

    % Offline computeCustomDirections -> clean error + pwd/path/Busy restored
    pwdB = pwd; pathB = path;
    threwOffCustom = false;
    try
        appOff.setDirectionAngles([37 127 217 307]);
        appOff.computeCustomDirections(out);
    catch err
        threwOffCustom = strcmp(err.identifier, 'mono:EnvironmentFile');
    end
    runBtnOff = findall(appOff.Figure, 'Type', 'uibutton', 'Text', '开始计算');
    assert(threwOffCustom && strcmp(pwd, pwdB) && strcmp(path, pathB) && strcmp(runBtnOff.Enable, 'on'), ...
        'H5: offline computeCustomDirections did not recover cleanly.');
    delete(appOff);
    clear cOff;
    fprintf('H5_L3_PASS [playback pause on mutations, offline MAT, export/save error recovery]\n');

    %% H6: Core bearing-prep poll_callback cancellation
    sH6 = mono_reverb_map_environment('defaults', 'flat');
    sH6.bearing_count = 4;
    sH6.duration_s = 2;
    [cfgH6, ~] = mono_reverb_map_environment('prepare', sH6);
    oldP6 = path; cP6 = onCleanup(@() path(oldP6));
    oldD6 = pwd; cD6 = onCleanup(@() cd(oldD6));
    addpath(fullfile(root, 'Mono_Rev_code_physical'), '-begin');
    cd(fullfile(root, 'Mono_Rev_code_physical'));
    cancelledCore = false;
    try
        fun_computation_RL_Main(cfgH6, tempname(out), [], @(~) error('mono:AppCancelled', 'cancel prep'));
    catch err
        cancelledCore = strcmp(err.identifier, 'mono:AppCancelled');
    end
    clear cD6 cP6;
    assert(cancelledCore, 'H6: fun_computation_RL_Main did not poll cancellation in bearing-prep loop.');
    fprintf('H6_PASS [core bearing-prep poll cancellation]\n');

    %% Long-Session Stress Loop (20 cycles)
    appS = MonoReverbMapApp(mono_reverb_map_environment('defaults', 'flat'), 'off');
    cS = onCleanup(@() safe_delete(appS));
    appS.openResult(matQuick);

    m0 = memory;
    layers = {'total','surface','bottom'};
    themes = {'深色','浅色'};
    nCycles = 20;
    figObjs = zeros(1, nCycles);
    memMiB = zeros(1, nCycles);
    cycleT = zeros(1, nCycles);

    for c = 1:nCycles
        tc = tic;
        if mod(c, 5) == 1
            appS.openResult(matQuick);
        end
        appS.setSourceLevel(180 + mod(c * 7, 60));
        appS.setLayer(layers{1 + mod(c, 3)});
        click_button(appS.Figure, themes{1 + mod(c, 2)});
        appS.setMainTab(2);
        appS.setDirectionAngles(mod([0 90 180 270] + c * 13, 360));
        appS.setMainTab(1);
        appS.selectWindow(1 + mod(c, 10), 4 + mod(c, 10));
        appS.inspect(14.9 + 0.01 * mod(c, 20), 111.9 + 0.01 * mod(c, 20));
        appS.play(1, 2.5);
        pause(0.18);
        appS.stopPlayback();
        if mod(c, 10) == 0
            appS.exportCurves(fullfile(out, sprintf('stress_%02d.csv', c)));
            appS.exportFigure(fullfile(out, sprintf('stress_%02d.png', c)));
            appS.saveResult(fullfile(out, sprintf('stress_%02d.mat', c)));
        end
        cycleT(c) = toc(tc);
        mc = memory;
        memMiB(c) = mc.MemUsedMATLAB / 1024^2;
        figObjs(c) = numel(findall(appS.Figure));
        assert(numel(findall(groot, 'Type', 'figure')) == 1, 'Stress cycle %d leaked figure.', c);
        assert_no_app_timers(sprintf('Stress cycle %d', c));
    end

    bAx = findall(appS.Figure, 'Tag', 'BathyMap');
    mAx = findall(appS.Figure, 'Tag', 'ReverbMap');
    bc = getappdata(bAx, 'BathyPixelCache'); %#ok<NASGU>
    rc = getappdata(mAx, 'ReverbPixelCache'); %#ok<NASGU>
    wbc = whos('bc');
    wrc = whos('rc');
    assert(figObjs(end) == figObjs(1), 'Stress handle growth: %d -> %d', figObjs(1), figObjs(end));
    assert(wbc.bytes < 16 * 1024^2 && wrc.bytes < 16 * 1024^2, 'Pixel cache unexpectedly large.');
    memDelta = memMiB(end) - m0.MemUsedMATLAB / 1024^2;
    assert(memDelta < 512, 'Excessive memory growth over %d cycles: %.1f MiB.', nCycles, memDelta);

    delete(appS);
    clear cS;
    pause(0.1);
    assert(isempty(findall(groot, 'Type', 'figure')), 'Leaked figure after stress teardown.');
    assert_no_app_timers('Post-stress teardown');
    fprintf('STRESS_PASS [%d cycles: FigObjs=%d->%d, MemDelta=%+.1f MiB, MeanCycle=%.2fs, Cache=%.2f/%.2f MiB]\n', ...
        nCycles, figObjs(1), figObjs(end), memDelta, mean(cycleT), wbc.bytes/1024^2, wrc.bytes/1024^2);

    fprintf('STABILITY_ALL_PASS\n');

    function close_once()
        if ~firedClose && isvalid(app) && isgraphics(app.Figure)
            firedClose = true;
            app.Figure.CloseRequestFcn(app.Figure, []);
        end
    end

    function schedule_kill_fig_once()
        if ~killed && isempty(tKill) && isvalid(app2) && isgraphics(app2.Figure)
            tKill = timer('StartDelay', 0.001, 'ExecutionMode', 'singleShot', ...
                'TimerFcn', @(~,~) do_kill_fig());
            start(tKill);
        end
    end

    function do_kill_fig()
        if ~killed && isvalid(app2) && isgraphics(app2.Figure)
            killed = true;
            delete(app2.Figure);
        end
    end
end

function stop_delete_timer(t)
    if ~isempty(t) && isvalid(t)
        try stop(t); catch, end
        try delete(t); catch, end
    end
end

function click_button(fig, label)
    btn = findall(fig, 'Type', 'uibutton', 'Text', label);
    assert(~isempty(btn), 'Button not found: %s', label);
    btn(1).ButtonPushedFcn(btn(1), []);
end

function lbl = find_result_label(fig)
    lbls = findall(fig, 'Type', 'uilabel');
    for k = 1:numel(lbls)
        if contains(lbls(k).Text, '快速预览') || contains(lbls(k).Text, '平衡计算') || ...
                contains(lbls(k).Text, '空间收敛')
            lbl = lbls(k);
            return;
        end
    end
    error('ResultLabel not found.');
end

function assert_no_app_timers(stage)
    t1 = timerfindall('Name', 'MonoReverbMapPlayback');
    t2 = timerfindall('Name', 'MonoReverbMapScroll');
    assert(isempty(t1) && isempty(t2), ...
        '%s: orphan timers detected (play=%d, scroll=%d).', stage, numel(t1), numel(t2));
end

function safe_delete(app)
    try
        if ~isempty(app) && isvalid(app)
            delete(app);
        end
    catch
    end
end

function restore_env(origPwd, origPath)
    for name = {'MonoReverbMapPlayback','MonoReverbMapScroll'}
        ts = timerfindall('Name', name{1});
        if ~isempty(ts)
            try stop(ts); catch, end
            try delete(ts); catch, end
        end
    end
    try close all force; catch, end
    try cd(origPwd); catch, end
    try path(origPath); catch, end
end
