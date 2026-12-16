function validate_map_playback(snapshot,out)
% 用现有 MAT 核对真实按钮、定时播放、静态地图和窗口关闭。无需重新运行 Bellhop。
    if ~isfolder(out), mkdir(out); end
    before=numel(timerfindall('Name','MonoReverbMapPlayback'));
    a=mono_reverb_map_app('flat','off');
    clean=onCleanup(@() closeIfValid(a));
    getUI=@(name) findobj(a.Figure,'Tag',name);
    play=getUI('MapPlay'); full=getUI('MapPlayAll'); stop=getUI('MapStop');
    rate=getUI('MapFrameRate'); first=getUI('MapStartTime'); last=getUI('MapEndTime');
    frame=getUI('MapFrameLabel'); ax=getUI('ReverbMap');
    assert(strcmp(play.Enable,'off') && strcmp(full.Enable,'off'));
    a.openResult(snapshot);
    edges=a.Result.map_time_edges_s;
    n=numel(edges)-1;
    assert(n>=8 && strcmp(play.Enable,'on'));
    k=max(2,min(n-5,find(edges<=7,1,'last')));
    fprintf('INPUT %d bearings, %d frames\n',numel(a.Result.azimuth_deg),n);

    % 保存静态参照，选段输入故意落在时段内部。
    a.selectWindow(edges(k),edges(k+1));
    img=getUI('ReverbRaster');
    expected=img.CData;
    q=a.inspect(a.Settings.latitude,a.Settings.longitude+.01);
    change(first,edges(k)+.2*diff(edges(k:k+1)));
    change(last,edges(k+5)-.2*diff(edges(k+4:k+5)));
    change(rate,1);
    click(play);
    assert(isequal(a.WindowIndices,[k k]) && isequal(expected,img.CData));
    assert(isequaln(q,a.Readout) && first.Value==edges(k) && last.Value==edges(k+5));
    click(play);
    assert(strcmp(play.Text,'继续'));
    pause(1.1);
    assert(isequal(a.WindowIndices,[k k]));
    click(play);
    change(rate,10);
    waitForEnd(play,10);
    assert(isequal(a.WindowIndices,[k+4 k+4]) && contains(frame.Text,'5/5'));
    assert(isequal(a.Readout.time_edges_s,edges(k+4:k+5)) && isgraphics(img));
    band=getUI('ReverbWindow');
    assert(isequal(band.XData(:).',edges(k+[4 5 5 4])));
    actual=img.CData;
    click(play);
    click(stop);
    assert(isequal(a.WindowIndices,[k k]) && strcmp(stop.Enable,'off'));
    a.selectWindow(edges(k+4),edges(k+5));
    img=getUI('ReverbRaster');
    assert(isequal(actual,img.CData));
    fprintf('SEGMENT_PAUSE_RESUME_RGB_PASS\n');

    % 切换图层、缩放与点查后仍使用同一视野和同一批数据。
    change(rate,2);
    click(full);
    a.setLayer('surface');
    a.pausePlayback();
    ax.XLim=mean(ax.XLim)+[-.25 .25]*diff(ax.XLim);
    mono_reverb_map_plot('refresh',ax);
    limits=[ax.XLim ax.YLim ax.CLim];
    click(play);
    change(rate,10);
    pause(.4);
    a.pausePlayback();
    assert(isequal([ax.XLim ax.YLim ax.CLim],limits) && a.WindowIndices(1)>1);
    a.setLayer('bottom');
    a.play(edges(end),edges(end));
    assert(isequal(a.WindowIndices,[n n]) && contains(frame.Text,'1/1'));
    click(full);
    a.selectWindow(edges(2),edges(4));
    pause(.3);
    assert(isequal(a.WindowIndices,[2 3]) && strcmp(play.Text,'播放选段'));
    click(full);
    a.openResult(snapshot);
    assert(strcmp(play.Text,'播放选段') && strcmp(stop.Enable,'off'));
    assert(numel(timerfindall('Name','MonoReverbMapPlayback'))==before);
    fprintf('LAYER_VIEW_REOPEN_PASS\n');
    change(rate,10);
    click(full);
    assert(isequal(a.WindowIndices,[1 1]));
    t=tic;
    waitForEnd(play,max(30,n*.6));
    assert(isequal(a.WindowIndices,[n n]) && first.Value==edges(1) && last.Value==edges(end));
    fprintf('FULL_PLAY_PASS %d frames %.2f seconds\n',n,toc(t));
    a.play(edges(k),edges(k+5));
    a.pausePlayback();
    a.Figure.Visible='on';
    drawnow
    pause(.7);
    exportapp(a.Figure,fullfile(out,'playback.png'));
    a.Figure.Visible='off';
    click(full);
    a.setSource(a.Settings.longitude+.001,a.Settings.latitude);
    assert(a.Stale && strcmp(play.Enable,'off'));
    a.openResult(snapshot);
    click(full);
    close(a.Figure);
    pause(.3);
    assert(~isvalid(a) && numel(timerfindall('Name','MonoReverbMapPlayback'))==before);
    fprintf('MAP_PLAYBACK_PASS\n');
end

function click(button)
    assert(strcmp(button.Enable,'on'));
    button.ButtonPushedFcn(button,[]);
end

function change(control,value)
    control.Value=value;
    control.ValueChangedFcn(control,[]);
end

function waitForEnd(button,limit)
    t=tic;
    while strcmp(button.Text,'暂停') && toc(t)<limit, pause(.04); end
    assert(strcmp(button.Text,'重播选段'),'未正常播放到选段末尾。');
end

function closeIfValid(a)
    if isvalid(a), delete(a); end
end
