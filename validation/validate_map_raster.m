function validate_map_raster(out,snapshot)
% 用真实平底计算和可选的大型存档检查像素中心、点查、视口及导出。
    if ~isfolder(out), mkdir(out); end
    s=mono_reverb_map_environment('defaults','flat');
    s.options.PulseDurationS=.1;
    s.display_window_s=.1;
    app=mono_reverb_map_app(s,'off');
    closeApp=onCleanup(@() delete(app));
    ax=findall(app.Figure,'Tag','ReverbMap');
    app.run(out);
    app.selectWindow(2,2.1);
    check_pixels(app,ax);
    app.exportFigure(fullfile(out,'flat.png'));
    for layer={'surface','bottom','total'}
        app.setLayer(layer{1});
        check_pixels(app,ax);
    end
    app.selectWindow(2,2.3);
    check_pixels(app,ax);
    % MATLAB 只在窗口可见时派发 SizeChangedFcn。
    app.Figure.Visible='on';
    drawnow
    pause(.6);
    h=findobj(ax,'Tag','ReverbRaster');
    old=size(h.CData);
    app.Figure.Position(3:4)=[980 680];
    drawnow
    pause(1);
    fprintf('RESIZE %s -> %s axes=%s\n',mat2str(old),mat2str(size(h.CData)),mat2str(getpixelposition(ax)));
    resized=~isequal(size(h.CData),old);
    app.Figure.Visible='off';
    ax.XLim=[111.98 112.02]; ax.YLim=[14.99 15.01];
    mono_reverb_map_plot('refresh',ax);
    check_pixels(app,ax);
    paths=fullfile(out,'flat_view.mat');
    app.saveResult(paths);
    app.openResult(paths);
    assert(isequal(ax.XLim,[111.98 112.02]) && isequal(ax.YLim,[14.99 15.01]));
    check_pixels(app,ax);
    if nargin>=2
        fprintf('OPENING %s\n',snapshot);
        app.openResult(snapshot);
        app.selectWindow(7,7.1);
        app.setLayer('total');
        check_pixels(app,ax);
        app.exportFigure(fullfile(out,'balance.png'));
        for layer={'surface','bottom'}
            app.setLayer(layer{1});
            check_pixels(app,ax);
        end
    end
    assert(resized,'Resize did not resample the image.');
    fprintf('MAP_RASTER_PASS\n');
end

function check_pixels(app,ax)
    h=findobj(ax,'Tag','ReverbRaster');
    assert(isscalar(h) && strcmp(h.Visible,'on') && isa(h.CData,'uint8'));
    rgb=h.CData;
    [ny,nx,nc]=size(rgb);
    assert(nc==3 && min(nx,ny)>75);
    x=linspace(h.XData(1),h.XData(end),nx);
    y=linspace(h.YData(1),h.YData(end),ny);
    assert(max(abs([x(1) x(end)]+[-.5 .5]*diff(x(1:2))-ax.XLim))<1e-10);
    assert(max(abs([y(1) y(end)]+[-.5 .5]*diff(y(1:2))-ax.YLim))<1e-10);
    colors=turbo(256);
    count=0; positive=0; sides=[0 0];
    for i=round(ny*[.22 .49 .50 .51 .78])
        for j=round(nx*[.10 .21 .315 .39 .43 .465 .48 .52 .535 .57 .61 .685 .79 .9])
            q=app.inspect(y(i),x(j));
            if ~strcmp(q.status,'cell'), continue; end
            db=q.([app.Layer '_db']);
            if isfinite(db)
                ix=max(1,min(256,1+floor(256*(db-ax.CLim(1))/diff(ax.CLim))));
                expected=colors(ix,:);
                positive=positive+1;
            else
                assert(db==-Inf);
                expected=[.44 .53 .63];
            end
            assert(isequal(reshape(rgb(i,j,:),1,3),uint8(255*expected)), ...
                'Color mismatch at %.8f, %.8f (%g dB)',x(j),y(i),db);
            count=count+1;
            if abs(y(i)-15)<.02*diff(ax.YLim)
                side=1+(x(j)>112);
                sides(side)=sides(side)+1;
            end
        end
    end
    fprintf('PIXELS %s %dx%d cells=%d positive=%d west=%d east=%d\n', ...
        app.Layer,nx,ny,count,positive,sides(1),sides(2));
    assert(all(sides>0) && count>=20);
end
