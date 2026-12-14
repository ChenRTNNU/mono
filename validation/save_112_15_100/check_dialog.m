function check_dialog(wd,source,marker)
    a=mono_reverb_map_app('flat','off');
    release=onCleanup(@()delete(a));
    a.openResult(source);
    buttons=findall(a.Figure,'Type','uibutton');
    b=buttons(strcmp({buttons.Text},'保存 MAT'));
    assert(isscalar(b)&&strcmp(b.Enable,'on'));
    fprintf('DIALOG_TEST_PID=%d\n',feature('getpid'));
    fid=fopen(fullfile(wd,marker),'wt');
    fprintf(fid,'DIALOG_TEST_PID=%d\n',feature('getpid'));fclose(fid);
    drawnow;
    pause(2);
    tick=tic;
    previous=path;
    b.ButtonPushedFcn(b,[]);
    assert(strcmp(previous,path));
    disp('PATH_RESTORED')
    fprintf('Callback took %.3f s\n',toc(tick));
    texts=findall(a.Figure,'Type','uilabel');
    messages=strings(size(texts));
    for k=1:numel(texts)
        if ischar(texts(k).Text), messages(k)=string(texts(k).Text); end
    end
    assert(any(contains(messages,'已保存 MAT'))||any(contains(messages,'已取消保存 MAT')));
    fprintf('DIALOG_RETURNED saved=%d enabled=%d\n',any(contains(messages,'已保存 MAT')),strcmp(b.Enable,'on'));
end
