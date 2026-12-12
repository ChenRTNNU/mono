function app = mono_reverb_map_app(mode, visible)
%MONO_REVERB_MAP_APP 启动海域混响地图。传入 'flat' 可打开随附的平底场景。
%   第二参数可设为 'off'，用于无界面的批量操作与验证。
    if nargin < 1
        settings = mono_reverb_map_environment('defaults');
    elseif isstruct(mode)
        settings = mode;
    else
        settings = mono_reverb_map_environment('defaults', mode);
    end
    if nargin < 2, visible = 'on'; end
    app = MonoReverbMapApp(settings, visible);
    if nargout == 0
        assignin('base', 'monoReverbMapApp', app);
    end
end
