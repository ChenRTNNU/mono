function theme = mono_reverb_map_theme(mode, fig)
%MONO_REVERB_MAP_THEME 沿用 act2 的深色和浅色工作区配色。
    names = {'bg','panel','panel2','panel3','line','ink','ink2','muted', ...
        'accent','accent_hi','accent2','accent_soft','input_bg','topbar_bg', ...
        'scene_bg','plot_bg','grid_color','ok_text','danger_text','brand_text', ...
        'progress_bg','progress_fill'};
    if strcmp(mode, 'dark')
        colors = {'0e1620','15202b','192531','1d2b38','2a3c4c','dde7f0', ...
            'a7bacb','7c90a4','2b7bb9','4ea6e2','82c8f2','1b3346','101a24', ...
            '131d27','080f16','0c151f','32485c','7fd6a3','f29c94','ffb347', ...
            '101a24','3994d6'};
    else
        colors = {'f4f7fa','ffffff','f6f9fc','edf3f8','cfdbe6','1e2d3d', ...
            '44586c','6c7f92','1b6ca8','1b6ca8','144970','e4eff8','ffffff', ...
            'eef3f8','edf3f9','fbfdff','b5c6d6','1b6b3a','9e2f25','c66200', ...
            'dde6ef','1b6ca8'};
    end
    for k = 1:numel(names)
        theme.(names{k}) = sscanf(colors{k}, '%2x%2x%2x').'/255;
    end
    theme.mode = mode;
    theme.on_accent = [1 1 1];
    if nargin < 2, return; end
    fig.Color = theme.bg;
    objects = findall(fig);
    for k = 1:numel(objects)
        h = objects(k);
        role = '';
        if isprop(h, 'UserData') && isstruct(h.UserData) && isfield(h.UserData,'ThemeRole')
            role = h.UserData.ThemeRole;
        end
        switch class(h)
            case {'matlab.ui.container.GridLayout','matlab.ui.container.Panel'}
                if isempty(role), role = 'panel'; end
                h.BackgroundColor = theme.(role);
            case 'matlab.ui.control.Label'
                if isempty(role), role = 'ink'; end
                h.FontColor = theme.(role);
            case 'matlab.ui.control.Button'
                if strcmp(role, 'primary') || strcmp(role, 'active')
                    h.BackgroundColor = theme.accent;
                    h.FontColor = theme.on_accent;
                else
                    h.BackgroundColor = theme.panel3;
                    h.FontColor = theme.ink;
                end
            case {'matlab.ui.control.NumericEditField','matlab.ui.control.EditField', ...
                    'matlab.ui.control.DropDown','matlab.ui.control.TextArea'}
                h.BackgroundColor = theme.input_bg;
                h.FontColor = theme.ink;
            case 'matlab.ui.control.CheckBox'
                h.FontColor = theme.ink;
        end
    end
end
