function pattern = load_3d_directivity_pattern(pattern_file)
% 功能  读取三维方向图并规范化数据。
% 输入  pattern_file 为 MAT 文件路径文本，空值使用默认全向方向图。
% 输出  pattern 为结构体，含方位行向量、仰角列向量、仰角×方位增益矩阵（dB）、零陷下限、角度约定及文件信息。
% 逻辑  非空时校验字段、全空间覆盖、角度顺序和增益尺寸，再补齐显示名与运行标签并转成绝对路径。
%LOAD_3D_DIRECTIVITY_PATTERN 读取 MAT 接收方向图并校验数据和角度约定。
%   输入 pattern_file 为文件路径；输出 pattern 包含角度轴、dB 增益矩阵、
%   零陷下限、显示名称、文件标签和绝对路径 file。
%   必需字段：azimuth_deg、elevation_deg、gain_db、null_floor_db、direction_convention。
%   gain_db 的尺寸必须是 [仰角数, 方位数]，角度轴递增且覆盖完整球面。
%   方向约定必须为 look_direction_from_sonar_to_source，即从声呐沿到达路径
%   反向看向声源；若混用声波传播方向，不对称方向图的强弱瓣会被颠倒。

    pattern_file = char(pattern_file);
    if isempty(strtrim(pattern_file))
        pattern = omnidirectional_pattern();
        return;
    end
    if ~isfile(pattern_file)
        error('The 3-D directivity file does not exist: %s', pattern_file);
    end
    pattern = load(pattern_file);
    required_fields = {'azimuth_deg', 'elevation_deg', 'gain_db', ...
        'null_floor_db', 'direction_convention'};
    for k = 1:numel(required_fields)
        if ~isfield(pattern, required_fields{k})
            error('Directivity file %s is missing variable %s.', ...
                pattern_file, required_fields{k});
        end
    end

    expected_convention = 'look_direction_from_sonar_to_source';
    if ~strcmp(char(pattern.direction_convention), expected_convention)
        error(['Unsupported direction_convention in %s. Expected "%s". ', ...
            'Convert propagation-direction tables before using them.'], ...
            pattern_file, expected_convention);
    end

    % 统一为方位行向量、仰角列向量，适配 interp2 的方向图网格约定。
    pattern.azimuth_deg = double(pattern.azimuth_deg(:).');
    pattern.elevation_deg = double(pattern.elevation_deg(:));
    pattern.gain_db = double(pattern.gain_db);
    pattern.null_floor_db = double(pattern.null_floor_db);
    expected_size = [numel(pattern.elevation_deg), ...
        numel(pattern.azimuth_deg)];
    if ~isequal(size(pattern.gain_db), expected_size)
        error(['Directivity gain_db must have size ', ...
            '[numel(elevation_deg), numel(azimuth_deg)].']);
    end
    if any(diff(pattern.azimuth_deg) <= 0) || ...
            any(diff(pattern.elevation_deg) <= 0) || ...
            pattern.azimuth_deg(1) > 0 || pattern.azimuth_deg(end) < 360 || ...
            pattern.elevation_deg(1) > -90 || pattern.elevation_deg(end) < 90 || ...
            any(~isfinite(pattern.gain_db), 'all') || ...
            ~isfinite(pattern.null_floor_db)
        error('Directivity axes or gain values in %s are invalid.', pattern_file);
    end

    if ~isfield(pattern, 'pattern_name')
        [~, pattern.pattern_name] = fileparts(pattern_file);
    end
    if ~isfield(pattern, 'tag')
        [~, pattern.tag] = fileparts(pattern_file);
    end
    pattern.tag = sanitize_tag(pattern.tag);
    if isempty(pattern.tag)
        pattern.tag = 'directivity3D';
    end
    pattern.file = absolute_file_path(pattern_file);
end

function pattern = omnidirectional_pattern()
% 功能  构造默认的全向方向图。
% 输入  无。
% 输出  pattern 为结构体，含每 5° 采样的方位和仰角轴、零增益矩阵及全向标记。
% 逻辑  在完整球面网格上填入 0 dB 增益，并设置空文件路径及中心对称标记。
%OMNIDIRECTIONAL_PATTERN 构造全空间恒定 0 dB 的内置接收方向图。
    pattern.azimuth_deg = 0:5:360;
    pattern.elevation_deg = (-90:5:90).';
    pattern.gain_db = zeros(numel(pattern.elevation_deg), ...
        numel(pattern.azimuth_deg));
    pattern.null_floor_db = 0;
    pattern.direction_convention = ...
        'look_direction_from_sonar_to_source';
    pattern.pattern_name = '全向（0 dB）';
    pattern.tag = 'omnidirectional';
    pattern.file = '';
    pattern.is_centrally_symmetric = true;
end

function token = sanitize_tag(value)
% 功能  清理方向图的运行标签。
% 输入  value 为可转换为字符数组的标签值。
% 输出  token 为仅包含 ASCII 字母、数字、下划线或连字符的字符数组，可为空。
% 逻辑  将连续非法字符替换为下划线，再移除首尾下划线。
%SANITIZE_TAG 清理名称中的特殊字符，得到适合写入运行目录名的标签。
    token = regexprep(char(value), '[^A-Za-z0-9_-]+', '_');
    token = regexprep(token, '^_+|_+$', '');
end

function file_path = absolute_file_path(file_path)
% 功能  将方向图路径转为绝对路径。
% 输入  file_path 为文件路径文本。
% 输出  file_path 为字符数组形式的绝对路径。
% 逻辑  保留带盘符或以根分隔符开头的路径，其余与 MATLAB 当前工作目录拼接。
%ABSOLUTE_FILE_PATH 将相对路径转换为基于当前工作目录的绝对路径。
    file_path = char(file_path);
    if ~isempty(regexp(file_path, '^[A-Za-z]:[\\/]', 'once')) || ...
            startsWith(file_path, filesep)
        return;
    end
    file_path = fullfile(pwd, file_path);
end
