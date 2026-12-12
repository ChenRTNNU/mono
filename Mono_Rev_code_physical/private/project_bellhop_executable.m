function executable=project_bellhop_executable(executable,optional)
% 优先使用显式外部可执行程序，其次环境变量 MONO_REVERBERATION_BELLHOP / SONAR_BELLHOP_EXECUTABLE；工程内运行回退原核准路径，绝不依赖 which('bellhop.exe')。
    if nargin<2, optional=false; end
    explicit=false;
    if nargin>=1 && ~isempty(executable)
        executable=strtrim(char(string(executable)));
        explicit=~isempty(executable);
    else
        executable='';
    end
    if ~explicit
        executable=strtrim(getenv('MONO_REVERBERATION_BELLHOP'));
        explicit=~isempty(executable);
    end
    if ~explicit
        executable=strtrim(getenv('SONAR_BELLHOP_EXECUTABLE'));
        explicit=~isempty(executable);
    end
    if ~explicit
        project=fileparts(fileparts(fileparts(mfilename('fullpath'))));
        executable=fullfile(fileparts(project),'windows-bin-20201102','bellhop.exe');
        if optional && ~isfile(executable)
            executable='';
            return
        end
    end
    assert(isfile(executable),'sonar:MissingToolbox', ...
        '找不到 Bellhop。请设置 cfg.bellhop_executable、MONO_REVERBERATION_BELLHOP 或 SONAR_BELLHOP_EXECUTABLE。%s',executable);
    [~,attributes]=fileattrib(executable);
    executable=attributes.Name;
end
