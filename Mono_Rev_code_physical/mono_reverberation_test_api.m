function varargout = mono_reverberation_test_api(action, varargin)
%MONO_REVERBERATION_TEST_API 供外部验证脚本在独立目录作用域内调用私有求解器。
%   调用始终解析到 Mono_Rev_code_physical/private 下的本地实现，避免复制单个私有
%   文件后误解析项目 src 目录的同名工具。
    action = char(string(action));
    switch action
        case 'boundary_ray_paths'
            [varargout{1:nargout}] = mono_boundary_ray_paths(varargin{:});
        case 'surface_direct_paths'
            [varargout{1:nargout}] = mono_surface_direct_paths(varargin{:});
        case 'flat_boundary_paths'
            [varargout{1:nargout}] = mono_flat_boundary_paths(varargin{:});
        case 'bellhop_settings'
            [varargout{1:nargout}] = sonar_bellhop_settings(varargin{:});
        case 'bellhop_executable'
            [varargout{1:nargout}] = project_bellhop_executable(varargin{:});
        case 'thorp_absorption'
            [varargout{1:nargout}] = sonar_thorp_absorption(varargin{:});
        case 'read_legacy_params'
            [varargout{1:nargout}] = read_legacy_reverberation_params(varargin{:});
        case 'boundary_pair_windows'
            [varargout{1:nargout}] = mono_boundary_pair_windows(varargin{:});
        case 'pulse_bins'
            [varargout{1:nargout}] = mono_reverberation_pulse_bins(varargin{:});
        case 'sound_speed_profile_for_depth'
            [varargout{1:nargout}] = sound_speed_profile_for_depth(varargin{:});
        case 'sum_levels_db'
            [varargout{1:nargout}] = sum_levels_db(varargin{:});
        case 'spatial_scan'
            [varargout{1:nargout}] = sonar_reverberation_spatial_scan(varargin{:});
        otherwise
            error('sonar:UnknownTestAction', '未知的独立版测试入口：%s', action);
    end
end
