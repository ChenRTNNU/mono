function [radial,converged,gate_error,time_error]=mono_solve_bearing(args)
% 串行与本机进程池共用同一个物理求解入口。只接收一个方位的输入。
    [radial,converged,gate_error,time_error]=sonar_reverberation_spatial_scan( ...
        args{:},@fun_computation_RL_TimeAngle_ForMon2);
end
