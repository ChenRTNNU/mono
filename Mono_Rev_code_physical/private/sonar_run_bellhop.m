function [output, executable] = sonar_run_bellhop(working_dir, case_name, executable)
% 功能  在算例目录调用显式定位的 Bellhop 可执行程序。
% 输入  working_dir 为目录路径，case_name 为无路径的算例根名，可选 executable 为程序路径，省略或为空时由 sonar_bellhop_executable 显式定位。
% 输出  output 为命令行文本，可选第二输出 executable 为实际执行的绝对路径。
% 逻辑  先显式校验并规范化可执行文件路径与算例名，切换目录并调用程序，退出状态异常时报错，结束后恢复调用目录。
%SONAR_RUN_BELLHOP 临时切换到算例目录调用 Bellhop，结束或异常退出时恢复原工作目录。
%   不提供 executable 时，通过 project_bellhop_executable('') 定位工程核准版本，不依赖 which('bellhop.exe')。
    if nargin < 3 || isempty(executable)
        executable = project_bellhop_executable('');
    else
        executable = project_bellhop_executable(executable);
    end
    if isempty(regexp(case_name,'^[A-Za-z0-9_.-]+$','once'))
        error('sonar:BellhopCaseName','Use a short Bellhop basename without path or shell characters.');
    end
    old_dir = pwd;
    directory_cleanup = onCleanup(@() cd(old_dir)); %#ok<NASGU>
    cd(working_dir);
    % 只传根名而不带 .env，因为本机 bellhop.exe 会自动追加扩展名。
    [status,output] = system(sprintf('"%s" "%s"',executable,case_name));
    if status~=0
        error('sonar:BellhopFailed','Bellhop failed (%d): %s',status,output);
    end
end
