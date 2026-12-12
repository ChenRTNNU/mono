function out=gebco_ray_replay(action,varargin)
%GEBCO_RAY_REPLAY 在验证工作区复用输入完全一致的 Bellhop 轨迹。
    persistent active
    out=[];
    switch action
        case 'install'
            install_copy(varargin{:});
        case 'begin'
            active=varargin{1};
            active.expected_executable=absolute_path(active.expected_executable);
            active.replayed=containers.Map('KeyType','char','ValueType','logical');
            active.invalidated=containers.Map('KeyType','char','ValueType','logical');
            active.hits=0;
            active.misses=0;
            active.invalid=0;
            active.started=tic;
        case 'finish'
            out=rmfield(active,{'replayed','invalidated','started'});
            out.elapsed_s=toc(active.started);
            active=[];
        case 'materialize'
            out=false;
            [folder,stem,executable]=deal(varargin{:});
            if isempty(active) || ~strcmpi(fullfile(folder,''),active.output_dir), return; end
            assert(strcmpi(executable,active.expected_executable), ...
                'mono:ReplayExecutable','验证用 Bellhop 可执行文件与配置不一致。');
            if isKey(active.invalidated,stem), return; end
            [out,reason]=materialize(active,stem);
            if out
                active.replayed(stem)=true;
                active.hits=active.hits+1;
            else
                active.misses=active.misses+1;
            end
            fprintf('GEBCO_RAY_REPLAY status=%s stem=%s elapsed_s=%.1f\n',reason,stem,toc(active.started));
        case 'invalidate'
            out=false;
            file=varargin{1};
            [folder,stem,ext]=fileparts(file);
            if isempty(active) || ~strcmpi(folder,active.output_dir) || ...
                    ~strcmpi(ext,'.ray') || ~isKey(active.replayed,stem)
                return;
            end
            active.invalidated(stem)=true;
            remove(active.replayed,stem);
            active.hits=active.hits-1;
            active.invalid=active.invalid+1;
            % 只释放本次工作区的文件名。归档文件和原始 sidecar 保持只读。
            if isfile(file), delete(file); end
            prt=fullfile(folder,[stem '.prt']);
            if isfile(prt), delete(prt); end
            fprintf('GEBCO_RAY_REPLAY status=reader_retry stem=%s elapsed_s=%.1f\n',stem,toc(active.started));
            out=true;
        otherwise
            error('mono:ReplayAction','未知的验证轨迹操作。');
    end
end

function install_copy(root,destination)
    % 注入代码限于单独的验证副本，并对切入点数量做精确核验。
    source=fullfile(root,'Mono_Rev_code_physical');
    mkdir(destination);
    mkdir(fullfile(destination,'private'));
    assert(copyfile(fullfile(source,'*.m'),destination));
    assert(copyfile(fullfile(source,'private','*.m'),fullfile(destination,'private')));
    runner=fullfile(destination,'private','sonar_run_bellhop.m');
    code=normalize_newlines(fileread(runner));
    point='    old_dir = pwd;';
    hook=sprintf([ ...
        '    if gebco_ray_replay(''materialize'',working_dir,case_name,executable)\n' ...
        '        output='''';\n' ...
        '        return;\n' ...
        '    end\n' ...
        '%s'],point);
    write_text(runner,replace_once(code,point,hook));

    path_solver=fullfile(destination,'private','mono_boundary_ray_paths.m');
    code=normalize_newlines(fileread(path_solver));
    point='    function rays_out=read_ray_file_all(file_path)';
    hook=sprintf([ ...
        '%s\n' ...
        '        try\n' ...
        '            rays_out=parse_ray_file_all(file_path);\n' ...
        '        catch err\n' ...
        '            if ~strcmp(err.identifier,''sonar:BoundaryRayRead'') || ~gebco_ray_replay(''invalidate'',file_path)\n' ...
        '                rethrow(err);\n' ...
        '            end\n' ...
        '            [~,stem]=fileparts(file_path);\n' ...
        '            sonar_run_bellhop(folder,stem,executable);\n' ...
        '            prt=fileread(fullfile(folder,[stem ''.prt'']));\n' ...
        '            assert(~contains(prt,{''FATAL ERROR'',''Insufficient storage for ray trajectory''},''IgnoreCase'',true), ...\n' ...
        '                ''sonar:BoundaryRayRead'',''Bellhop regeneration did not produce a complete ray file.'');\n' ...
        '            rays_out=parse_ray_file_all(file_path);\n' ...
        '        end\n' ...
        '    end\n\n' ...
        '    function rays_out=parse_ray_file_all(file_path)'],point);
    code=replace_once(code,point,hook);
    point='    function [sampled,file]=shoot_corner_angles(angles,round_number)';
    hook=sprintf([ ...
        '%s\n' ...
        '        before=diagnostics;\n' ...
        '        try\n' ...
        '            [sampled,file]=shoot_corner_angles_once(angles,round_number);\n' ...
        '        catch err\n' ...
        '            file=fullfile(folder,[sprintf(''%%s_corner_%%02d'',name,round_number) ''.ray'']);\n' ...
        '            if ~strcmp(err.identifier,''sonar:BoundaryRayRead'') || ~gebco_ray_replay(''invalidate'',file)\n' ...
        '                rethrow(err);\n' ...
        '            end\n' ...
        '            diagnostics=before;\n' ...
        '            [sampled,file]=shoot_corner_angles_once(angles,round_number);\n' ...
        '        end\n' ...
        '    end\n\n' ...
        '    function [sampled,file]=shoot_corner_angles_once(angles,round_number)'],point);
    write_text(path_solver,replace_once(code,point,hook));
end

function [hit,reason]=materialize(cfg,stem)
    hit=false;
    raw=fullfile(cfg.ray_dir,[stem '.ray']);
    old_base=fullfile(cfg.sidecar_dir,stem);
    new_base=fullfile(cfg.output_dir,stem);
    if ~isfile(raw) || ~isfile([old_base '.prt'])
        reason='cache_missing';
        return;
    end
    for extension={'.env','.bty','.sbp'}
        old_file=[old_base extension{1}];
        new_file=[new_base extension{1}];
        required=~strcmp(extension{1},'.sbp');
        if ~equal_sidecars(old_file,new_file,required)
            reason='inputs_differ';
            return;
        end
    end
    old_prt=[old_base '.prt'];
    report=fileread(old_prt);
    report_lines=regexp(strtrim(report),'\r\n|\n|\r','split');
    cpu_time='(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+\-]?\d+)?';
    complete=~isempty(regexp(report_lines{end},['^\s*CPU Time\s*=\s*' cpu_time '\s*s\s*$'],'once'));
    incomplete=any(contains(report,{'FATAL ERROR','Insufficient storage for ray trajectory'},'IgnoreCase',true));
    if ~complete || incomplete
        reason='invalid_prt';
        return;
    end
    destination=[new_base '.ray'];
    assert(~isfile(destination) && ~isfile([new_base '.prt']),'mono:ReplayOutputExists', ...
        '验证工作区已有待生成的传播结果。');
    raw_file=java.io.File(raw);
    destination_file=java.io.File(destination);
    try
        javaMethod('createLink','java.nio.file.Files',destination_file.toPath(),raw_file.toPath());
        reason='hardlink_hit';
    catch
        % 跨卷不支持硬链接。仅在能容纳这一份轨迹及工作余量时复制。
        workspace=java.io.File(cfg.output_dir);
        bytes=dir(raw);
        assert(workspace.getUsableSpace()>bytes.bytes+10*1024^3,'mono:ReplayDiskSpace', ...
            '验证工作区无法容纳复用这份轨迹。');
        assert(copyfile(raw,destination),'mono:ReplayCopy','无法复制经过审核的轨迹。');
        reason='copy_hit';
    end
    assert(copyfile(old_prt,[new_base '.prt']),'mono:ReplayCopy','无法复制传播报告。');
    hit=true;
end

function same=equal_sidecars(old_file,new_file,required)
    old_exists=isfile(old_file);
    new_exists=isfile(new_file);
    if ~old_exists || ~new_exists
        same=~required && ~old_exists && ~new_exists;
        return;
    end
    same=isequal(read_bytes(old_file),read_bytes(new_file));
end

function bytes=read_bytes(file)
    handle=fopen(file,'rb');
    assert(handle>=0,'mono:ReplayInputRead','无法读取传播输入文件。');
    cleanup=onCleanup(@()fclose(handle));
    bytes=fread(handle,Inf,'*uint8');
end

function path_out=absolute_path(path_in)
    [ok,attrs]=fileattrib(path_in);
    assert(ok,'mono:ReplayPath','验证指定路径不可读取。%s',path_in);
    path_out=attrs.Name;
end

function code=normalize_newlines(code)
    code=strrep(code,sprintf('\r\n'),sprintf('\n'));
end

function code=replace_once(code,point,hook)
    assert(numel(strfind(code,point))==1,'mono:ReplayAdapter','验证适配器与物理内核源码不匹配。');
    code=strrep(code,point,hook);
end

function write_text(file,code)
    handle=fopen(file,'w','n','UTF-8');
    assert(handle>=0,'mono:ReplayCopy','无法更新验证源码副本。');
    cleanup=onCleanup(@()fclose(handle));
    fprintf(handle,'%s',code);
end
