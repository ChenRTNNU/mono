function test_gebco_ray_replay(output_root)
%TEST_GEBCO_RAY_REPLAY 不运行 Bellhop，核查缓存选择、硬链接和独立验证副本。
    assert(~isfolder(output_root));
    source=fullfile(output_root,'archive');
    destination=fullfile(output_root,'work');
    mkdir(source);
    mkdir(destination);
    root=fileparts(fileparts(mfilename('fullpath')));
    replay_code=fullfile(output_root,'physical');
    gebco_ray_replay('install',root,replay_code);
    files={which('gebco_ray_replay'),which('validate_gebco_strict_bearings'), ...
        fullfile(replay_code,'private','sonar_run_bellhop.m'), ...
        fullfile(replay_code,'private','mono_boundary_ray_paths.m')};
    for k=1:numel(files)
        lint=checkcode(files{k},'-id');
        assert(~any(strcmp({lint.id},'PARSE')));
    end
    stem='bearing_000001_s0_fan0_tx';
    for ext={'.env','.bty','.sbp'}
        write_text(fullfile(source,[stem ext{1}]),'INPUT');
        copyfile(fullfile(source,[stem ext{1}]),fullfile(destination,[stem ext{1}]));
    end
    write_text(fullfile(source,[stem '.ray']),'RAW');
    write_text(fullfile(source,[stem '.prt']),sprintf('Tracing beam\n\n CPU Time =  0.781E-01s\n\n'));
    configured=fullfile(fileparts(root),'windows-bin-20201102','bellhop.exe');
    cfg=struct('index',1,'ray_dir',source,'sidecar_dir',source, ...
        'output_dir',destination,'expected_executable',configured);

    gebco_ray_replay('begin',cfg);
    assert(gebco_ray_replay('materialize',destination,stem,configured));
    destination_ray=fullfile(destination,[stem '.ray']);
    assert(strcmp(fileread(destination_ray),'RAW'));
    assert(gebco_ray_replay('invalidate',destination_ray));
    assert(isfile(fullfile(source,[stem '.ray'])) && ~isfile(destination_ray));
    stats=gebco_ray_replay('finish');
    assert(stats.invalid==1 && stats.hits==0);

    gebco_ray_replay('begin',cfg);
    write_text(fullfile(destination,[stem '.env']),'CHANGED');
    assert(~gebco_ray_replay('materialize',destination,stem,configured));
    copyfile(fullfile(source,[stem '.env']),fullfile(destination,[stem '.env']),'f');
    write_text(fullfile(source,[stem '.prt']),sprintf('Tracing beam only\n'));
    assert(~gebco_ray_replay('materialize',destination,stem,configured));
    stats=gebco_ray_replay('finish');
    assert(stats.hits==0 && stats.misses==2);
    fprintf('GEBCO_REPLAY_SMOKE_PASS\n');
end

function write_text(file,contents)
    handle=fopen(file,'w');
    assert(handle>=0);
    cleanup=onCleanup(@()fclose(handle));
    fprintf(handle,'%s',contents);
end
