function compare_balanced_refinement(out,site)
% 同一方位对照两种补射预算。site 为 1 时取当前默认点，2 时取历史东海浅水点。
    if nargin<2, site=1; end
    root=fileparts(fileparts(mfilename('fullpath')));
    previous=path; restore=onCleanup(@()path(previous));
    addpath(root,fullfile(root,'Mono_Rev_code_physical'),'-begin');
    if ~isfolder(out), mkdir(out); end
    [ok,attr]=fileattrib(out); assert(ok); out=attr.Name;
    settings=mono_reverb_map_environment('defaults');
    settings.computation_mode='balanced';
    settings.options.ReverberationTraceBatches=true;
    switch site
        case 1
            settings.longitude=112; settings.latitude=15;
            settings.tx_depth_m=100; settings.rx_depth_m=100;
            settings.maximum_range_km=5; settings.duration_s=6.4;
            settings.display_window_s=.5;
            settings.bearing_count=24; idx=2;
        case 2
            settings.longitude=122.8; settings.latitude=30.9;
            settings.tx_depth_m=15; settings.rx_depth_m=15;
            settings.maximum_range_km=1; settings.duration_s=1.3;
            settings.display_window_s=.05;
            settings.bearing_count=1; idx=1;
        otherwise
            error('请选择案例 1 或 2。');
    end
    cfg=mono_reverb_map_environment('prepare',settings);
    assert(cfg.options.ReverberationReduceRefinement);
    cfg.azimuth_deg=cfg.azimuth_deg(idx);
    cfg.terrain_km_m=cfg.terrain_km_m(idx);
    for k=1:2
        cfg.options.ReverberationReduceRefinement=(k==2);
        folder=tempname(out);
        t=tic;
        r=fun_computation_RL_Main(cfg,folder);
        elapsed(k)=toc(t);
        a=r.radials{1}; q=a.path_quality;
        assert(q.final_beam_count==1441 && ~q.checked && ~q.accepted);
        assert(isempty(dir(fullfile(folder,'*.ray'))));
        extra(k)=q.transmit.auxiliary_ray_count;
        curve{k}=r.total_relative_db;
        values{k}=cat(3,a.surface_cell_power,a.bottom_cell_power);
        edges{k}=a.range_edges_km;
        assert(all(isfinite(values{k}) & values{k}>=0,'all'));
        bins=round(cfg.map_window_s/cfg.options.ReverberationTimeStepS);
        y=10.^([r.surface_relative_db;r.bottom_relative_db]/10);
        for layer=1:2
            groups=ceil((1:size(y,2))'/bins);
            expected=accumarray(groups,y(layer,:)',[],@mean)';
            residual=sum(abs(sum(values{k}(:,:,layer),1)-expected))/max(realmin,sum(expected));
            assert(residual<1e-10);
        end
        fprintf('site=%d reduced=%d seconds=%.3f aux=%d launches=%d unresolved=%d peak_MiB=%.2f\n',...
            site,k==2,elapsed(k),extra(k),q.transmit.bellhop_launches, ...
            q.transmit.unresolved_count,a.peak_batch_bytes/2^20);
    end
    assert(isequal(edges{1},edges{2}) && extra(2)<extra(1));
    common=isfinite(curve{1}) & isfinite(curve{2});
    assert(any(common));
    db=sort(abs(curve{1}(common)-curve{2}(common)));
    changed=nnz(xor(isfinite(curve{1}),isfinite(curve{2})));
    l1=sum(abs(values{2}-values{1}),'all')/sum(values{1},'all');
    fprintf('speedup=%.3f max_dB=%.6g p95_dB=%.6g one_sided_bins=%d map_L1_pct=%.6g\n', ...
        elapsed(1)/elapsed(2),max(db),db(ceil(.95*numel(db))),changed,100*l1);
    fprintf('BALANCED_COMPARISON_PASS site=%d\n',site);
end
