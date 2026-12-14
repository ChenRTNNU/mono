function validate_map_modes(out,site,modes)
% 真实海域整圆验算。每个场景使用独立工作目录，保留紧凑线性功率供复核。
    root=fileparts(fileparts(mfilename('fullpath')));
    previous=path; restore=onCleanup(@()path(previous));
    addpath(root,fullfile(root,'Mono_Rev_code_physical'),'-begin');
    if nargin<3, modes={'quick','balanced'}; end
    cases=[122.8 30.9 24 .4 .5;115 19 36 1 1.25;124 35 24 .6 .75;122.8 30.9 1 1 1.3; ...
        114.6 21.5 36 1 1.25;122.8 30.9 24 20 32;115 19 36 5 6.4];
    p=cases(site,:);
    s=mono_reverb_map_environment('defaults');
    % 固定历史对照条件，避免新的 App 默认深度或补射策略改变逐元素基准。
    s.tx_depth_m=15;s.rx_depth_m=15;
    if site==4, s.options.ReverberationReduceRefinement=false; end
    s.longitude=p(1);s.latitude=p(2);s.bearing_count=p(3);
    s.maximum_range_km=p(4);s.duration_s=p(5);s.display_window_s=.05;
    if site==6, s.display_window_s=.5; end
    env=mono_reverb_map_environment('preview',s);
    fprintf('ENV site=%d lon=%g lat=%g depth_m=%.3f bearings=%d km=%g duration_s=%g\n', ...
        site,p(1),p(2),env.source_depth_m,p(3),p(4),p(5));
    for i=1:numel(modes)
        s.computation_mode=modes{i};
        [cfg,env]=mono_reverb_map_environment('prepare',s,env);
        assert(cfg.options.ReverberationBatchLimitMiB==320);
        dest=fullfile(out,sprintf('site%d_%s',site,modes{i}));
        start=tic;
        r=fun_computation_RL_Main(cfg,dest,@(n,N)progress(modes{i},n,N,start));
        elapsed=toc(start);
        domain=r.domain_status_by_bearing;
        coverage=r.time_domain_complete;
        if site==6
            assert(all(ismember(domain,{'complete','coastal_depth_cutoff'})));
            assert(isequal(coverage,r.time_s<=min(r.time_domain_limit_s_by_bearing)+1e-10));
            fprintf('COVERAGE coastal=%d valid_bins=%d/%d\n',nnz(strcmp(domain,'coastal_depth_cutoff')),nnz(coverage),numel(coverage));
        else
            assert(r.domain_complete && all(coverage));
        end
        assert(~r.boundary_sampling_passed && ~r.boundary_sampling_checked && ~r.spatial_convergence.checked);
        quality=mono_reverb_map_quality(r);
        assert(strcmp(quality.csv.computation_mode,modes{i}) && quality.csv.spatial_status=="unchecked");
        assert(numel(r.radials)==p(3) && all(~cellfun(@isempty,r.radials)));
        assert(isempty(dir(fullfile(dest,'*.ray'))));
        surface=zeros(1,numel(r.map_time_edges_s)-1); bottom=surface;
        values=cell(size(r.radials)); edges=cell(size(r.radials));
        beams=zeros(p(3),1); launches=beams; peak=beams; missing=beams; counts=beams; steps=beams;
        for k=1:p(3)
            a=r.radials{k}; q=a.path_quality;
            assert(~q.accepted && ~q.checked && isempty(q.history));
            balanced=strcmp(modes{i},'balanced');
            beams(k)=q.final_beam_count; steps(k)=q.final_ray_step_m;
            assert(beams(k)==721+720*balanced);
            counts(k)=numel(a.range_km);
            assert(counts(k)==(1+balanced)*a.spatial_grid_info.cell_count);
            launches(k)=q.transmit.bellhop_launches; peak(k)=a.peak_batch_bytes/2^20;
            missing(k)=q.transmit.unresolved_count;
            if ~balanced, assert(q.transmit.ray_count==721); end
            values{k}=cat(3,a.surface_cell_power,a.bottom_cell_power);
            edges{k}=a.range_edges_km;
            assert(all(isfinite(values{k}) & values{k}>=0,'all'));
            surface=surface+sum(a.surface_cell_power,1);
            bottom=bottom+sum(a.bottom_cell_power,1);
        end
        y=10.^([r.surface_relative_db;r.bottom_relative_db]/10);
        assert(all(isfinite(y),'all') && sum(y(1,:))>0);
        minDepth=min(cellfun(@(b)min(b(:,2)),cfg.terrain_km_m));
        earliest=max(0,2*minDepth-s.tx_depth_m-s.rx_depth_m)/max(cfg.ssp_m_mps(:,2));
        fprintf('BOTTOM earliest_bound_s=%.6g power_sum=%.6g\n',earliest,sum(y(2,:)));
        if earliest>=s.duration_s
            assert(all(y(2,:)==0) && all(bottom==0));
        else
            assert(sum(y(2,:))>0);
        end
        bins=round(s.display_window_s/s.options.ReverberationTimeStepS);
        z=[surface;bottom]; averaged=[mean(reshape(y(1,:),bins,[]));mean(reshape(y(2,:),bins,[]))];
        rel=sum(abs(z-averaged),2)./max(realmin,sum(averaged,2));
        assert(all(rel<1e-10));
        reuse=r.reused_from_bearing_index;
        if site==4
            ref=fullfile(root,'validation','range_comparison_20261213','km1');
            if isfile(fullfile(ref,'full.mat'))
                if balanced
                    d=load(fullfile(ref,'full.mat'),'samples');sample=d.samples.s1_fan1_step;
                else
                    d=load(fullfile(ref,'neither.mat'),'samples');sample=d.samples.s0_fan0;
                end
                assert(isequal(sample.map_power,values{1}) && isequal(sample.edges,edges{1}));
                assert(max(abs(y-sample.power),[],'all')<1e-16);
                fprintf('PARITY %s PASS\n',modes{i});
            end
        end
        save([dest '.mat'],'s','cfg','elapsed','y','values','edges','beams','steps','missing', ...
            'counts','launches','peak','reuse','rel','quality','domain','coverage');
        fprintf('DONE %s seconds=%.3f solved=%d reused=%d launches=%d peakMiB=%.2f residual=%.3g nonresolved=%d\n', ...
            modes{i},elapsed,nnz(reuse==0),nnz(reuse),sum(launches(reuse==0)),max(peak),max(rel),nnz(missing));
    end
    fprintf('MAP_MODES_PASS site=%d\n',site);
end

function progress(mode,n,N,start)
    fprintf('PROGRESS %s %d/%d seconds=%.2f\n',mode,n,N,toc(start));
end
