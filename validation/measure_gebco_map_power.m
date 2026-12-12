function [bearing_table,window_table,closure]=measure_gebco_map_power(result)
    % 核对逐方位及整圆的三个分量在各个时窗的线性功率。
    edges=result.map_time_edges_s;
    dt=result.params.options.ReverberationTimeStepS;
    bin_edges=round(edges/dt);
    assert(all(abs(bin_edges*dt-edges)<1e-10) && bin_edges(1)==0 && ...
        bin_edges(end)==numel(result.time_s) && all(diff(bin_edges)>0));
    windows=numel(edges)-1;
    [first,last]=find(triu(true(windows)));
    n_bearings=numel(result.azimuth_deg);
    map=zeros(3,windows);
    bearing_error=zeros(n_bearings,3);
    bearing_deg=result.azimuth_deg(:);
    extent_km=result.radial_extent_km(:);
    required_km=result.required_scattering_range_km(:);
    domain_status=result.domain_status_by_bearing(:);
    ray_checked=false(n_bearings,1);
    ray_pass=ray_checked;
    spatial_checked=ray_checked;
    spatial_pass=ray_checked;
    cells=zeros(n_bearings,1);
    [final_rays,ray_step_m,density_db,shift_db,step_db,spatial_gate_db,spatial_time_db, ...
        unresolved_comparisons,support_changes]=deal(NaN(n_bearings,1));
    surface_linear=10.^(result.surface_relative_db_by_bearing/10)*result.sector_weight;
    bottom_linear=10.^(result.bottom_relative_db_by_bearing/10)*result.sector_weight;
    for k=1:n_bearings
        radial=result.radials{k};
        if ~isempty(radial)
            cells(k)=numel(radial.range_km);
            assert(isequal(size(radial.surface_cell_power),[cells(k),windows]));
            assert(isequal(size(radial.bottom_cell_power),[cells(k),windows]));
            assert(all(isfinite(radial.surface_cell_power) & radial.surface_cell_power>=0,'all'));
            assert(all(isfinite(radial.bottom_cell_power) & radial.bottom_cell_power>=0,'all'));
            quality=radial.path_quality;
            assert(strcmp(quality.method,'bellhop_boundary_ray_tubes'));
            ray_checked(k)=true;
            ray_pass(k)=quality.accepted;
            final_rays(k)=quality.final_beam_count;
            ray_step_m(k)=quality.final_ray_step_m;
            last_check=quality.history(end);
            density_db(k)=last_check.density_db;
            shift_db(k)=last_check.shift_db;
            step_db(k)=last_check.step_db;
            unresolved_comparisons(k)=sum(last_check.unresolved_counts);
            support_changes(k)=sum(last_check.support_changes);
            spatial_checked(k)=isfield(radial,'spatial_convergence');
            if spatial_checked(k)
                spatial_pass(k)=radial.spatial_convergence.converged;
                spatial_gate_db(k)=radial.spatial_convergence.gate_error_db;
                spatial_time_db(k)=radial.spatial_convergence.time_error_db;
            end
            contributions=[sum(radial.surface_cell_power,1);sum(radial.bottom_cell_power,1)];
        else
            contributions=zeros(2,windows);
        end
        contributions(3,:)=sum(contributions,1);
        map=map+contributions;
        curve=[surface_linear(k,:);bottom_linear(k,:);surface_linear(k,:)+bottom_linear(k,:)];
        [~,~,err]=window_closure(contributions,curve,bin_edges,first,last);
        bearing_error(k,:)=max(err,[],1);
    end
    bearing_table=table(bearing_deg,extent_km,required_km,domain_status,cells, ...
        ray_checked,ray_pass,final_rays,ray_step_m,density_db,shift_db,step_db, ...
        unresolved_comparisons,support_changes,spatial_checked,spatial_pass,spatial_gate_db,spatial_time_db);
    bearing_table.surface_closure=bearing_error(:,1);
    bearing_table.bottom_closure=bearing_error(:,2);
    bearing_table.total_closure=bearing_error(:,3);

    curve=10.^([result.surface_relative_db;result.bottom_relative_db;result.total_relative_db]/10);
    [map_windows,curve_windows,global_error]=window_closure(map,curve,bin_edges,first,last);
    complete=arrayfun(@(i)all(result.time_domain_complete(bin_edges(first(i))+1:bin_edges(last(i)+1))), ...
        (1:numel(first)).');
    window_table=table(edges(first).',edges(last+1).',last-first+1,complete, ...
        map_windows(:,1),curve_windows(:,1),global_error(:,1), ...
        map_windows(:,2),curve_windows(:,2),global_error(:,2), ...
        map_windows(:,3),curve_windows(:,3),global_error(:,3), ...
        'VariableNames',{'start_s','end_s','map_windows','domain_complete', ...
        'surface_map','surface_curve','surface_rel_error','bottom_map','bottom_curve','bottom_rel_error', ...
        'total_map','total_curve','total_rel_error'});
    closure=struct('global_error',global_error,'bearing_error',bearing_error);
end

function [mapped,expected,error]=window_closure(map,curve,bin_edges,first,last)
    mapped=zeros(numel(first),3);
    expected=mapped;
    for i=1:numel(first)
        indices=first(i):last(i);
        bin_count=diff(bin_edges(first(i):last(i)+1));
        mapped(i,:)=(map(:,indices)*bin_count.'/sum(bin_count)).';
        bins=bin_edges(first(i))+1:bin_edges(last(i)+1);
        expected(i,:)=mean(curve(:,bins),2).';
    end
    error=abs(mapped-expected)./max(expected,realmin);
end
