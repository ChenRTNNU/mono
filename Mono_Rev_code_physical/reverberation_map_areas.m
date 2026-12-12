function result=reverberation_map_areas(result)
%REVERBERATION_MAP_AREAS Explicit sector and full-ring area conventions.
% Main/aggregate results contain already weighted map powers but historically
% retained unweighted full-ring areas. This idempotent upgrade changes areas
% only, never power. It also applies when map time series were not retained.
% Independent low-level radial results keep full-ring areas; aggregate them
% in result.radials with an explicit result.sector_weight before calling.
    if ~isfield(result,'sector_weight') || ~isfield(result,'radials'), return; end
    validateattributes(result.sector_weight,{'numeric'},{'real','finite','scalar','>',0,'<=',1});
    w=result.sector_weight;
    any_area=false;
    for k=1:numel(result.radials)
        r=result.radials{k};
        if isempty(r), continue; end
        radial_has_area=false;
        for component={'surface','bottom'}
            name=component{1}; original=[name '_cell_area_m2'];
            if ~isfield(r,original), continue; end
            radial_has_area=true;
            full=['full_ring_' original]; sector=[name '_sector_cell_area_m2'];
            if ~isfield(r,full)
                if isfield(r,'cell_area_reference') && strcmp(r.cell_area_reference,'sector')
                    r.(full)=r.(original)/r.cell_sector_weight;
                else
                    r.(full)=r.(original);
                end
            end
            r.(sector)=w*r.(full);
            r.(original)=r.(sector);
        end
        if radial_has_area
            r.cell_area_reference='sector'; r.cell_area_units='m2'; r.cell_sector_weight=w;
            if isfield(r,'surface_cell_power'), r.cell_power_reference='sector'; end
        end
        any_area=any_area || radial_has_area;
        result.radials{k}=r;
    end
    if any_area
        result.cell_area_schema_version=2;
        result.cell_area_reference='sector'; result.cell_area_units='m2';
    end
end
