function [results,figures] = plot_surface_bottom_total_reverberation(source,options)
%PLOT_SURFACE_BOTTOM_TOTAL_REVERBERATION 用修正模型逐平台绘制海面、海底和总混响。
%   默认画可编辑模板算例。也可传入旧 DAT/MAT、结果 MAT 或参数结构体。
%   对于旧参数文件，默认使用全部方位，AzimuthIndex 可选择一个方位。
%   Overrides 在导入或读取参数后覆盖指定的 cfg 字段，Overrides.options 按字段覆盖。
%   Overrides.receiver_depth_m=[] 令接收深度跟随发射深度。
%   已算结果 MAT 仅供绘图，result 可为单个平台或平台结构体数组。
%   SaveFigures 和 SaveMatData 用于另存 PNG 和三条曲线数据。
    arguments
        source = []
        options.PlatformToPlot = []
        options.AzimuthIndex = []
        options.Overrides (1,1) struct = struct()
        options.SaveFigures (1,1) logical = false
        options.SaveMatData (1,1) logical = false
        options.Visible (1,1) string {mustBeMember(options.Visible,["on","off"])} = "on"
    end

    if isempty(source)
        source=reverberation_param();
    end

    legacy=[]; saved=[];
    if isstruct(source)
        cfg=source;
    else
        [ok,info]=fileattrib(char(source));
        assert(ok && ~info.directory,'找不到输入文件 %s。',string(source));
        source=info.Name;
        [~,~,ext]=fileparts(source);
        vars=[];
        if strcmpi(ext,'.mat'), vars=whos('-file',source,'result'); end
        if ~isempty(vars)
            contents=load(source,'result');
            saved=contents.result;
        else
            legacy=read_legacy_reverberation_params(source);
        end
    end
    assert(isempty(saved) || isempty(fieldnames(options.Overrides)), ...
        'sonar:OverrideSavedResult', '结果 MAT 中的曲线已经计算完成。请传入原参数后使用 Overrides。');

    platform_count=max([1,numel(legacy),numel(saved)]);
    selected=options.PlatformToPlot;
    if isempty(selected), selected=1:platform_count; end
    validateattributes(selected,{'numeric'},{'real','finite','integer','vector','>=',1,'<=',platform_count});
    selected=selected(:).';
    results=cell(1,numel(selected));
    figures=gobjects(1,numel(selected));
    for k=1:numel(selected)
        id=selected(k);
        suffix='';
        if ~isempty(saved)
            result=saved(id);
            new_output_dir=fileparts(source);
        else
            if ~isempty(legacy)
                cfg=legacy_config(legacy(id),options.AzimuthIndex);
                if ~isempty(options.AzimuthIndex), suffix=sprintf('_azimuth_%d',options.AzimuthIndex); end
            end
            result=fun_computation_RL_Main(apply_overrides(cfg,options.Overrides));
            new_output_dir=result.output_dir;
        end

        t=result.time_s(:);
        RL_surface=result.surface_relative_db(:);
        RL_bottom=result.bottom_relative_db(:);
        RL_total=result.total_relative_db(:);
        data=[RL_surface,RL_bottom,RL_total];
        data(~isfinite(data))=NaN; % 绘图空值与磁盘数据的状态分开处理。

        figures(k)=draw_curves(t,data,result,id,options.Visible);
        stem=fullfile(new_output_dir,sprintf('reverb_components_platform_%d%s',id,suffix));
        if options.SaveFigures
            exportgraphics(figures(k),[stem '.png'],'Resolution',150);
        end
        if options.SaveMatData
            save([stem '.mat'],'t','RL_surface','RL_bottom','RL_total');
        end
        results{k}=result;
        if options.SaveFigures || options.SaveMatData
            fprintf('平台 %d 图或数据的保存目录为 %s\n',id,new_output_dir);
        end
    end
    results=[results{:}];
end

function cfg = apply_overrides(cfg, overrides)
    if isempty(fieldnames(overrides)), return; end
    schema=reverberation_param();
    if isfield(overrides,'options')
        assert(isstruct(overrides.options) && isscalar(overrides.options), ...
            'sonar:InvalidOverrides', 'Overrides.options 须为标量结构体。');
        overrides.options=copy_fields(cfg.options,overrides.options,fieldnames(schema.options),'Overrides.options');
    end
    allowed=[fieldnames(schema);{'receiver_depth_m'}];
    cfg=copy_fields(cfg,overrides,allowed,'Overrides');
end

function config = copy_fields(config, overrides, allowed, label)
    names=fieldnames(overrides);
    unknown=setdiff(names,allowed);
    assert(isempty(unknown),'sonar:UnknownOverride', '%s 含未识别字段 %s。',label,strjoin(unknown,', '));
    for k=1:numel(names)
        field=names{k};
        config.(field)=overrides.(field);
    end
end

function cfg = legacy_config(p,index)
    count=size(p.terrain,1);
    if isempty(index)
        index=1:count;
    else
        validateattributes(index,{'numeric'},{'real','finite','scalar','integer','>=',1,'<=',count});
    end
    cfg=reverberation_param();
    cfg.source_depth_m=p.s_d;
    cfg.receiver_depth_m=p.r_d;
    cfg.range_step_km=0.1; % 旧样例以 100 m 为初始环带宽度上限。
    cfg.azimuth_deg=(index-1)*360/count;
    cfg.ssp_m_mps=cell(1,numel(index));
    cfg.terrain_km_m=cell(1,numel(index));
    for k=1:numel(index)
        j=index(k);
        cfg.ssp_m_mps{k}=[p.sspDepth{j}(:),p.sspSpeed{j}(:)];
        cfg.terrain_km_m{k}=[p.ranges(:),p.terrain(j,:).'];
    end

    cfg.options.CenterFrequencyHz=p.freq;
    cfg.options.BottomSoundSpeedMps=p.zb_soundspeed;
    cfg.options.BottomDensityGcm3=p.button_mi;
    % 将旧文件的 dB/(m·kHz) 换成当前 ENV 的 dB/波长。
    cfg.options.BottomAttenuationDbPerWavelength=p.zb_alpha*p.zb_soundspeed/1000;
end

function fig = draw_curves(t,data,result,platform,visibility)
    fig=figure('Name',sprintf('平台 %d 混响',platform),'Color','w','Visible',visibility);
    ax=axes(fig);
    hold(ax,'on');
    % 总混响先画，使与其重合时仍能看到海底红线。
    total=plot(ax,t,data(:,3),'k-','LineWidth',2.1);
    surface=plot(ax,t,data(:,1),'b-','LineWidth',1.2);
    bottom=plot(ax,t,data(:,2),'r-','LineWidth',1.2);
    grid(ax,'on'); box(ax,'on');
    xlabel(ax,'发射后时间 (s)'); ylabel(ax,'单位源相对混响级 (dB)');
    if isscalar(result.azimuth_deg)
        bearing=sprintf('%.1f° 方位',result.azimuth_deg);
    else
        bearing='全方位汇总';
    end
    heading=sprintf('平台 %d | %g Hz | %s',platform,result.params.options.CenterFrequencyHz,bearing);
    if isfield(result,'boundary_sampling_passed') && ~result.boundary_sampling_passed
        heading=[heading '（抽样检查未通过）'];
    end
    domain_incomplete=isfield(result,'domain_complete') && ~all(result.domain_complete(:));
    time_incomplete=isfield(result,'time_domain_complete') && ~all(result.time_domain_complete(:));
    if domain_incomplete || time_incomplete
        heading=[heading '（部分时窗散射域不完整）'];
    end
    title(ax,heading);
    legend(ax,[surface,bottom,total],{'海面混响','海底混响','总混响'},'Location','best');
    xlim(ax,[0,t(end)]);
end
