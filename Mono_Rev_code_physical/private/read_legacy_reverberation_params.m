function platforms = read_legacy_reverberation_params(param_file)
%READ_LEGACY_REVERBERATION_PARAMS 读取旧绘图脚本所用的 DAT 或 MAT 输入。
%   返回的平台参数按原单位保存。海底衰减 zb_alpha 仍为 dB/(m·kHz)。
    [~,~,extension]=fileparts(param_file);
    template=struct('freq',[],'r_d',[],'s_d',[],'ranges',[],'terrain',[], ...
        'sspDepth',{{}},'sspSpeed',{{}},'zb_soundspeed',[],'button_mi',[],'zb_alpha',[]);
    switch lower(extension)
        case '.dat'
            platforms=read_dat(param_file,template);
        case '.mat'
            platforms=read_mat(param_file,template);
        otherwise
            error('sonar:LegacyParameterFile','旧参数文件须为 DAT 或 MAT 格式。');
    end
    for k=1:numel(platforms)
        p=platforms(k);
        validateattributes([p.freq,p.zb_soundspeed,p.button_mi],{'numeric'},{'real','finite','positive'});
        validateattributes([p.s_d,p.r_d,p.zb_alpha],{'numeric'},{'real','finite','nonnegative'});
        validateattributes(p.ranges,{'numeric'},{'real','finite','nonnegative','increasing'});
        validateattributes(p.terrain,{'numeric'},{'real','finite'});
        for j=1:numel(p.sspDepth)
            z=p.sspDepth{j}; c=p.sspSpeed{j};
            assert(numel(z)>=2 && numel(z)==numel(c) && isreal(z) && isreal(c) && ...
                all(isfinite(z) & z>=0) && all(diff(z)>0) && all(isfinite(c) & c>0), ...
                'sonar:LegacyParameterSSP','平台 %d、方位 %d 的声速剖面无效。',k,j);
        end
    end
end

function platforms = read_dat(file,template)
    % DAT 采用小端序，头部记录平台数和方位数，随后按平台依次存放数据。
    fid=fopen(file,'rb','ieee-le');
    assert(fid>=0,'sonar:LegacyParameterFile','无法打开 DAT 参数文件 %s。',file);
    close_file=onCleanup(@()fclose(fid));
    assert(fseek(fid,0,'eof')==0,'sonar:LegacyParameterFile','无法读取 DAT 文件大小。');
    file_size=ftell(fid);
    frewind(fid);
    counts=read_exact(fid,2,'int32',file_size);
    n_platforms=counts(1); n_azimuths=counts(2);
    % 每个平台至少有两点地形，每个方位至少有两点声速剖面。
    assert(n_platforms>0 && n_azimuths>0 && n_platforms*(88+52*n_azimuths)<=file_size-8, ...
        'sonar:LegacyParameterData','DAT 平台数、方位数或文件长度无效。');
    platforms=repmat(template,1,n_platforms);
    for k=1:n_platforms
        head=read_exact(fid,3,'double',file_size);
        n_ranges=read_exact(fid,1,'int32',file_size);
        assert(n_ranges>=2,'sonar:LegacyParameterData','平台 %d 的距离采样不足两点。',k);
        ranges=read_exact(fid,n_ranges,'double',file_size).';
        terrain=reshape(read_exact(fid,n_ranges*n_azimuths,'double',file_size),n_ranges,n_azimuths).';
        [depth,speed]=deal(cell(1,n_azimuths));
        for j=1:n_azimuths
            n_ssp=read_exact(fid,1,'int32',file_size);
            assert(n_ssp>=2,'sonar:LegacyParameterSSP','平台 %d、方位 %d 的声速采样不足两点。',k,j);
            depth{j}=read_exact(fid,n_ssp,'double',file_size).';
            speed{j}=read_exact(fid,n_ssp,'double',file_size).';
        end
        % 海况与横波字段在文件内占位，旧绘图和当前混响模型均未使用。
        read_exact(fid,1,'int32',file_size);
        bottom=read_exact(fid,5,'double',file_size);
        platforms(k)=struct('freq',head(1),'r_d',head(2),'s_d',head(3), ...
            'ranges',ranges,'terrain',terrain,'sspDepth',{depth},'sspSpeed',{speed}, ...
            'zb_soundspeed',bottom(1),'button_mi',bottom(3),'zb_alpha',bottom(4));
    end
    assert(ftell(fid)==file_size,'sonar:LegacyParameterData','DAT 参数文件存在未识别的尾部数据。');
end

function values = read_exact(fid,count,precision,file_size)
    width=8;
    if strcmp(precision,'int32'), width=4; end
    assert(count*width<=file_size-ftell(fid),'sonar:LegacyParameterData','DAT 参数文件数据不完整。');
    [values,n_read]=fread(fid,count,precision);
    assert(n_read==count,'sonar:LegacyParameterData','DAT 参数文件数据不完整。');
end

function platforms = read_mat(file,template)
    data=load(file);
    scalars={'freq_work','r_d','s_d','Nr','zb_soundspeed','button_mi','zb_alpha'};
    arrays={'Nrs','Terrain_dat','ssp_d','ssp_s'};
    required=[scalars arrays];
    missing=required(~isfield(data,required));
    if ~isempty(missing)
        error('sonar:LegacyParameterData','MAT 参数文件缺少字段 %s。',strjoin(missing,', '));
    end
    n_platforms=numel(data.freq_work);
    n_azimuths=size(data.Terrain_dat,2);
    for k=1:numel(scalars)
        validateattributes(data.(scalars{k}),{'numeric'},{'vector','nonempty','numel',n_platforms});
    end
    for k=1:numel(arrays)
        validateattributes(data.(arrays{k}),{'numeric'},{'nonempty','real'});
    end
    assert(size(data.Nrs,1)==n_platforms && size(data.Terrain_dat,1)==n_platforms && ...
        size(data.ssp_d,1)==n_platforms && size(data.ssp_d,2)==n_azimuths && ...
        isequal(size(data.ssp_d),size(data.ssp_s)), ...
        'sonar:LegacyParameterData','MAT 平台数、方位数或剖面数组尺寸不一致。');
    platforms=repmat(template,1,n_platforms);
    for k=1:n_platforms
        n_ranges=double(data.Nr(k));
        validateattributes(n_ranges,{'numeric'},{'real','finite','integer','>=',2, ...
            '<=',min(size(data.Nrs,2),size(data.Terrain_dat,3))});
        ranges=double(reshape(data.Nrs(k,1:n_ranges),1,[]));
        terrain=double(reshape(data.Terrain_dat(k,:,1:n_ranges),n_azimuths,n_ranges));
        [depth,speed]=deal(cell(1,n_azimuths));
        for j=1:n_azimuths
            z=double(reshape(data.ssp_d(k,j,:),1,[]));
            c=double(reshape(data.ssp_s(k,j,:),1,[]));
            % 样例的 ssp_len 每个平台只保存最后一个方位的长度。
            % 各方位的有效长度独立确定，只去掉末尾同时为零的填充。
            last=find(z~=0 | c~=0,1,'last');
            if isempty(last), last=0; end
            depth{j}=z(1:last);
            speed{j}=c(1:last);
        end
        platforms(k)=struct('freq',double(data.freq_work(k)),'r_d',double(data.r_d(k)), ...
            's_d',double(data.s_d(k)),'ranges',ranges,'terrain',terrain, ...
            'sspDepth',{depth},'sspSpeed',{speed},'zb_soundspeed',double(data.zb_soundspeed(k)), ...
            'button_mi',double(data.button_mi(k)),'zb_alpha',double(data.zb_alpha(k)));
    end
end
