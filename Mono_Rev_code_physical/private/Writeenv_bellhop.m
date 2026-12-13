function Writeenv_bellhop(filename,freq,ssp,sd,r,rd,zbox,rbox,para,Beam,Type,absorption_model,ray_step_m,bottom_bc,expanded_uniform)
% 功能  生成 Bellhop 算例的环境文件。
% 输入  filename 为路径根名，freq 为频率（Hz），ssp 为 2×N 深度与声速表，sd/rd 为源和接收深度（m），r 为接收距离（km），zbox/rbox 为计算框（m/km），para 为 10 项介质参数，Beam 为射线角设置，Type 为运行模式，可选 absorption_model（默认 'thorp'）、ray_step_m（默认 0 m）和 bottom_bc（默认 'A*'，可选 'R*' 刚性底用于零幅值截断几何追踪）。
% 输出  无返回。写入同根名 .env，与外部 .bty 配套。
% 逻辑  校验计算框深度和吸收设置，写入剖面、可选沉积层、收发网格及射线设置，写出范围和积分步长。
%WRITEENV_BELLHOP 将声速、源/接收点、海底参数和射线设置写入 Bellhop .env 文件。
%   filename：不含扩展名的文件根名；freq：频率（Hz）。
%   ssp：2×N 水体声速剖面，第一行深度（m），第二行声速（m/s）。
%   sd：Bellhop 声源深度（m）；r：接收距离向量（km）；rd：接收深度向量（m）。
%   主动两腿均令 sd=声呐深度、rd=目标深度；发射为实际源，接收使用互易虚拟源。
%   r 按“点数+起终点”写入并均匀展开；rd、sd 逐项写入，支持多深度缓存。
%   zbox/rbox：射线追踪计算框的深度上限（m）和距离上限（km）。
%   para 为 10 项环境参数向量：
%     1 水深(m)，2 介质层数(1/2)，3 海底声速(m/s)，4 海底密度(g/cm³)，
%     5 海底衰减(dB/波长)，6 沉积层厚度(m)，7/8 沉积层上/下界声速(m/s)，
%     9 沉积层密度(g/cm³)，10 沉积层衰减(dB/波长)；层数为 2 时写沉积层。
%   Beam=[-929,最小角,最大角,射线数] 表示均匀角度范围；否则 Beam 为逐条射线角度列表。
%   Type 为 Bellhop 运行类型，目标/噪声计算用 'IB' 或 'IB*' 输出 Gaussian 非相干 SHD。
%   ray_step_m 是可选的射线积分步长（m），默认 0 由 Bellhop 自动选择。
%   输出文件按 Bellhop 规定顺序写入，无 MATLAB 返回值；同根名 .bty 提供海底地形。

% 在创建文件前校验计算框。两层介质时还要覆盖沉积层下界；声源和接收点
% 同样不得位于 ZBOX 上或其下方，否则 Bellhop 会合法运行却提前终止声线。
validateattributes(zbox, {'numeric'}, {'real','finite','positive','scalar'});
if numel(para) < 10
    error('sonar:BellhopEnvironmentParameters', ...
        'Bellhop environment parameter vector must contain 10 values.');
end
deepest_physical_boundary_m = para(1);
if para(2) == 2
    deepest_physical_boundary_m = para(1) + para(6);
end
deepest_required_m = max([deepest_physical_boundary_m; sd(:); rd(:)]);
if zbox <= deepest_required_m
    error('sonar:BellhopDepthBox', ...
        ['Bellhop ZBOX (%.6g m) must be deeper than every physical ', ...
        'boundary, source, and receiver (deepest %.6g m).'], ...
        zbox, deepest_required_m);
end

if nargin<12 || isempty(absorption_model), absorption_model='thorp'; end
if nargin<13 || isempty(ray_step_m), ray_step_m=0; end
if nargin<14 || isempty(bottom_bc), bottom_bc='A*'; end
absorption_model=validatestring(absorption_model,{'thorp','none'});
validateattributes(ray_step_m,{'numeric'},{'real','finite','nonnegative','scalar'});
bottom_bc=validatestring(char(bottom_bc),{'A*','R*'});
fid=fopen([filename '.env'],'w');
if fid<0, error('sonar:EnvironmentFile','Cannot write ENV file.'); end
cleanup=onCleanup(@()fclose(fid));
title_text=regexprep(char(filename),'[\r\n]+',' ');
title_text=strrep(title_text,'''','''''');
fprintf(fid,'''%s''\r\n',title_text);
fprintf(fid,'%f\r\n',freq);%频率
% 写入介质层数及水面/水体配置，水体深度由 para(1) 给出。
fprintf(fid,'%i\r\n',para(2));%介质的层数
top_option='CVW';
if strcmp(absorption_model,'thorp'), top_option='CVWT'; end
fprintf(fid,'''%s''\r\n',top_option);
fprintf(fid,'%i %f %f\r\n',0,0,para(1));%海深
% 水体：逐深度写入声速采样点。
for i=1:max(size(ssp))
    fprintf(fid,'%f %f/\r\n',ssp(1,i),ssp(2,i));
end
% 可选沉积层：用上下界声速及统一密度/衰减描述第二介质层。
if para(2)==2
    fprintf(fid,'%i %f %f\r\n',0,0,para(1)+para(6));% 第二介质层下界深度
    fprintf(fid,'%f %f %f %f %f %f\r\n',para(1),para(7),0,para(9),para(10),0);
    fprintf(fid,'%f %f %f %f %f %f\r\n',para(1)+para(6),para(8),0,para(9),para(10),0);
end
% 海底边界：'A*' 使用声学半空间参数与外部 .bty；'R*' 为刚性底与外部 .bty（无幅值衰减，不读半空间行）。
fprintf(fid,'''%s'' 0\r\n',bottom_bc);
if strcmp(bottom_bc,'A*')
    fprintf(fid,'%f %f %f %f %f /\r\n',para(1),para(3),0,para(4),para(5));
end
% 声源深度、接收深度、接收距离；长度给出采样数，斜杠表示该项结束。
fprintf(fid,'%d\r\n',length(sd));
fprintf(fid,'%f  ',sd);
fprintf(fid,'/\r\n');
fprintf(fid,'%d\r\n',length(rd));
fprintf(fid,'%f ',rd);
fprintf(fid,'/\r\n');
fprintf(fid,'%i\r\n',length(r));
fprintf(fid,'%f %f ',r(1),r(end));
fprintf(fid,'/\r\n');
% 运行类型与射线发射角设置。
fprintf(fid,'''%s''\r\n',Type);
if Beam(1)==-929% -929 表示由最小角、最大角和射线数生成均匀角度网格
    fprintf(fid,'%i  ',Beam(4));
    fprintf(fid,'\r\n');
    fprintf(fid,'%f  %f',Beam(2),Beam(3));
else     %标志项不为-929 依次给出各角度
    fprintf(fid,'%i  ',length(Beam));
    fprintf(fid,'\r\n');

    angle_format='%f ';
    if strncmp(Type,'RG',2), angle_format='%.16g '; end
    % Round-trip each double from the original Bellhop uniform grid.
    if nargin>=15 && expanded_uniform, angle_format='%.17g '; end
    for i=1:length(Beam)
        fprintf(fid,angle_format,Beam(i));
    end
end
fprintf(fid,'/\r\n');
% 最后一行依次为积分步长、深度计算框上限、距离计算框上限。
if ray_step_m==0
    step_text='0.000000';  % 保留默认 ENV 的原有格式。
else
    step_text=sprintf('%.16g',ray_step_m);
end
fprintf(fid,'%s  %f  %f ',step_text,zbox,rbox);
fprintf(fid,'\r\n');
return;
