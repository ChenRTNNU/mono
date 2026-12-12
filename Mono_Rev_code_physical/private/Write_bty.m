function Write_bty(filename,dep)
% 功能  写入 Bellhop 分段线性海底剖面。
% 输入  filename 为不带扩展名的路径根名，dep 为至少两行的 N×2 数值矩阵，列分别为距离（km）和水深（m）。
% 输出  无返回。写入同根名 .bty 文件。
% 逻辑  检查距离非负递增、深度为正且文本舍入不破坏顺序，再写入插值标识、点数和采样点。
%WRITE_BTY 将海底剖面写入 Bellhop 的 .bty 地形文件。
%   filename：不含扩展名的路径根名，自动追加 .bty。
%   dep：N×2 数组，第一列为水平距离（km），第二列为向下为正的水深（m）。
%   文件依次写入插值标识 'L'（分段线性）、点数和各距离/水深对。
%   本函数无返回值；与 Writeenv_bellhop 生成的同根名 .env 文件配套使用。
    validateattributes(dep,{'numeric'},{'real','finite','2d','ncols',2,'nonempty'});
    if size(dep,1)<2 || any(diff(dep(:,1))<=0) || dep(1,1)<0 || any(dep(:,2)<=0)
        error('sonar:InvalidBathymetry','BTY requires increasing nonnegative ranges and positive water depths.');
    end
    body=sprintf('%.17g %.17g\n',dep.');
    written=reshape(sscanf(body,'%f'),2,[]).';
    if any(diff(written(:,1))<=0)
        error('sonar:BathymetryPrecision','Serialized BTY ranges must remain strictly increasing.');
    end
    fid=fopen([filename '.bty'],'w');
    if fid<0, error('sonar:BathymetryWrite','Cannot create BTY file: %s',filename); end
    cleanup=onCleanup(@()fclose(fid));
    fprintf(fid,'''L''\n%d\n%s',size(dep,1),body);
end
