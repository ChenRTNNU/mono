function scattering = fun_Scatter_intensity_Lambert2D_top(incident, reciprocal, mu_db)
% 功能  计算海面经验散射截面密度（保留已声明的 sin^2(theta_i)*sin^2(theta_r) 模型）。
% 输入  incident、reciprocal 为水侧入射及互易接收掠射角数组（度，[0, 90]），
%       mu_db 为散射强度参数（dB，支持 -Inf 关闭海面散射，上限 10*log10(3/(2*pi)) dB）。
% 输出  scattering 为 numel(incident)×numel(reciprocal) 的线性散射截面密度矩阵（sr^-1）。
% 说明  保留历史函数名 Lambert2D_top，但采用已声明经验核 10^(mu_db/10)*sin^2(theta_i)*sin^2(theta_r)
%       （单基地为 sin^4(theta)），非标准 Lambert 定律 sin(theta_i)*sin(theta_r)，且不含风速或频率依赖。
    validateattributes(incident, {'numeric'}, {'real','finite','>=',0,'<=',90});
    validateattributes(reciprocal, {'numeric'}, {'real','finite','>=',0,'<=',90});
    validateattributes(mu_db, {'numeric'}, {'scalar','real','nonnan'});
    surface_limit = 3 / (2 * pi);
    surface_limit_db = 10 * log10(surface_limit);
    assert(mu_db <= surface_limit_db, 'sonar:ScatteringEnergy', ...
        '海面经验散射系数须不大于 3/(2*pi)，对应 %.6f dB。', surface_limit_db);
    strength = min(surface_limit, 10^(double(mu_db) / 10));
    scattering = strength * (sind(double(incident(:))).^2) * (sind(double(reciprocal(:))).^2).';
end
