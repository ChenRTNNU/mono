function scattering = fun_Scatter_intensity_Lambert3D_bot(water_speed, bottom, incident, reciprocal, roughness, mu_db, tangent_i, tangent_r)
% 功能  计算海底组合双基地散射截面密度：Lambert 漫散射 + Smith-Sancer 遮蔽的 Kirchhoff 几何光学粗糙微元项。
% 输入  water_speed 为散射点局地水声速（m/s，兼容传入 2×N 声速剖面取末点），
%       bottom 为 Bellhop 海底参数向量（3:声速 m/s, 4:密度 g/cm^3, 5:衰减 dB/波长），
%       incident、reciprocal 为局部宏底面水侧掠射角数组（度，[0, 90]），
%       roughness 为 2D 各向同性高斯粗糙微元单轴（1D）RMS 斜率 s >= 0（0 明确表示关闭粗糙项），
%       mu_db 为漫散射参数（dB，<= -10*log10(pi)，-Inf 关闭漫散射），
%       可选 7 参数传方位差余弦 cos_azimuth（[-1,1]，-1 后向/+1 前向），
%       可选 8 参数传两腿朝向散射点的带符号切向投影 tangent_i、tangent_r（[-1,1]）。
% 输出  scattering 为 numel(incident)×numel(reciprocal) 单位物理宏面积、单位立体角散射截面（sr^-1）。
% 契约  见 bottom_scattering_contract.md（model_revision='physical_boundary_paths_v2'）：
%       sigma = mu_b*sin(ti)*sin(tr) + (1 - pi*mu_b) * S_bi(ti,tr;s) * |V(theta_loc)|^2/(8*pi*s^2) * (1+q)^2 * exp(-q/(2*s^2))。
%       全局满足互易性与半球无源通量守恒（无需逐点削顶）；注意几何光学近似在低频工况下未经物理标定。
    if ~isscalar(water_speed), water_speed = water_speed(2, end); end
    validateattributes(water_speed, {'numeric'}, {'scalar','real','finite','positive'});
    validateattributes(incident, {'numeric'}, {'real','finite','>=',0,'<=',90});
    validateattributes(reciprocal, {'numeric'}, {'real','finite','>=',0,'<=',90});
    validateattributes(roughness, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(mu_db, {'numeric'}, {'scalar','real','nonnan'});

    incident = double(incident(:));
    reciprocal = double(reciprocal(:));
    si = sind(incident);
    sr = sind(reciprocal);
    normal_product = si * sr.';
    diffuse_limit = 1 / pi;
    diffuse_limit_db = -10 * log10(pi);
    assert(mu_db <= diffuse_limit_db, 'sonar:ScatteringEnergy', ...
        '海底漫散射系数须不大于 1/pi，对应 %.6f dB。', diffuse_limit_db);
    diffuse_strength = min(diffuse_limit, 10^(double(mu_db) / 10));
    scattering = diffuse_strength * normal_product;
    if roughness == 0 || isempty(incident) || isempty(reciprocal), return; end

    rough_budget_fraction = max(0, 1 - pi * diffuse_strength);
    if rough_budget_fraction == 0, return; end

    if nargin == 7
        cos_azimuth = double(tangent_i);
        validateattributes(cos_azimuth, {'numeric'}, {'scalar','real','finite','>=',-1,'<=',1});
        ci = cosd(incident);
        cr = cosd(reciprocal).';
        tangent_change_sq = (ci - cr).^2 + 2 * (1 - cos_azimuth) * (ci * cr);
    else
        if nargin == 6
            tangent_i = cosd(incident);
            tangent_r = cosd(reciprocal);
        else
            assert(nargin == 8 && numel(tangent_i) == numel(incident) && ...
                numel(tangent_r) == numel(reciprocal), 'sonar:ScatteringGeometry', ...
                '两腿切向投影须分别与掠射角数组一致。');
            validateattributes(tangent_i, {'numeric'}, {'real','finite','>=',-1,'<=',1});
            validateattributes(tangent_r, {'numeric'}, {'real','finite','>=',-1,'<=',1});
        end
        % 实际出射方向与互易回程方向相反，故切向波矢差为两腿朝向散射点切向投影之和。
        tangent_change_sq = (double(tangent_i(:)) + double(tangent_r(:)).').^2;
    end

    vz = si + sr.';
    v_sq = tangent_change_sq + vz.^2;
    % 局地镜面微元掠射角：sin(theta_loc) = |k_s - k_i|/2 = 0.5*sqrt(v_parallel^2 + v_z^2)。
    sin_loc = min(1, 0.5 * sqrt(max(0, v_sq)));
    refl_power = sonar_bottom_reflection_power(water_speed, sin_loc, bottom);
    shadow = smith_sancer_shadowing(incident, reciprocal, double(roughness));

    valid = (vz > 0) & (refl_power > 0) & (shadow > 0);
    if any(valid, 'all')
        q = tangent_change_sq(valid) ./ (vz(valid).^2);
        s2 = double(roughness)^2;
        % 在对数域计算 Kirchhoff-GO 项，避免大 q 或小 s 时中间溢出。
        log_rough = log(rough_budget_fraction) + log(shadow(valid)) + ...
            log(refl_power(valid)) - log(8 * pi * s2) + ...
            2 * log1p(q) - 0.5 * q / s2;
        scattering(valid) = scattering(valid) + exp(log_rough);
    end
end

function shadow = smith_sancer_shadowing(incident_deg, reciprocal_deg, s)
    li = smith_lambda(incident_deg, s);
    lr = smith_lambda(reciprocal_deg, s);
    shadow = 1 ./ (1 + li + lr.');
    shadow(incident_deg <= 0, :) = 0;
    shadow(:, reciprocal_deg <= 0) = 0;
end

function lam = smith_lambda(angle_deg, s)
    lam = zeros(size(angle_deg));
    active = angle_deg > 0 & angle_deg < 90;
    if ~any(active), return; end
    v = tand(angle_deg(active)) ./ (sqrt(2) * s);
    % v > 27 时 exp(-v^2) < 1e-316，在双精度下 Lambda 精确为 0。
    small = v <= 27;
    if any(small)
        vs = v(small);
        val = max(0, 0.5 * exp(-vs.^2) .* (1 ./ (sqrt(pi) * vs) - erfcx(vs)));
        lam_active = zeros(size(v));
        lam_active(small) = val;
        lam(active) = lam_active;
    end
    lam(angle_deg <= 0) = Inf;
end
