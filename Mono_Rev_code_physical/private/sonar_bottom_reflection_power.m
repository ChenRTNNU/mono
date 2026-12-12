function power = sonar_bottom_reflection_power(water_speed, sine_grazing, bottom)
% 功能  计算均匀流体海底半空间的平面波功率反射系数 |V(theta)|^2。
% 输入  water_speed 为散射点局地水声速（m/s），sine_grazing 为局部掠射角正弦数组 [0,1]，
%       bottom 为至少 5 项的 Bellhop 海底参数向量（第 3–5 项为声速 m/s、密度 g/cm^3、衰减 dB/波长）。
% 输出  power 为与 sine_grazing 同形的线性功率反射系数数组，范围 [0, 1]。
% 逻辑  按本机 Bellhop 'W' 单位复声速约定 c_P = c_b*(1+i*delta) 与水密度 1 g/cm^3
%       求 Rayleigh 复反射系数平方模，并处理声速匹配掠射极限。
%SONAR_BOTTOM_REFLECTION_POWER 与 Bellhop W 单位及传播反射公式一致的海底功率反射系数。
    validateattributes(water_speed, {'numeric'}, {'real','finite','positive'});
    validateattributes(sine_grazing, {'numeric'}, {'real','finite','>=',0,'<=',1});
    validateattributes(bottom, {'numeric'}, {'vector','real','finite'});
    assert(numel(bottom) >= 5 && all(bottom(3:4) > 0) && bottom(5) >= 0, ...
        'sonar:BottomReflectionParameters', '海底声速与密度须为正，衰减须非负。');

    sine = double(sine_grazing);
    c_w = double(water_speed);
    c_b = double(bottom(3));
    rho_b = double(bottom(4));
    atten_w = double(bottom(5));

    delta = atten_w * log(10) / (40 * pi);
    index = c_w ./ (c_b * (1 + 1i * delta));
    normal = sqrt((index - 1) .* (index + 1) + sine.^2);
    evanescent = imag(normal) > 0;
    normal(evanescent) = conj(normal(evanescent));
    impedance = rho_b * sine;
    denominator = impedance + normal;
    regular = denominator ~= 0;

    power = repmat(((rho_b - 1) / (rho_b + 1))^2, size(denominator));
    if any(regular, 'all')
        ratio = (impedance(regular) - normal(regular)) ./ denominator(regular);
        power(regular) = abs(ratio).^2;
    end
    assert(all(isfinite(power) & power >= 0 & power <= 1 + 1e-10, 'all'), ...
        'sonar:BottomReflectionPower', '海底功率反射系数超出物理范围 [0, 1]。');
    power = min(1, max(0, power));
end
