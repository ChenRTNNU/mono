function [lon2, lat2] = sonar_destination(lon1, lat1, bearing_deg, distance_km)
%SONAR_DESTINATION 球面大地正算：由起点经纬度、北向顺时针方位和距离求终点。
%   角度单位为度、距离为 km；支持兼容尺寸数组，经度归一化到 [-180,180)。
    earth_radius_km = 6371.0088;
    angular_distance = distance_km / earth_radius_km;
    lat1_rad = deg2rad(lat1);
    bearing_rad = deg2rad(bearing_deg);
    lat2_rad = asin(sin(lat1_rad) .* cos(angular_distance) + ...
        cos(lat1_rad) .* sin(angular_distance) .* cos(bearing_rad));
    lon2_rad = deg2rad(lon1) + atan2(sin(bearing_rad) .* sin(angular_distance) .* cos(lat1_rad), ...
        cos(angular_distance) - sin(lat1_rad) .* sin(lat2_rad));
    lon2 = mod(rad2deg(lon2_rad) + 180, 360) - 180;
    lat2 = rad2deg(lat2_rad);
end
