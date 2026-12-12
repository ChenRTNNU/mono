function [bottom, bottomStr] = AM_bottom(id, type)
% 海底参数具体值（声速、密度、吸收系数）
%  type: Hamilton (default)
%        Sediment18
% [bottom, bottomStr] = AM_bottom(id);
%   bottom = [speed, rho, atten];
%   bottomStr = 'name';
% bot = AM_bottom(id);
%   bot.speed
%   bot.rho
%   bot.atten
%   bot.name
% 2019-05-27 一般要使用声速比，此时应该通过参考声速（1529m/s）来转换。
% Hamilton给的表中，声速除以声速比的结果不相同，约等于1526~1532。

if exist('type', 'var') == 0
    type = 'Hamilton';
end

switch lower(type)
    case {'hamilton'}   % 9类海底参数
        data = [
            %   声速    密度   吸收系数（dB/波长）
            1836   2.034   0.863
            1759   1.962   0.897
            1709   1.878   1.162
            1658   1.783   1.144
            1644   1.769   1.249
            1615   1.740   1.098
            1582   1.575   0.174
            1546   1.489   0.124
            1517   1.480   0.106
            ];
        dataStr = {'粗砂', '细砂', '极细砂', '粉砂质砂', '砂质粉砂', ...
            '粉砂', '砂-粉砂-粘土', '粘土质粉砂', '粉砂质粘土'};
        if nargout == 1
            bottom.speed = data(id, 1);
            bottom.rho   = data(id, 2);
            bottom.atten = data(id, 3);
            bottom.name  = dataStr{id};
        else
            bottom = data(id, 1:3);
            bottomStr = dataStr{id};
        end
    case 'sediment18'
        switch id
            case 0
                type9 = 1; % 未知类型。超过数据包含的位置时。
            case {1, 2, 3, 4, 5, 6}
                type9 = 1;
            case {7, 8}
                type9 = 2;
            case 9
                type9 = 3;
            case {10, 11}
                type9 = 4;
            case 12
                type9 = 5;
            case 13
                type9 = 6;
            case 14
                type9 = 8;
            case 15
                type9 = 9;
            case 16
                type9 = 7;
            case {17 18}
                type9 = 9;
        end
        [b1, bottomStr] = AM_bottom(type9, 'Hamilton');
        if nargout == 1
            bottom.speed = b1(1);
            bottom.rho   = b1(2);
            bottom.atten = b1(3);
            bottom.name  = bottomStr;
        else
            bottom = b1;
        end
end

end