function [c] = AM_SoundSpeed(T, S, z, fai)
% $$$   New equation for the speed of sound in natural waters
% $$$   (with comparisons to other equations)
% $$$   V.A. Del Grosso
% $$$   P1084 J. Acoust. Soc. Am, Vol.56, No.4, October 1974
% $$$ input:
% $$$   T:   array of Temperature
% $$$   S:   Salinity
% $$$   z:   Depth
% $$$   fai:
% $$$   T,S,z are arrays with the same size
% $$$ output:
% $$$   c:   Sound Speed

P = 1.033 + 1.028126e-1 * z + 2.38e-7 * z.^2 - 6.8e-17 * z.^4;
%P=1.04+0.102506*(1.+0.00528*(sin(fai*pi/180))^2)*z+...
%   2.524e-7*z^2; % Valid Except in Black Sea and Baltic Sea

DCT = 5.01109398873 * T - 5.50946843172e-2 * T.^2 + 2.21535969240e-4 * T.^3;
DCS = 1.32952290781 * S + 1.28955756844e-4 * S.^2;
DCP = 1.56059257041e-1 * P + 2.44998688441e-5 * P.^2 - 8.83392332513e-9 * P.^3;
DCTSP = -1.27562783426e-2 * T.* S + 6.35191613389e-3 * T.* P + ...
         2.65484716608e-8 * T.* T.* P.* P - 1.59349479045e-6 * T.*P.*P + ...
         5.22116437235e-10* T.* P.^3 - 4.38031096213e-7 * P.* T.^3 - ...
         1.61674495909e-9 * S.* S.* P.* P + 9.68403156410e-5 * S.* T.^2 + ...
         4.85639620015e-6 * T.* P.* S.^2 - 3.40597039004e-4 * T.* S.* P;
c = 1402.392 + DCT + DCS + DCP + DCTSP;

% $$$   mm=max(size(T));
% $$$ for i=1:mm
% $$$    P(i)=1.033+1.028126e-1*z(i)+2.38e-7*z(i)^2-6.8e-17*z(i)^4;
% $$$ %P=1.04+0.102506*(1.+0.00528*(sin(fai*pi/180))^2)*z+...
% $$$ %   2.524e-7*z^2; % Valid Except in Black Sea and Baltic Sea
% $$$
% $$$ DCT(i)=5.01109398873*T(i)-5.50946843172e-2*T(i)^2+2.21535969240e-4*T(i)^3;
% $$$ DCS=1.32952290781*S+1.28955756844e-4*S^2;
% $$$ DCP(i)=1.56059257041e-1*P(i)+2.44998688441e-5*P(i)^2-8.83392332513e-9*P(i)^3;
% $$$ DCTSP(i)=-1.27562783426e-2*T(i)*S+6.35191613389e-3*T(i)*P(i)+...
% $$$    2.65484716608e-8*T(i)*T(i)*P(i)*P(i)-1.59349479045e-6*T(i)*P(i)*P(i)+...
% $$$    5.22116437235e-10*T(i)*P(i)^3-4.38031096213e-7*P(i)*T(i)^3-...
% $$$    1.61674495909e-9*S*S*P(i)*P(i)+9.68403156410e-5*S*T(i)^2+...
% $$$    4.85639620015e-6*T(i)*P(i)*S^2-3.40597039004e-4*T(i)*S*P(i);
% $$$ c(i)=1402.392+DCT(i)+DCS+DCP(i)+DCTSP(i);
% $$$ end

return;