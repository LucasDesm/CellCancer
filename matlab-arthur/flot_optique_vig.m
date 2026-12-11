function [u, v] = flot_optique_vig(im1, im2, blurStd, winSize, idx)
% FLOT_OPTIQUE_VIG  Vitesse entre deux images, par la méthode de Vig et al. 2016.
%
%   [u, v] = flot_optique_vig(im1, im2, blurStd, winSize, idx)
%   im1, im2 : deux images successives, en nombres réels, à la même échelle
%   blurStd  : écart-type du flou gaussien, en pixels, de l'ordre du
%              déplacement typique entre deux images
%   winSize  : côté des zones, en pixels, impair
%   idx      : indices linéaires des points où la vitesse est voulue
%   u, v     : déplacement en x et en y, en pixels par image (y vers le bas)
%
%   1. flouter les deux images ;
%   2. la différence des deux images floues donne le changement de
%      luminosité, et le gradient de leur moyenne donne la pente ;
%   3. dans chaque zone, la vitesse est celle qui explique au mieux ce
%      changement : moindres carrés de l'équation du flot optique (Lucas et
%      Kanade 1981).
%   Écrit d'après l'article, Biophys J 110:1469 : le code de Vig n'est pas en
%   accès libre. Arthur Dalia, PFE Curie, 6 décembre 2026.

I1 = imgaussfilt(im1, blurStd);
I2 = imgaussfilt(im2, blurStd);
It = I2 - I1;                                       % changement de luminosité
[Ix, Iy] = imgradientxy((I1 + I2) / 2, 'central');  % pente, sur l'image moyenne
zoneSum = @(A) imboxfilt(A, winSize) * winSize^2;   % somme sur chaque zone
a = zoneSum(Ix.^2);   b = zoneSum(Ix.*Iy);  c = zoneSum(Iy.^2);
d = zoneSum(Ix.*It);  e = zoneSum(Iy.*It);
a = a(idx);  b = b(idx);  c = c(idx);  d = d(idx);  e = e(idx);
% Moindres carrés : [a b; b c] * [u; v] = -[d; e]
detA = a.*c - b.^2;
u = (b.*e - c.*d) ./ detA;
v = (b.*d - a.*e) ./ detA;
% Zones presque sans texture : le système est mal posé, la mesure n'est pas gardée
lambdaMin = (a + c)/2 - sqrt(((a - c)/2).^2 + b.^2);
bad = lambdaMin < 0.01 * median(lambdaMin(:));
u(bad) = NaN;
v(bad) = NaN;
end
