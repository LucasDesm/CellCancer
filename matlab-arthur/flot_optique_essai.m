function flot_optique_essai(filmFolder, blurStd)
% FLOT_OPTIQUE_ESSAI  Flot optique de Vig et al. 2016 sur un film, comparé à la PIV de main.m.
%
%   flot_optique_essai(filmFolder)           flou de 3 pixels
%   flot_optique_essai(filmFolder, blurStd)  flou choisi, en pixels
%
%   filmFolder : le dossier du film, déjà analysé par main.m (dossier "Results").
%
%   La méthode, telle que la décrit Vig et al. 2016, Biophys J 110:1469 :
%   1. flouter les deux images par une gaussienne d'écart-type blurStd, de
%      l'ordre du déplacement typique entre deux images ;
%   2. la différence des deux images floues donne le changement de
%      luminosité, et le gradient de leur moyenne donne la pente ;
%   3. dans chaque petite zone, la vitesse est celle qui explique au mieux ce
%      changement : moindres carrés de l'équation du flot optique (Lucas et
%      Kanade 1981).
%   Les zones ont la taille de la dernière fenêtre de PIV et sont centrées sur
%   les mêmes points, pour comparer les deux méthodes à résolution égale.
%
%   Le script vérifie aussi son propre calcul sur un déplacement connu, et
%   mesure combien la vitesse trouvée dépend du flou.
%
%   Écrit d'après l'article : le code MATLAB fourni par Vig n'est pas en accès
%   libre. Ajout d'Arthur Dalia pour le PFE Curie, 6 décembre 2026. Ne modifie
%   pas le code de Hohmann et al. 2023 : lit seulement ses résultats.

if nargin < 2 || isempty(blurStd)
    blurStd = 3;   % pixels : la PIV donne un déplacement moyen de 2,6 pixels par image
end

% Calibration des films de Curie, d'après le ReadMe.txt des images
PIXEL_UM = 0.918;                      % micromètres par pixel
FRAME_MIN = 15;                        % minutes entre deux images
UM_PER_H = PIXEL_UM * 60 / FRAME_MIN;  % pour passer de pixels par image à µm/h

BLUR_TESTS = [2 3 4 5];                % flous essayés : le résultat en dépend-il ?
KNOWN_SHIFT = [2 1];                   % déplacement connu pour vérifier le calcul, en pixels
EDGE_PX = 40;                          % la vérification se fait loin des bords
MIN_MOVE_PX = 1;                       % pour comparer les directions : plus d'un pixel par image
ARROW_STEP = 4;                        % une flèche sur 4 dans chaque direction
PIV_COLOR = [0.95 0.65 0.05];
OF_COLOR = [0.00 0.75 0.85];

filmFolder = char(filmFolder);
if endsWith(filmFolder, filesep), filmFolder = filmFolder(1:end-1); end
[~, filmName] = fileparts(filmFolder);

% --- La PIV de main.m, pour comparer
R = load(fullfile(filmFolder, 'Results', 'VelocityField.mat'));
X = load(fullfile(filmFolder, 'Results', 'PositionsX.mat'));
Y = load(fullfile(filmFolder, 'Results', 'PositionsY.mat'));
P = load(fullfile(filmFolder, 'Results', 'Settings.mat'));
velPiv = R.VelField;                   % lignes x colonnes x (u,v) x images, en pixels par image
drift = R.VelFieldDrift;               % dérive de l'image entière, mesurée par main.m
x = X.x;  y = Y.y;                     % centres des fenêtres de PIV, en pixels
windows = [P.s{1,2}, P.s{7,2}, P.s{8,2}, P.s{9,2}];
winSize = windows(P.s{6,2});           % dernière fenêtre de PIV : 26 pixels
winSize = winSize + 1 - mod(winSize, 2);   % taille impaire, pour centrer la zone : 27 pixels

% --- Les images, telles quelles : le flot optique suppose que la luminosité
% d'un point se conserve, donc pas d'étirement du contraste image par image.
files = dir(fullfile(filmFolder, '*.tif'));
files = files(~startsWith({files.name}, '.'));   % sans les fichiers cachés "._"
[~, order] = sort({files.name});
files = files(order);
nImages = numel(files);
nPairs = nImages - 1;
assert(size(velPiv, 4) == nImages, 'Le film et la PIV n''ont pas le même nombre d''images');
frames = cell(nImages, 1);
for k = 1:nImages
    frames{k} = double(imread(fullfile(filmFolder, files(k).name)));
end
scale = prctile(frames{1}(:), 99.9);   % une seule échelle pour tout le film
frames = cellfun(@(f) f / scale, frames, 'UniformOutput', false);
frame = round(nPairs / 2);             % l'image montrée sur la figure
[nRows, nCols] = size(frames{1});
idx = sub2ind([nRows, nCols], round(y), round(x));
inner = y > EDGE_PX & y < nRows - EDGE_PX & x > EDGE_PX & x < nCols - EDGE_PX;

% --- Vérification du calcul : l'image montrée, décalée d'un déplacement connu
moved = imtranslate(frames{frame}, KNOWN_SHIFT, 'linear', 'FillValues', mean(frames{frame}(:)));
shiftFound = NaN(numel(BLUR_TESTS), 2);
for k = 1:numel(BLUR_TESTS)
    [u, v] = flot_optique_vig(frames{frame}, moved, BLUR_TESTS(k), winSize, idx);
    shiftFound(k,:) = [mean(u(inner), 'omitnan'), mean(v(inner), 'omitnan')];
end

% --- Le flot optique, paire par paire, aux mêmes points que la PIV
velOf = NaN(size(velPiv));
velOf(:,:,:,1) = 0;                    % comme main.m : rien avant la première image
for i = 1:nPairs
    [velOf(:,:,1,i+1), velOf(:,:,2,i+1)] = flot_optique_vig(frames{i}, frames{i+1}, blurStd, winSize, idx);
end
outRes = fullfile(filmFolder, 'Results Optical Flow');
if ~exist(outRes, 'dir'), mkdir(outRes); end
save(fullfile(outRes, 'OpticalFlow.mat'), 'velOf', 'x', 'y', 'blurStd', 'winSize', '-v7.3');

% --- Comparaison paire par paire, la même dérive retirée des deux côtés
speedPiv = NaN(nPairs, 1);  speedOf = NaN(nPairs, 1);
rU = NaN(nPairs, 1);  rV = NaN(nPairs, 1);  angleDiff = NaN(nPairs, 1);
for i = 1:nPairs
    [up, vp] = withoutDrift(velPiv, drift, i);
    [uo, vo] = withoutDrift(velOf, drift, i);
    ok = isfinite(up) & isfinite(vp) & isfinite(uo) & isfinite(vo);
    speedPiv(i) = mean(hypot(up(ok), vp(ok))) * UM_PER_H;
    speedOf(i) = mean(hypot(uo(ok), vo(ok))) * UM_PER_H;
    rU(i) = corr(up(ok), uo(ok));
    rV(i) = corr(vp(ok), vo(ok));
    moving = ok & hypot(up, vp) > MIN_MOVE_PX & hypot(uo, vo) > MIN_MOVE_PX;
    angleDiff(i) = median(abs(atan2d(up(moving).*vo(moving) - vp(moving).*uo(moving), ...
        up(moving).*uo(moving) + vp(moving).*vo(moving))));
end

% --- Sur le film, la vitesse du flot optique dépend-elle du flou ?
blurSpeeds = NaN(numel(BLUR_TESTS), 1);
for k = 1:numel(BLUR_TESTS)
    sp = NaN(nPairs, 1);
    for i = 1:nPairs
        [u, v] = flot_optique_vig(frames{i}, frames{i+1}, BLUR_TESTS(k), winSize, idx);
        sp(i) = mean(hypot(u(:) - drift(1,i+1), v(:) - drift(2,i+1)), 'omitnan') * UM_PER_H;
    end
    blurSpeeds(k) = mean(sp);
end

% --- La figure : les deux champs sur la même image, la vitesse au fil du
% film, et l'effet du flou
tMin = (frame - 1) * FRAME_MIN;        % l'image 1 est prise à t = 0
timeLabel = sprintf('t = %d h %02d min', floor(tMin / 60), mod(tMin, 60));
im = imread(fullfile(filmFolder, files(frame).name));
rgb = repmat(im2double(imadjust(im, stretchlim(im))), 1, 1, 3);
[up, vp] = withoutDrift(velPiv, drift, frame);
[uo, vo] = withoutDrift(velOf, drift, frame);
spacing = ARROW_STEP * median(diff(x(1,:)));
gain = 0.7 * spacing / median(hypot(up(:), vp(:)), 'omitnan');   % même échelle pour les deux champs

f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1600 1500]);
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);
showField(ax1, rgb, x, y, up, vp, ARROW_STEP, gain, PIV_COLOR, UM_PER_H, PIXEL_UM);
title(ax1, sprintf('PIV (PIVlab, 4 passes), %s', timeLabel), 'FontSize', 15);
ax2 = nexttile(tl);
showField(ax2, rgb, x, y, uo, vo, ARROW_STEP, gain, OF_COLOR, UM_PER_H, PIXEL_UM);
title(ax2, sprintf('Optical flow (Vig et al. 2016, blur %g px), %s', blurStd, timeLabel), 'FontSize', 15);

ax3 = nexttile(tl);
hold(ax3, 'on');
t = (1:nPairs)' * FRAME_MIN / 60;      % fin de chaque paire d'images, en heures
h1 = plot(ax3, t, speedPiv, '-o', 'Color', PIV_COLOR, 'LineWidth', 2, 'MarkerFaceColor', PIV_COLOR, 'MarkerSize', 5);
h2 = plot(ax3, t, speedOf, '-s', 'Color', OF_COLOR, 'LineWidth', 2, 'MarkerFaceColor', OF_COLOR, 'MarkerSize', 5);
xlabel(ax3, 'Time (h)');
ylabel(ax3, 'Mean speed (\mum/h)');
legend(ax3, [h1 h2], {sprintf('PIV, mean %.1f \\mum/h', mean(speedPiv)), ...
    sprintf('Optical flow, mean %.1f \\mum/h', mean(speedOf))}, 'Location', 'southeast', 'Box', 'off');
title(ax3, {'Mean speed over time', sprintf(['Agreement of the two fields: r = %.2f (x), %.2f (y), ' ...
    'median angle difference %.0f' char(176)], mean(rU), mean(rV), median(angleDiff))}, 'FontSize', 14);
ylim(ax3, [0, 1.25 * max([speedPiv; speedOf])]);
xlim(ax3, [0, t(end) + 0.25]);
grid(ax3, 'on');
ax3.FontSize = 13;

ax4 = nexttile(tl);
hold(ax4, 'on');
h3 = plot(ax4, BLUR_TESTS, blurSpeeds, '-s', 'Color', OF_COLOR, 'LineWidth', 2, 'MarkerFaceColor', OF_COLOR, 'MarkerSize', 6);
h4 = yline(ax4, mean(speedPiv), '--', 'Color', PIV_COLOR, 'LineWidth', 2);
xlabel(ax4, 'Blur (px)');
ylabel(ax4, 'Mean speed (\mum/h)');
legend(ax4, [h3 h4], {'Optical flow', 'PIV'}, 'Location', 'northwest', 'Box', 'off');
title(ax4, {'Optical flow speed vs blur', sprintf(['Check on a known (%g, %g) px shift: ' ...
    'found (%.1f, %.1f) to (%.1f, %.1f) px'], KNOWN_SHIFT, min(shiftFound(:,1)), min(shiftFound(:,2)), ...
    max(shiftFound(:,1)), max(shiftFound(:,2)))}, 'FontSize', 14);
xticks(ax4, BLUR_TESTS);
xlim(ax4, [BLUR_TESTS(1) - 0.5, BLUR_TESTS(end) + 0.5]);
ylim(ax4, [0, 1.25 * max(blurSpeeds)]);
grid(ax4, 'on');
ax4.FontSize = 13;

title(tl, sprintf('%s, PIV and optical flow, first comparison (drift removed)', filmName), ...
    'Interpreter', 'none', 'FontSize', 17, 'FontWeight', 'bold');
outDir = fullfile(filmFolder, 'Figures');
if ~exist(outDir, 'dir'), mkdir(outDir); end
exportgraphics(f, fullfile(outDir, sprintf('%s_4_piv_vs_optical_flow.png', filmName)), 'Resolution', 200);
close(f);

% --- Les chiffres, pour contrôle
fprintf('Flou %g pixels, zones de %d pixels, image montrée %d\n', blurStd, winSize, frame);
fprintf('Vérification, décalage connu (%g, %g) px : trouvé (%.2f, %.2f) px avec un flou de %g px\n', ...
    [repmat(KNOWN_SHIFT', 1, numel(BLUR_TESTS)); shiftFound'; BLUR_TESTS]);
fprintf('Vitesse moyenne, dérive retirée : PIV %.2f, flot optique %.2f µm/h\n', mean(speedPiv), mean(speedOf));
fprintf('Accord : r(x) = %.2f, r(y) = %.2f, écart d''angle médian %.1f degrés\n', mean(rU), mean(rV), median(angleDiff));
fprintf('Points sans mesure du flot optique : %.1f %%\n', 100 * mean(isnan(velOf(:,:,1,2:end)), 'all'));
fprintf('Sur le film, flou %g px : %.2f µm/h\n', [BLUR_TESTS; blurSpeeds']);
end

function [u, v] = withoutDrift(vel, drift, i)
% Champ de la paire i (images i et i+1), dérive de l'image entière retirée.
u = vel(:,:,1,i+1) - drift(1,i+1);
v = vel(:,:,2,i+1) - drift(2,i+1);
end

function showField(ax, rgb, x, y, u, v, step, gain, color, umPerH, pixelUm)
% Les flèches de vitesse sur l'image, avec une flèche de 10 µm/h et une barre de 100 µm.
image(ax, rgb);
axis(ax, 'image', 'off');
hold(ax, 'on');
quiver(ax, x(1:step:end,1:step:end), y(1:step:end,1:step:end), gain*u(1:step:end,1:step:end), ...
    gain*v(1:step:end,1:step:end), 0, 'Color', color, 'LineWidth', 1.1, 'MaxHeadSize', 0.5);
nRows = size(rgb, 1);
patch(ax, [20 330 330 20], nRows - [20 20 125 125], 'k', 'FaceAlpha', 0.8, 'EdgeColor', 'none');
refPx = 10 / umPerH * gain;
quiver(ax, 40, nRows - 95, refPx, 0, 0, 'Color', color, 'LineWidth', 1.6, 'MaxHeadSize', 0.6);
text(ax, 40 + refPx + 15, nRows - 95, '10 \mum/h', 'Color', 'w', 'FontSize', 13);
barPx = 100 / pixelUm;
plot(ax, [40 40 + barPx], (nRows - 50) * [1 1], 'w', 'LineWidth', 4);
text(ax, 40 + barPx + 15, nRows - 50, '100 \mum', 'Color', 'w', 'FontSize', 13);
axis(ax, [0.5, size(rgb, 2) + 0.5, 0.5, nRows + 0.5]);   % rien ne dépasse de l'image
end
