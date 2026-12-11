function figures_essai(filmFolder, frame)
% FIGURES_ESSAI  Trois figures pour un film déjà analysé par main.m.
%
%   figures_essai(filmFolder)         image du milieu du film
%   figures_essai(filmFolder, frame)  image choisie, de 1 à (nombre d'images - 1)
%
%   filmFolder : le dossier du film, avec ses images .tif et les dossiers
%   "Results" et "Results Orientation Analysis" écrits par main.m.
%   Les trois figures sont enregistrées en PNG dans filmFolder/Figures :
%     1. le champ de vitesse sur l'image, dérive retirée ;
%     2. l'orientation des cellules sur la même image ;
%     3. la vitesse moyenne au fil du film.
%
%   Ajout d'Arthur Dalia pour le PFE Curie, 6 décembre 2026. Ce script ne
%   touche pas au code de Hohmann et al. 2023 : il lit seulement ses résultats.

% Calibration des films de Curie, d'après le ReadMe.txt des images
PIXEL_UM = 0.918;                      % micromètres par pixel
FRAME_MIN = 15;                        % minutes entre deux images
UM_PER_H = PIXEL_UM * 60 / FRAME_MIN;  % pour passer de pixels par image à µm/h

% Réglages d'affichage
ARROW_STEP = 4;      % une flèche de vitesse sur 4 dans chaque direction
ORIENT_STEP = 3;     % un trait d'orientation sur 3 dans chaque direction
REF_SPEED = 10;      % flèche de référence, en µm/h
SCALE_BAR_UM = 100;  % barre d'échelle, en µm
ARROW_COLOR = [1 0.8 0.1];

% --- Lecture des résultats de main.m
filmFolder = char(filmFolder);
if endsWith(filmFolder, filesep), filmFolder = filmFolder(1:end-1); end
[~, filmName] = fileparts(filmFolder);
R = load(fullfile(filmFolder, 'Results', 'VelocityField.mat'));
X = load(fullfile(filmFolder, 'Results', 'PositionsX.mat'));
Y = load(fullfile(filmFolder, 'Results', 'PositionsY.mat'));
O = load(fullfile(filmFolder, 'Results Orientation Analysis', 'CellOrientation.mat'));
S = load(fullfile(filmFolder, 'Results Orientation Analysis', 'Settings.mat'));
velField = R.VelField;        % lignes x colonnes x (u,v) x images, en pixels par image
drift = R.VelFieldDrift;      % dérive de l'image entière : (u,v) x images
x = X.x;  y = Y.y;            % centres des fenêtres de PIV, en pixels
nPairs = size(velField, 4) - 1;

% Les images du film, sans les fichiers cachés "._" du disque exFAT
files = dir(fullfile(filmFolder, '*.tif'));
files = files(~startsWith({files.name}, '.'));
[~, order] = sort({files.name});
files = files(order);
if nargin < 2 || isempty(frame)
    frame = round(nPairs / 2);
end
assert(frame >= 1 && frame <= nPairs, 'frame doit aller de 1 à %d', nPairs);
tMin = (frame - 1) * FRAME_MIN;        % l'image 1 est prise à t = 0
timeLabel = sprintf('t = %d h %02d min', floor(tMin / 60), mod(tMin, 60));
im = imread(fullfile(filmFolder, files(frame).name));
im = imadjust(im, stretchlim(im));     % même étirement du contraste que dans main.m
rgb = repmat(im2double(im), 1, 1, 3);  % fond en couleurs vraies : la palette reste libre
nRows = size(im, 1);

outDir = fullfile(filmFolder, 'Figures');
if ~exist(outDir, 'dir'), mkdir(outDir); end

% --- Figure 1 : champ de vitesse, dérive retirée
% velField(:,:,:,k+1) est le déplacement entre l'image k et l'image k+1.
u = velField(:,:,1,frame+1) - drift(1,frame+1);
v = velField(:,:,2,frame+1) - drift(2,frame+1);
s = ARROW_STEP;
spacing = s * median(diff(x(1,:)));                     % écart entre deux flèches, en pixels
gain = 0.7 * spacing / median(hypot(u(:), v(:)), 'omitnan');  % flèche typique : 70 % de l'écart
[f1, ax1] = newImageFigure(rgb);
quiver(ax1, x(1:s:end,1:s:end), y(1:s:end,1:s:end), gain*u(1:s:end,1:s:end), ...
    gain*v(1:s:end,1:s:end), 0, 'Color', ARROW_COLOR, 'LineWidth', 1.1, 'MaxHeadSize', 0.5);
% Légende en bas à gauche : flèche de référence et barre d'échelle
patch(ax1, [20 330 330 20], nRows - [20 20 125 125], 'k', 'FaceAlpha', 0.8, 'EdgeColor', 'none');
refPx = REF_SPEED / UM_PER_H * gain;
quiver(ax1, 40, nRows - 95, refPx, 0, 0, 'Color', ARROW_COLOR, 'LineWidth', 1.6, 'MaxHeadSize', 0.6);
text(ax1, 40 + refPx + 15, nRows - 95, sprintf('%d \\mum/h', REF_SPEED), 'Color', 'w', 'FontSize', 15);
barPx = SCALE_BAR_UM / PIXEL_UM;
plot(ax1, [40 40 + barPx], (nRows - 50) * [1 1], 'w', 'LineWidth', 4);
text(ax1, 40 + barPx + 15, nRows - 50, sprintf('%d \\mum', SCALE_BAR_UM), 'Color', 'w', 'FontSize', 15);
title(ax1, sprintf('%s, velocity field at %s (drift removed)', filmName, timeLabel), ...
    'Interpreter', 'none', 'FontSize', 16);
axis(ax1, [0.5, size(im, 2) + 0.5, 0.5, nRows + 0.5]);   % rien ne dépasse de l'image
exportgraphics(f1, fullfile(outDir, sprintf('%s_1_velocity_frame%02d.png', filmName, frame)), 'Resolution', 200);
close(f1);

% --- Figure 2 : orientation des cellules, sur la même image
% Le tenseur de structure donne, à chaque point, la direction où l'image
% change le moins : le long des fibres d'actine. Composante 1 : y, composante 2 : x.
E = O.CellOrientation{frame};
mSize = S.MSize;
[gx, gy] = meshgrid(1:mSize:size(im, 2), 1:mSize:nRows);
s = ORIENT_STEP;
gx = gx(1:s:end,1:s:end);  gy = gy(1:s:end,1:s:end);
ox = E(1:s:end,1:s:end,2);  oy = E(1:s:end,1:s:end,1);
valid = isfinite(ox) & isfinite(oy);
theta = mod(atan2d(-oy, ox), 180);     % degrés depuis l'horizontale, sens direct à l'écran
halfLen = 0.42 * s * mSize;            % demi-longueur d'un trait, en pixels
nBins = 12;
colors = hsv(nBins);
bin = min(floor(theta / 180 * nBins) + 1, nBins);
[f2, ax2] = newImageFigure(rgb);
for b = 1:nBins
    k = valid & bin == b;
    if ~any(k(:)), continue; end
    xs = [gx(k) - halfLen*ox(k), gx(k) + halfLen*ox(k), NaN(nnz(k), 1)]';
    ys = [gy(k) - halfLen*oy(k), gy(k) + halfLen*oy(k), NaN(nnz(k), 1)]';
    plot(ax2, xs(:), ys(:), '-', 'Color', colors(b,:), 'LineWidth', 1.6);
end
colormap(ax2, colors);
clim(ax2, [0 180]);
cb = colorbar(ax2, 'Ticks', 0:30:180, 'FontSize', 13);
cb.Label.String = ['Orientation (' char(176) ' depuis l''horizontale)'];
cb.Label.FontSize = 14;
title(ax2, sprintf('%s, orientation des cellules à %s', filmName, timeLabel), 'Interpreter', 'none', 'FontSize', 16);
axis(ax2, [0.5, size(im, 2) + 0.5, 0.5, nRows + 0.5]);   % rien ne dépasse de l'image
exportgraphics(f2, fullfile(outDir, sprintf('%s_2_orientation_fr_frame%02d.png', filmName, frame)), 'Resolution', 200);
close(f2);

% --- Figure 3 : vitesse moyenne au fil du film
raw = NaN(nPairs, 1);
corrected = NaN(nPairs, 1);
for i = 1:nPairs
    U = velField(:,:,1,i+1);  V = velField(:,:,2,i+1);
    raw(i) = mean(hypot(U(:), V(:)), 'omitnan') * UM_PER_H;
    corrected(i) = mean(hypot(U(:) - drift(1,i+1), V(:) - drift(2,i+1)), 'omitnan') * UM_PER_H;
end
t = (1:nPairs)' * FRAME_MIN / 60;      % fin de chaque paire d'images, en heures
blue = [0.10 0.35 0.65];
f3 = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1100 650]);
ax3 = axes(f3);
hold(ax3, 'on');
hRaw = plot(ax3, t, raw, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
hCorr = plot(ax3, t, corrected, '-o', 'Color', blue, 'LineWidth', 2, 'MarkerFaceColor', blue, 'MarkerSize', 5);
yline(ax3, mean(corrected), ':', sprintf('mean %.1f \\mum/h', mean(corrected)), 'Color', blue, ...
    'LineWidth', 1.2, 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom', 'FontSize', 13);
xlabel(ax3, 'Time (h)');
ylabel(ax3, 'Mean speed (\mum/h)');
legend(ax3, [hCorr hRaw], {'drift removed', 'raw'}, 'Location', 'northeast', 'Box', 'off');
title(ax3, sprintf('%s, mean speed over time', filmName), 'Interpreter', 'none');
ylim(ax3, [0, 1.15 * max(raw)]);
xlim(ax3, [0, t(end) + 0.25]);
grid(ax3, 'on');
ax3.FontSize = 14;
exportgraphics(f3, fullfile(outDir, sprintf('%s_3_speed_over_time.png', filmName)), 'Resolution', 200);
close(f3);

% Les chiffres, pour contrôle
fprintf('Image montrée : %d, fichier %s\n', frame, files(frame).name);
fprintf('Vitesse moyenne, dérive retirée : %.2f µm/h (brute : %.2f)\n', mean(corrected), mean(raw));
fprintf('Paire %2d : brute %5.2f, corrigée %5.2f µm/h\n', [(1:nPairs); raw'; corrected']);
fprintf('Flèches : %d, traits d''orientation : %d\n', nnz(isfinite(u(1:ARROW_STEP:end,1:ARROW_STEP:end))), nnz(valid));
fprintf('Figures dans %s\n', outDir);
end

function [f, ax] = newImageFigure(rgb)
% Figure invisible avec l'image en fond, prête à recevoir des tracés.
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1100 1100]);
ax = axes(f);
image(ax, rgb);
axis(ax, 'image', 'off');
hold(ax, 'on');
end
