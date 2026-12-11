function traceurs_essai(filmFolder, nTracers)
% TRACEURS_ESSAI  Le test des particules virtuelles de Vig et al. 2016, pour
% la PIV de main.m et pour le flot optique.
%
%   traceurs_essai(filmFolder)            500 particules
%   traceurs_essai(filmFolder, nTracers)  nombre choisi
%
%   Des particules virtuelles sont posées au hasard sur la première image,
%   puis transportées image par image par chaque champ de vitesse. Si le
%   champ est juste, chaque particule reste sur le même morceau de cellule.
%   Pour le mesurer : la ressemblance entre le carré d'image autour de la
%   particule au départ et celui autour de sa position ensuite (corrélation
%   normalisée : 1 pour le même motif, 0 pour aucun rapport). Des particules
%   laissées sur place servent de point de comparaison.
%   Sorties dans filmFolder/Figures : une figure, et une vidéo où l'on voit
%   les particules de la PIV et du flot optique se déplacer sur le film.
%
%   Arthur Dalia, PFE Curie, 6 décembre 2026. Lit les résultats de main.m
%   (Hohmann et al. 2023) et calcule le flot optique par flot_optique_vig.m.

if nargin < 2 || isempty(nTracers)
    nTracers = 500;
end

FRAME_MIN = 15;          % minutes entre deux images, ReadMe.txt des images
PIXEL_UM = 0.918;        % micromètres par pixel, ReadMe.txt des images
BLURS = [2 3 4 5];       % flous du flot optique essayés, en pixels
SHOWN_BLUR = 3;          % flou du flot optique montré sur les trajets et dans la vidéo
PATCH_HALF = 15;         % carré de 31 pixels, environ 28 µm, à peu près une cellule
JUDGE_BLUR = 4;          % flou des images pour la comparaison, en pixels : il efface le grain
                         % fin de l'actine, qui change d'une image à l'autre, et garde les
                         % cellules. Choisi le 6 décembre parce qu'il sépare le mieux les
                         % particules transportées de celles laissées sur place, avant de
                         % comparer les méthodes entre elles.
MARGIN_PX = 60;          % particules posées loin des bords
N_SHOWN = 100;           % particules dessinées, comme chez Vig
TRAIL = 4;               % longueur de la traîne dans la vidéo, en images
VIDEO_FPS = 3;
PIV_COLOR = [0.95 0.65 0.05];
OF_COLOR = [0.00 0.75 0.85];
STATIC_COLOR = [0.55 0.55 0.55];
rng(1);                  % les mêmes particules à chaque lancement

filmFolder = char(filmFolder);
if endsWith(filmFolder, filesep), filmFolder = filmFolder(1:end-1); end
[~, filmName] = fileparts(filmFolder);

% --- Les champs de vitesse, dérive comprise : les particules doivent suivre
% l'image telle qu'elle bouge, platine du microscope comprise.
R = load(fullfile(filmFolder, 'Results', 'VelocityField.mat'));
X = load(fullfile(filmFolder, 'Results', 'PositionsX.mat'));
Y = load(fullfile(filmFolder, 'Results', 'PositionsY.mat'));
P = load(fullfile(filmFolder, 'Results', 'Settings.mat'));
x = X.x;  y = Y.y;
windows = [P.s{1,2}, P.s{7,2}, P.s{8,2}, P.s{9,2}];
winSize = windows(P.s{6,2});
winSize = winSize + 1 - mod(winSize, 2);   % zones du flot optique : 27 pixels

files = dir(fullfile(filmFolder, '*.tif'));
files = files(~startsWith({files.name}, '.'));   % sans les fichiers cachés "._"
[~, order] = sort({files.name});
files = files(order);
nImages = numel(files);
nPairs = nImages - 1;
frames = cell(nImages, 1);
for k = 1:nImages
    frames{k} = double(imread(fullfile(filmFolder, files(k).name)));
end
scale = prctile(frames{1}(:), 99.9);
frames = cellfun(@(f) f / scale, frames, 'UniformOutput', false);
[nRows, nCols] = size(frames{1});
idx = sub2ind([nRows, nCols], round(y), round(x));

names = [{'PIV'}, arrayfun(@(b) sprintf('Flot optique, flou de %g px', b), BLURS, 'UniformOutput', false), ...
    {'Particules laissées en place'}];
nMethods = numel(names);
fields = cell(nMethods, 1);
fields{1} = R.VelField;
for m = 1:numel(BLURS)
    vel = zeros(size(R.VelField));
    for i = 1:nPairs
        [vel(:,:,1,i+1), vel(:,:,2,i+1)] = flot_optique_vig(frames{i}, frames{i+1}, BLURS(m), winSize, idx);
    end
    fields{m+1} = vel;
end
fields{end} = zeros(size(R.VelField));
mOf = 1 + find(BLURS == SHOWN_BLUR);

% --- Les particules, posées au hasard puis transportées image par image
px0 = MARGIN_PX + rand(nTracers, 1) * (nCols - 2 * MARGIN_PX);
py0 = MARGIN_PX + rand(nTracers, 1) * (nRows - 2 * MARGIN_PX);
PX = cell(nMethods, 1);
PY = cell(nMethods, 1);
for m = 1:nMethods
    PX{m} = NaN(nTracers, nImages);  PY{m} = NaN(nTracers, nImages);
    PX{m}(:,1) = px0;  PY{m}(:,1) = py0;
    for k = 1:nPairs
        du = interp2(x, y, fields{m}(:,:,1,k+1), PX{m}(:,k), PY{m}(:,k), 'linear');   % hors du champ : NaN
        dv = interp2(x, y, fields{m}(:,:,2,k+1), PX{m}(:,k), PY{m}(:,k), 'linear');
        PX{m}(:,k+1) = PX{m}(:,k) + du;
        PY{m}(:,k+1) = PY{m}(:,k) + dv;
    end
end

% --- Ressemblance du carré d'image autour de chaque particule avec son départ
[ox, oy] = meshgrid(-PATCH_HALF:PATCH_HALF);
ox = ox(:)';  oy = oy(:)';
smooth = cellfun(@(f) imgaussfilt(f, JUDGE_BLUR), frames, 'UniformOutput', false);
ref = patches(smooth{1}, px0, py0, ox, oy);
ncc = NaN(nTracers, nImages, nMethods);
for m = 1:nMethods
    for k = 1:nImages
        ncc(:,k,m) = rowNcc(ref, patches(smooth{k}, PX{m}(:,k), PY{m}(:,k), ox, oy));
    end
end
common = all(isfinite(ncc), 3);        % mêmes particules pour toutes les méthodes
meanNcc = NaN(nMethods, nImages);
for m = 1:nMethods
    for k = 1:nImages
        c = ncc(:,k,m);
        meanNcc(m,k) = mean(c(common(:,k)));
    end
end
outRes = fullfile(filmFolder, 'Results Virtual Particles');
if ~exist(outRes, 'dir'), mkdir(outRes); end
save(fullfile(outRes, 'VirtualParticles.mat'), 'PX', 'PY', 'names', 'meanNcc', 'ncc', 'common', '-v7.3');

% --- La figure : les trajets, puis la ressemblance au fil du temps
outDir = fullfile(filmFolder, 'Figures');
if ~exist(outDir, 'dir'), mkdir(outDir); end
shown = 1:min(N_SHOWN, nTracers);
hours = nPairs * FRAME_MIN / 60;
im1 = imread(fullfile(filmFolder, files(1).name));
rgb1 = repmat(im2double(imadjust(im1, stretchlim(im1))), 1, 1, 3);

f = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1900 900]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile(tl);
image(ax1, rgb1);
axis(ax1, 'image', 'off');
hold(ax1, 'on');
plot(ax1, PX{1}(shown,:)', PY{1}(shown,:)', '-', 'Color', PIV_COLOR, 'LineWidth', 1.4);
plot(ax1, PX{mOf}(shown,:)', PY{mOf}(shown,:)', '-', 'Color', OF_COLOR, 'LineWidth', 1.4);
plot(ax1, px0(shown), py0(shown), 'o', 'MarkerSize', 4, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
hP = plot(ax1, NaN, NaN, '-', 'Color', PIV_COLOR, 'LineWidth', 3);
hO = plot(ax1, NaN, NaN, '-', 'Color', OF_COLOR, 'LineWidth', 3);
legend(ax1, [hP hO], {'PIV', sprintf('Flot optique, flou de %g px', SHOWN_BLUR)}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 13);
axis(ax1, [0.5, nCols + 0.5, 0.5, nRows + 0.5]);
title(ax1, sprintf('Trajets de %d particules virtuelles sur %g h, mêmes départs (en blanc)', numel(shown), hours), ...
    'FontSize', 15);

ax2 = nexttile(tl);
hold(ax2, 'on');
t = (0:nPairs) * FRAME_MIN / 60;
nB = numel(BLURS);
blues = [linspace(0.60, 0.00, nB)', linspace(0.90, 0.30, nB)', linspace(0.95, 0.60, nB)'];
h = gobjects(nMethods, 1);
h(1) = plot(ax2, t, meanNcc(1,:), '-o', 'Color', PIV_COLOR, 'LineWidth', 2.5, 'MarkerFaceColor', PIV_COLOR, 'MarkerSize', 5);
for m = 1:nB
    h(m+1) = plot(ax2, t, meanNcc(m+1,:), '-s', 'Color', blues(m,:), 'LineWidth', 2, 'MarkerFaceColor', blues(m,:), 'MarkerSize', 4);
end
h(end) = plot(ax2, t, meanNcc(end,:), '--', 'Color', STATIC_COLOR, 'LineWidth', 2);
legend(ax2, h, names, 'Location', 'northeast', 'Box', 'off', 'FontSize', 12);
xlabel(ax2, 'Temps (h)');
ylabel(ax2, 'Ressemblance avec le départ (corrélation normalisée)');
title(ax2, {'Les particules restent-elles sur le même morceau de cellule ?', ...
    sprintf('Carré de %d \\mum autour de chaque particule, lissé à %g px, %d particules', ...
    round((2 * PATCH_HALF + 1) * PIXEL_UM), JUDGE_BLUR, nnz(common(:,end)))}, 'FontSize', 15);
ylim(ax2, [0 1]);
xlim(ax2, [0, hours]);
grid(ax2, 'on');
ax2.FontSize = 13;
title(tl, sprintf('%s, test des particules virtuelles (Vig et al. 2016)', filmName), 'Interpreter', 'none', ...
    'FontSize', 17, 'FontWeight', 'bold');
exportgraphics(f, fullfile(outDir, sprintf('%s_5_particules_virtuelles.png', filmName)), 'Resolution', 200);
close(f);

% --- La vidéo : les particules de la PIV et du flot optique sur le film
vw = VideoWriter(fullfile(outDir, sprintf('%s_6_particules_virtuelles.mp4', filmName)), 'MPEG-4');
vw.FrameRate = VIDEO_FPS;
open(vw);
fv = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1600 860]);
methodsShown = [1, mOf];
colors = {PIV_COLOR, OF_COLOR};
labels = {'PIV', sprintf('Flot optique, flou de %g px', SHOWN_BLUR)};
for k = 1:nImages
    clf(fv);
    tlv = tiledlayout(fv, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    imk = imread(fullfile(filmFolder, files(k).name));
    rgbk = repmat(im2double(imadjust(imk, stretchlim(imk))), 1, 1, 3);
    for side = 1:2
        m = methodsShown(side);
        ax = nexttile(tlv);
        image(ax, rgbk);
        axis(ax, 'image', 'off');
        hold(ax, 'on');
        if k > 1   % la traîne : les dernières positions
            k0 = max(1, k - TRAIL);
            plot(ax, PX{m}(shown, k0:k)', PY{m}(shown, k0:k)', '-', 'Color', colors{side}, 'LineWidth', 1.5);
        end
        plot(ax, PX{m}(shown, k), PY{m}(shown, k), 'o', 'MarkerSize', 5, ...
            'MarkerFaceColor', colors{side}, 'MarkerEdgeColor', 'k');
        axis(ax, [0.5, nCols + 0.5, 0.5, nRows + 0.5]);
        title(ax, labels{side}, 'FontSize', 15);
    end
    tMin = (k - 1) * FRAME_MIN;
    title(tlv, sprintf('%s, particules virtuelles, t = %d h %02d min', filmName, floor(tMin / 60), mod(tMin, 60)), ...
        'Interpreter', 'none', 'FontSize', 16, 'FontWeight', 'bold');
    img = print(fv, '-RGBImage', '-r96');
    img = img(1:2 * floor(size(img, 1) / 2), 1:2 * floor(size(img, 2) / 2), :);   % dimensions paires pour la vidéo
    writeVideo(vw, img);
end
close(vw);
close(fv);

% --- Les chiffres, pour contrôle
fprintf('%d particules, %d suivies par toutes les méthodes jusqu''au bout\n', nTracers, nnz(common(:,end)));
iHour = @(hh) 1 + round(hh * 60 / FRAME_MIN);
for m = 1:nMethods
    fprintf('%-28s ressemblance après 1 h %.2f, 2 h %.2f, %g h %.2f, moyenne %.2f\n', names{m}, ...
        meanNcc(m, iHour(1)), meanNcc(m, iHour(2)), hours, meanNcc(m, end), mean(meanNcc(m, 2:end)));
end
end

function P = patches(img, px, py, ox, oy)
% Carrés d'image centrés sur chaque particule, une ligne par particule ; hors de l'image : NaN.
P = interp2(img, px + ox, py + oy, 'linear');
end

function c = rowNcc(A, B)
% Corrélation normalisée, ligne par ligne : 1 pour le même motif, 0 pour aucun rapport.
A = A - mean(A, 2);
B = B - mean(B, 2);
c = sum(A .* B, 2) ./ sqrt(sum(A.^2, 2) .* sum(B.^2, 2));
end
