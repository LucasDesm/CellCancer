function derive_tous_films(imagesFolder, outFolder)
% DERIVE_TOUS_FILMS  Dérive de chaque film de Curie, mesurée comme dans
% main.m de Hohmann : une PIV à fenêtre géante en un seul passage, puis la
% moyenne des vecteurs. Les films du 6 août 2019 ont été filmés ensemble,
% position par position, aux mêmes temps t1, t2... Un décalage commun à
% tous les films au même moment vient donc du microscope, pas des cellules.
%
%   derive_tous_films()                        dossiers par défaut
%   derive_tous_films(imagesFolder, outFolder)
%
% Sorties dans outFolder : Derive.mat, derive_tous_films.csv,
% derive_tous_films.png et apercu_premieres_images.png.
%
% PFE Curie, 6 décembre 2026.

PIXEL_UM  = 0.918;                     % µm par pixel, ReadMe.txt des images
FRAME_MIN = 15;                        % minutes entre deux images, idem
UM_PER_H  = PIXEL_UM * 60 / FRAME_MIN; % 1 px par image = 3,672 µm/h
DRIFT_FRACTION = 0.9;                  % film plus petit que 960 px : fenêtre de
                                       % 90 % du petit côté, comme 960 px pour 1 066
NAME_PATTERN = '^C2_(\d{4}_\d{2}_\d{2})_s(\d+)_(\d+)_t(\d+)-t(\d+)\.tif$';

if nargin < 1 || isempty(imagesFolder)
    imagesFolder = '/Volumes/Arthur1/Projet Institut Curie/Images';
end
if nargin < 2 || isempty(outFolder)
    outFolder = '/Volumes/Arthur1/Projet Institut Curie/Tests/Derive';
end
if ~exist(outFolder, 'dir'), mkdir(outFolder); end

hohmann = ['/Volumes/Arthur1/Projet Institut Curie/Code/' ...
    'CollectiveCellMigration/CrossCorrelationDenseLayer'];
addpath(hohmann, fullfile(hohmann, 'PIVlab Analysis'));
params = cell(1, 23);
[params{:}] = ParameterFunctionMain;
[s, p, r, winSizeDrift] = deal(params{2}, params{3}, params{4}, params{23});

files = dir(fullfile(imagesFolder, '*.tif'));
files(startsWith({files.name}, '.')) = [];
films = struct('name', {}, 'pos', {}, 'sub', {}, 't0', {}, 't1', {}, ...
    'height', {}, 'width', {}, 'winDrift', {}, 'dx', {}, 'dy', {});
firstFrames = {};
for k = 1:numel(files)
    tok = regexp(files(k).name, NAME_PATTERN, 'tokens', 'once');
    if isempty(tok)
        fprintf('Ignoré, nom inattendu : %s\n', files(k).name);
        continue
    end
    f = fullfile(imagesFolder, files(k).name);
    info = imfinfo(f);
    n = numel(info);
    t0 = str2double(tok{4});
    if n ~= str2double(tok{5}) - t0 + 1
        fprintf('Attention : %s a %d images\n', files(k).name, n);
    end
    height = info(1).Height;
    width = info(1).Width;
    % PIVlab ne place une fenêtre que si elle tient dans un nombre entier de
    % pas (64 px) : sinon la PIV ne rend rien, comme sur les bandes étroites.
    maxFit = s{2,2} * floor(min(height, width) / s{2,2});
    if winSizeDrift <= maxFit
        win = winSizeDrift;   % le réglage de Hohmann tel quel, 960 px
    else
        win = min(maxFit, 2 * floor(DRIFT_FRACTION * min(height, width) / 2));
    end
    sDrift = s;
    sDrift{1,2} = win;   % fenêtre du premier passage
    sDrift{6,2} = 1;     % un seul passage
    [dx, dy] = deal(NaN(1, n - 1));
    raw = imread(f, 1);
    im1 = prepare(raw);
    for i = 1:n-1
        im2 = prepare(imread(f, i + 1));
        [~, ~, u, v, typevector, ~] = piv_analysis(im1, im2, p, sDrift, 1, false);
        [uf, vf, ~] = post_proc_wrapper(u, v, typevector, r, true);
        dx(i) = mean(uf(:), 'omitnan');
        dy(i) = mean(vf(:), 'omitnan');
        im1 = im2;
    end
    name = sprintf('s%s_%s', tok{2}, tok{3});
    films(end+1) = struct('name', name, 'pos', str2double(tok{2}), ...
        'sub', str2double(tok{3}), 't0', t0, 't1', t0 + n - 1, ...
        'height', height, 'width', width, 'winDrift', win, 'dx', dx, 'dy', dy); %#ok<AGROW>
    firstFrames{end+1} = raw; %#ok<AGROW>
    fprintf('%-7s %4d x %4d px, fenêtre %3d px, t%d-t%d, dérive t%d->t%d : (%+.2f, %+.2f) px\n', ...
        name, width, height, win, t0, t0 + n - 1, t0, t0 + 1, dx(1), dy(1));
end

% Ordre d'affichage : position, puis numéro de bande.
[~, order] = sortrows([[films.pos]' [films.sub]']);
films = films(order);
firstFrames = firstFrames(order);

% Tableau films x intervalles. L'intervalle t va de l'image t à t+1.
nF = numel(films);
T = max([films.t1]) - 1;
[DX, DY] = deal(NaN(nF, T));
for k = 1:nF
    idx = films(k).t0 : films(k).t1 - 1;
    DX(k, idx) = films(k).dx;
    DY(k, idx) = films(k).dy;
end
commonDx = median(DX, 1, 'omitnan');
commonDy = median(DY, 1, 'omitnan');

fprintf('\nDérive commune, médiane des films, en µm/h (x vers la droite, y vers le bas) :\n');
for t = 1:T
    fprintf('t%-2d -> t%-2d : (%+6.2f, %+6.2f), %2d films\n', t, t + 1, ...
        commonDx(t) * UM_PER_H, commonDy(t) * UM_PER_H, sum(~isnan(DX(:, t))));
end

% Chaque film comparé à la dérive médiane des AUTRES films, aux mêmes temps.
fprintf('\nChaque film comparé aux autres, aux mêmes temps :\n');
[rho, explained] = deal(NaN(1, nF));
for k = 1:nF
    others = setdiff(1:nF, k);
    mx = median(DX(others, :), 1, 'omitnan');
    my = median(DY(others, :), 1, 'omitnan');
    ok = ~isnan(DX(k, :)) & ~isnan(mx);
    a = [DX(k, ok), DY(k, ok)];
    b = [mx(ok), my(ok)];
    R = corrcoef(a, b);
    rho(k) = R(1, 2);
    explained(k) = 1 - sum((a - b).^2) / sum(a.^2);
    fprintf('%-7s corrélation r = %+.2f, part de sa dérive expliquée par celle des autres = %3.0f %%\n', ...
        films(k).name, rho(k), 100 * explained(k));
end

% Bandes d'une même position : même champ de la caméra.
fprintf('\nBandes d''une même position, écart entre leurs dérives :\n');
for pos = unique([films.pos])
    members = find([films.pos] == pos);
    if numel(members) < 2, continue, end
    for a = members(1)
        for b = members(2:end)
            ok = ~isnan(DX(a, :)) & ~isnan(DX(b, :));
            gap = sqrt(mean((DX(a, ok) - DX(b, ok)).^2 + (DY(a, ok) - DY(b, ok)).^2));
            size_ = sqrt(mean(DX(a, ok).^2 + DY(a, ok).^2));
            fprintf('%s et %s : écart moyen %.2f px, pour une dérive moyenne de %.2f px\n', ...
                films(a).name, films(b).name, gap, size_);
        end
    end
end

% Tableau CSV, une ligne par film et par intervalle.
rows = {};
for k = 1:nF
    for i = 1:numel(films(k).dx)
        t = films(k).t0 + i - 1;
        rows(end+1, :) = {films(k).name, t, t + 1, (t - 1) * FRAME_MIN / 60, ...
            films(k).dx(i), films(k).dy(i), films(k).dx(i) * UM_PER_H, ...
            films(k).dy(i) * UM_PER_H, commonDx(t) * UM_PER_H, commonDy(t) * UM_PER_H}; %#ok<AGROW>
    end
end
tab = cell2table(rows, 'VariableNames', {'film', 't_from', 't_to', 'start_h', ...
    'dx_px', 'dy_px', 'dx_um_h', 'dy_um_h', 'common_dx_um_h', 'common_dy_um_h'});
writetable(tab, fullfile(outFolder, 'derive_tous_films.csv'));
save(fullfile(outFolder, 'Derive.mat'), 'films', 'DX', 'DY', 'commonDx', ...
    'commonDy', 'rho', 'explained', 'UM_PER_H');

plotDrift(films, DX, DY, commonDx, commonDy, UM_PER_H, FRAME_MIN, ...
    fullfile(outFolder, 'derive_tous_films.png'));
plotFirstFrames(films, firstFrames, fullfile(outFolder, 'apercu_premieres_images.png'));
fprintf('\nRésultats dans %s\n', outFolder);
end

function im = prepare(raw)
% Même préparation que main.m (branche curie) : contraste étiré entre les
% percentiles 1 et 99, passage en 8 bits, puis en réels entre 0 et 1.
im = im2uint8(imadjust(raw, stretchlim(raw)));
im = double(im) ./ max(double(im(:)));
end

function plotDrift(films, DX, DY, commonDx, commonDy, umPerH, frameMin, outFile)
fig = figure('Visible', 'off', 'Position', [100 100 1400 650]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl, 1, [2 1]);
hold(ax1, 'on'); grid(ax1, 'on'); axis(ax1, 'equal'); axis(ax1, 'ij');
first = find([films.t0] == 1);
for k = first
    ux = films(k).dx(1) * umPerH;
    uy = films(k).dy(1) * umPerH;
    quiver(ax1, 0, 0, ux, uy, 0, 'Color', [0.15 0.35 0.75], ...
        'LineWidth', 1.2, 'MaxHeadSize', 0.25);
    text(ax1, ux, uy, [' ' films(k).name], 'FontSize', 8, 'Interpreter', 'none');
end
plot(ax1, 0, 0, 'k.', 'MarkerSize', 12);
xlabel(ax1, 'x drift (µm/h, positive = right)');
ylabel(ax1, 'y drift (µm/h, positive = down)');
title(ax1, sprintf('Drift between t1 and t2, one arrow per film (%d films)', numel(first)));

T = size(DX, 2);
tHours = ((1:T) - 1) * frameMin / 60;
labels = {'x drift (µm/h)', 'y drift (µm/h)'};
series = {DX, DY};
common = {commonDx, commonDy};
for c = 1:2
    ax = nexttile(tl, 2 * c);
    hold(ax, 'on'); grid(ax, 'on');
    plot(ax, tHours, series{c}' * umPerH, 'Color', [0.78 0.78 0.78]);
    plot(ax, tHours, common{c} * umPerH, 'Color', [0.85 0.33 0.10], 'LineWidth', 2);
    ylabel(ax, labels{c});
    xlim(ax, [0 tHours(end)]);
end
xlabel(ax, 'start of the interval (h after t1)');
title(nexttile(tl, 2), 'Each film in grey, median of all films in orange');
exportgraphics(fig, outFile, 'Resolution', 110);
close(fig);
end

function plotFirstFrames(films, frames, outFile)
nF = numel(films);
nCols = 5;
nRows = ceil(nF / nCols);
fig = figure('Visible', 'off', 'Position', [100 100 1500 300 * nRows]);
tl = tiledlayout(fig, nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:nF
    ax = nexttile(tl);
    im = frames{k};
    imshow(imadjust(im, stretchlim(im)), 'Parent', ax);
    title(ax, sprintf('%s, %d x %d px', films(k).name, films(k).width, films(k).height), ...
        'FontSize', 9, 'Interpreter', 'none');
end
exportgraphics(fig, outFile, 'Resolution', 72);
close(fig);
end
