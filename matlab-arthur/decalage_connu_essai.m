function decalage_connu_essai(filmFolder, outFolder)
% DECALAGE_CONNU_ESSAI  Niveau 1 de la validation : une vraie image est
% décalée d'un nombre de pixels connu, et on regarde si la PIV de Hohmann,
% avec les réglages de main.m, retrouve ce décalage. Teste aussi l'image
% comparée à elle-même (vitesse nulle attendue) et le temps inversé sur une
% vraie paire (vitesse opposée attendue).
%
%   decalage_connu_essai()                       film s11_1 d'Essai 1
%   decalage_connu_essai(filmFolder, outFolder)
%
% PFE Curie, 6 décembre 2026.

SHIFTS = [0 0; 0.1 0; 0.25 0; 0.5 0; 0.75 0; 1 0; 0.5 0.5; 2 1; 4.3 -2.7];  % px, x vers la droite, y vers le bas
EDGE_PX = 40;   % vecteurs ignorés près du bord, où l'image décalée est complétée

if nargin < 1 || isempty(filmFolder)
    filmFolder = '/Volumes/Arthur1/Projet Institut Curie/Essai 1/s11_1';
end
if nargin < 2 || isempty(outFolder)
    outFolder = '/Volumes/Arthur1/Projet Institut Curie/Tests/Decalage connu';
end
if ~exist(outFolder, 'dir'), mkdir(outFolder); end

hohmann = ['/Volumes/Arthur1/Projet Institut Curie/Code/' ...
    'CollectiveCellMigration/CrossCorrelationDenseLayer'];
addpath(hohmann, fullfile(hohmann, 'PIVlab Analysis'));
params = cell(1, 23);
[params{:}] = ParameterFunctionMain;
[s, p, r] = deal(params{2}, params{3}, params{4});

files = dir(fullfile(filmFolder, '*.tif'));
files(startsWith({files.name}, '.')) = [];
frame1 = double(imread(fullfile(filmFolder, files(1).name)));
frame2 = double(imread(fullfile(filmFolder, files(2).name)));
[H, W] = size(frame1);
fill = median(frame1(:));

fprintf('Décalage imposé (px) | retrouvé en moyenne (px) | erreur moyenne par flèche (px) | flèches rejetées\n');
nS = size(SHIFTS, 1);
results = NaN(nS, 5);
for k = 1:nS
    d = SHIFTS(k, :);
    % Les deux images sont décalées d'un demi-pas chacune : elles passent
    % par la même interpolation et restent aussi nettes l'une que l'autre.
    a = imtranslate(frame1, -d / 2, 'cubic', 'FillValues', fill);
    b = imtranslate(frame1, d / 2, 'cubic', 'FillValues', fill);
    [u, v, x, y, rejected] = runPiv(a, b, s, p, r);
    inside = x > EDGE_PX & x < W - EDGE_PX & y > EDGE_PX & y < H - EDGE_PX;
    mu = mean(u(inside), 'omitnan');
    mv = mean(v(inside), 'omitnan');
    err = sqrt(mean((u(inside) - d(1)).^2 + (v(inside) - d(2)).^2, 'omitnan'));
    results(k, :) = [mu, mv, err, rejected, nnz(inside)];
    fprintf('(%+5.2f, %+5.2f)       | (%+6.3f, %+6.3f)         | %5.3f                          | %4.1f %%\n', ...
        d(1), d(2), mu, mv, err, 100 * rejected);
end

% Temps inversé sur la vraie paire 1 -> 2 : la PIV doit rendre l'opposé.
[uF, vF, x, y] = runPiv(frame1, frame2, s, p, r);
[uB, vB] = runPiv(frame2, frame1, s, p, r);
inside = x > EDGE_PX & x < W - EDGE_PX & y > EDGE_PX & y < H - EDGE_PX;
sumU = uF(inside) + uB(inside);
sumV = vF(inside) + vB(inside);
fprintf('\nTemps inversé, vraie paire 1 -> 2 : aller (%+.3f, %+.3f) px, retour (%+.3f, %+.3f) px\n', ...
    mean(uF(inside)), mean(vF(inside)), mean(uB(inside)), mean(vB(inside)));
fprintf('Aller + retour, en moyenne (%+.3f, %+.3f) px ; flèche par flèche, écart typique %.2f px pour des flèches de %.2f px\n', ...
    mean(sumU), mean(sumV), sqrt(mean(sumU.^2 + sumV.^2)), mean(hypot(uF(inside), vF(inside))));

tab = array2table([SHIFTS, results], 'VariableNames', {'imposed_dx', 'imposed_dy', ...
    'found_dx', 'found_dy', 'rms_error_px', 'rejected_fraction', 'n_vectors'});
writetable(tab, fullfile(outFolder, 'decalage_connu.csv'));
plotShifts(SHIFTS, results, fullfile(outFolder, 'decalage_connu.png'));
fprintf('\nRésultats dans %s\n', outFolder);
end

function [u, v, x, y, rejected] = runPiv(a, b, s, p, r)
% Même chaîne que main.m : contraste étiré, PIV en 4 passages, nettoyage.
im1 = prepare(uint16(round(a)));
im2 = prepare(uint16(round(b)));
[x, y, uRaw, vRaw, typevector, ~] = piv_analysis(im1, im2, p, s, 1, false);
[uNan, ~, ~] = post_proc_wrapper(uRaw, vRaw, typevector, r, false);
rejected = mean(isnan(uNan(:)));
[u, v, ~] = post_proc_wrapper(uRaw, vRaw, typevector, r, true);
end

function im = prepare(raw)
im = im2uint8(imadjust(raw, stretchlim(raw)));
im = double(im) ./ max(double(im(:)));
end

function plotShifts(shifts, results, outFile)
fig = figure('Visible', 'off', 'Position', [100 100 620 520]);
ax = axes(fig, 'FontSize', 14);   % lisible une fois projetée
hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
imposed = [shifts(:, 1); shifts(:, 2)];
found = [results(:, 1); results(:, 2)];
lim = [min(imposed) - 0.5, max(imposed) + 0.5];
plot(ax, lim, lim, 'Color', [0.6 0.6 0.6]);
plot(ax, shifts(:, 1), results(:, 1), 'o', 'Color', [0.15 0.35 0.75], 'MarkerFaceColor', [0.15 0.35 0.75]);
plot(ax, shifts(:, 2), results(:, 2), 's', 'Color', [0.85 0.33 0.10], 'MarkerFaceColor', [0.85 0.33 0.10]);
xlim(ax, lim); ylim(ax, lim);
xlabel(ax, 'imposed shift (px)');
ylabel(ax, 'found by the PIV, mean (px)');
legend(ax, {'perfect answer', 'x', 'y'}, 'Location', 'northwest');
title(ax, 'Known shift, PIV of main.m');
exportgraphics(fig, outFile, 'Resolution', 110);
close(fig);
end
