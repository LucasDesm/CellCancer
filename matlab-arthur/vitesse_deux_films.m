function vitesse_deux_films(filmFolders, outFile)
% VITESSE_DEUX_FILMS  Vitesse moyenne au fil du film, pour plusieurs films :
% dérive retirée en trait plein, brute en pointillés. Lit seulement les
% résultats de main.m (Results/VelocityField.mat de chaque film).
%
%   vitesse_deux_films({'.../Essai 1/s11_1', '.../Essai 2/s1_1'}, 'figure.png')
%
% PFE Curie, 6 décembre 2026.

PIXEL_UM  = 0.918;                     % µm par pixel, ReadMe.txt des images
FRAME_MIN = 15;                        % minutes entre deux images, idem
UM_PER_H  = PIXEL_UM * 60 / FRAME_MIN; % 1 px par image = 3,672 µm/h
COLORS = [0.15 0.35 0.75; 0.85 0.33 0.10; 0.30 0.60 0.30];

fig = figure('Visible', 'off', 'Position', [100 100 900 560]);
ax = axes(fig, 'FontSize', 14);   % lisible une fois projetée
hold(ax, 'on'); grid(ax, 'on');
labels = {};
for k = 1:numel(filmFolders)
    d = load(fullfile(filmFolders{k}, 'Results', 'VelocityField.mat'), 'VelField', 'VelFieldDrift');
    n = size(d.VelField, 4) - 1;
    [raw, corrected] = deal(NaN(1, n));
    for i = 1:n
        u = d.VelField(:, :, 1, i + 1);
        v = d.VelField(:, :, 2, i + 1);
        du = d.VelFieldDrift(1, i + 1);
        dv = d.VelFieldDrift(2, i + 1);
        raw(i) = UM_PER_H * mean(hypot(u(:), v(:)), 'omitnan');
        corrected(i) = UM_PER_H * mean(hypot(u(:) - du, v(:) - dv), 'omitnan');
    end
    t = (1:n) * FRAME_MIN / 60;        % fin de chaque intervalle, en heures
    [~, name] = fileparts(filmFolders{k});
    c = COLORS(k, :);
    plot(ax, t, corrected, '-o', 'Color', c, 'LineWidth', 2, 'MarkerFaceColor', c, 'MarkerSize', 4);
    plot(ax, t, raw, '--', 'Color', c + 0.5 * (1 - c), 'LineWidth', 1.2);
    labels = [labels, {sprintf('%s, dérive retirée : moyenne %s µm/h', name, strrep(sprintf('%.1f', mean(corrected)), '.', ',')), ...
        sprintf('%s, brute : moyenne %s µm/h', name, strrep(sprintf('%.1f', mean(raw)), '.', ','))}]; %#ok<AGROW>
end
ylim(ax, [0 15]);
xlim(ax, [0 5.25]);
xticks(ax, 0:5);
xlabel(ax, 'temps (h)');
ylabel(ax, 'vitesse moyenne (µm/h)');
legend(ax, labels, 'Location', 'south', 'Interpreter', 'none');
title(ax, 'Vitesse moyenne des cellules au fil du film');
exportgraphics(fig, outFile, 'Resolution', 110);
close(fig);
fprintf('Figure : %s\n', outFile);
end
