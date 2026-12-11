function exporter_film(srcTif, dstFolder, prefix)
% EXPORTER_FILM  Découpe un film TIFF de plusieurs images en une image par
% fichier, comme l'export de Fiji l'a fait pour s11_1 : main.m de Hohmann ne
% lit pas les piles. Les pixels sont recopiés tels quels, en 16 bits, sans
% compression, et vérifiés après écriture.
%
%   exporter_film(srcTif, dstFolder, prefix)
%   exemple : exporter_film('.../Images/C2_2019_08_06_s1_1_t1-t21.tif', ...
%                           '.../Essai 2/s1_1', 's1_1')
%
% PFE Curie, 6 décembre 2026.

if ~exist(dstFolder, 'dir'), mkdir(dstFolder); end
n = numel(imfinfo(srcTif));
for k = 1:n
    im = imread(srcTif, k);
    out = fullfile(dstFolder, sprintf('%s_%04d.tif', prefix, k - 1));
    imwrite(im, out, 'Compression', 'none');
    if ~isequal(imread(out), im)
        error('exporter_film:copie', 'Image %d mal recopiée : %s', k, out);
    end
end
fprintf('%d images écrites dans %s, identiques au film pixel par pixel\n', n, dstFolder);
end
