# matlab-arthur : la méthode 2, sous MATLAB

Ce dossier contient le travail d'Arthur sur la méthode 2 du projet : mesurer la vitesse et l'orientation des cellules dans les films de l'Institut Curie, avec MATLAB. La méthode 1, sous Fiji, est dans le dossier `code plugins/`.

La méthode 2 reprend une boîte à outils publiée par Hohmann et al. en 2023, c'est-à-dire un ensemble de programmes MATLAB prêts à l'emploi. Son programme principal, `main.m`, prend les images d'un film deux par deux et mesure pour chaque paire :

- la vitesse des cellules, par PIV : l'image est découpée en petits carrés, et le programme cherche où chaque carré se retrouve dans l'image suivante ;
- l'orientation des cellules, c'est-à-dire la direction de leur axe, lue dans les fibres d'actine ;
- la dérive, le léger glissement de toute l'image d'une photo à l'autre, qui ne vient pas des cellules.

## Ce qu'il y a dans ce dossier

| Fichier | À quoi il sert |
|---|---|
| `hohmann-modifie/` | Les trois fichiers de Hohmann que nous avons modifiés, avec sa licence |
| `exporter_film.m` | Découpe un film en une image par fichier, le format que lit `main.m` |
| `figures_essai.m` | Trois figures pour un film déjà mesuré : les flèches de vitesse, l'orientation des cellules, la vitesse au fil du temps |
| `vitesse_deux_films.m` | La vitesse moyenne au fil du temps, pour plusieurs films sur la même figure |
| `flot_optique_vig.m` | Une autre façon de mesurer la vitesse, le flot optique de Vig et al. 2016 : il suit les changements de luminosité de l'image |
| `flot_optique_essai.m` | Compare le flot optique et la PIV sur un même film |
| `traceurs_essai.m` | Le test des particules virtuelles : des points posés sur l'image avancent avec la vitesse mesurée, et on regarde s'ils restent sur les mêmes cellules |
| `decalage_connu_essai.m` | Décale une image d'une distance connue et vérifie que la PIV retrouve cette distance |
| `derive_tous_films.m` | Mesure la dérive de chaque film et la compare d'un film à l'autre |

## Faire tourner la méthode 2

Il faut MATLAB et les boîtes à outils que liste le `Manual.pdf` de Hohmann, dont Image Processing.

1. Télécharger la boîte à outils de Hohmann : https://github.com/Herodot1/CollectiveCellMigration (bouton Code, puis Download ZIP). Nos modifications partent de sa dernière version, celle du 15 juin 2023 (commit `27eb3e9`).
2. Copier les trois fichiers de `hohmann-modifie/` dans son dossier `CrossCorrelationDenseLayer`, à la place des fichiers du même nom.
3. Préparer les films : un dossier qui contient un sous-dossier par film, avec une image par fichier `.tif`. Les films de Curie sont des piles d'images, et `exporter_film` les découpe.
4. Dans MATLAB, ouvrir `CrossCorrelationDenseLayer/main.m` et cliquer sur Run. Une fenêtre demande le dossier des films : choisir celui qui contient les sous-dossiers.
5. Chaque film reçoit deux dossiers de résultats : `Results` pour la vitesse et la dérive, `Results Orientation Analysis` pour l'orientation. Les autres scripts de ce dossier lisent ces résultats.

## Ce que nous avons changé dans le code de Hohmann

Chaque changement est marqué `[Curie]` dans le code, avec sa raison.

- Le faire tourner sur Mac. Le code avait des chemins écrits à la façon de Windows, trois fonctions appelées sous un autre nom que celui de leur fichier, alors que MATLAB les reconnaît à ce nom, et il lisait les fichiers cachés « ._ » que macOS crée sur les disques externes. Les films sont aussi traités l'un après l'autre, pour voir l'avancement image par image. Rien de tout ça ne change les résultats.
- Le contraste. Chaque pixel des films de Curie peut prendre 65 536 niveaux de gris, mais ces films n'en utilisent qu'une petite partie, d'environ 260 à 1 600. La boîte à outils travaille sur 256 niveaux : convertie telle quelle, l'image n'en garderait que 6 ou 7. Le contraste de chaque image est donc étiré avant la mesure. C'est le seul changement qui joue sur les chiffres.
- La détection des divisions cellulaires, coupée. Elle a appris sur un autre type d'images, des cellules de gliome en contraste de phase, alors que nos films montrent de l'actine en fluorescence.

Les réglages de mesure, comme la taille des carrés de la PIV, restent ceux de l'auteur.

## Les scripts : chemins et données

- Les images et les résultats ne sont pas sur GitHub. Les images sont des données de l'Institut Curie, non publiées, et restent sur nos disques. Le `.gitignore` de ce dossier écarte aussi les résultats (`.mat`, `.csv`) et les figures (`.png`, `.mp4`).
- La plupart des scripts se lancent avec le dossier d'un film déjà mesuré, par exemple `figures_essai('chemin/vers/s11_1')`. Le mode d'emploi de chacun est écrit en haut de son fichier. Sans argument, certains prennent les chemins du disque d'Arthur : il suffit de donner les siens.
- `decalage_connu_essai.m` et `derive_tous_films.m` ajoutent eux-mêmes la boîte à outils de Hohmann à MATLAB, depuis le disque d'Arthur : changer la ligne `hohmann = ...` au début du fichier.
- La taille d'un pixel, 0,918 µm, et le temps entre deux images, 15 minutes, sont écrits en haut des scripts. Ils viennent de la notice fournie avec les images.

## Licence et références

Le code de Hohmann et al. reste sous leur licence, recopiée dans `hohmann-modifie/LICENCE.txt` : usage scientifique et non commercial, copie et modification permises à condition de garder cette notice. Pour une publication, les auteurs demandent de citer leur article.

- Hohmann U et al. « A toolbox to analyze collective cell migration, proliferation and cellular organization simultaneously ». Cell Adhes Migr. 2023. doi: 10.1080/19336918.2023.2276615.
- Thielicke W, Stamhuis EJ. « PIVlab – Towards User-friendly, Affordable and Accurate Digital Particle Image Velocimetry in MATLAB ». J Open Res Softw. 2014;2:e30. doi: 10.5334/jors.bl. La PIV de la boîte à outils de Hohmann vient de PIVlab.
- Vig DK et al. « On the Quantification of Cellular Velocity Fields ». Biophys J. 2016;110(7):1469-1475. doi: 10.1016/j.bpj.2016.02.032. Le flot optique et le test des particules virtuelles sont écrits d'après cet article, leur code n'étant pas en accès libre.

Arthur Dalia, PFE ESME et Institut Curie, décembre 2026.
