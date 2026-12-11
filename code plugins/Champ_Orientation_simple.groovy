#@ ImagePlus imp
#@ String (visibility=MESSAGE, value="<html><b>Champ d'orientation des cellules</b> (tenseur de structure, comme OrientationJ)<br>Astuce : trace un rectangle sur la piste avant de lancer. Sans sélection, toute l'image est analysée.</html>", required=false) aide
#@ Integer (label="Canal à analyser", value=1, min=1) canal
#@ Double (label="Lissage avant le gradient σ (px)", value=1.0, min=0.0, stepSize=0.5) sigmaGradient
#@ Double (label="Taille de la fenêtre locale σw (px), ~ demi-largeur d'une cellule", value=8.0, min=1.0, stepSize=1.0) sigmaFenetre
#@ Integer (label="Pas de la grille (px)", value=16, min=2) pas
#@ Double (label="Cohérence minimale (0 à 1)", value=0.10, min=0.0, max=1.0, stepSize=0.05) coherenceMin
#@ Double (label="Taille d'un pixel (µm)", value=0.918, min=0.0) taillePixel
#@ String (label="Direction de la piste", choices={"Verticale", "Horizontale"}, style="radioButtonHorizontal") directionPiste

/*
 * ============================================================================
 *  CHAMP D'ORIENTATION  -  Projet CellCancer (ESME x Institut Curie)
 * ============================================================================
 *
 *  À QUOI ÇA SERT
 *  Les cellules (C2C12, actine marquée) sont allongées. Ce script mesure, en
 *  chaque point d'une grille et pour chaque image du film, dans quelle
 *  direction elles sont orientées.
 *
 *  LES LIGNES "#@" TOUT EN HAUT
 *  Fiji les lit pour construire la fenêtre de réglages qui s'ouvre au lancement.
 *  Chaque ligne crée une variable (canal, pas, ...) utilisable dans le script.
 *  Fiji se souvient des dernières valeurs saisies.
 *
 *  PRINCIPE : LE TENSEUR DE STRUCTURE (même méthode qu'OrientationJ)
 *   1. Gradient de l'image (fx, fy) : il pointe là où l'intensité change le plus,
 *      c'est-à-dire PERPENDICULAIREMENT aux fibres d'actine / aux cellules.
 *   2. On moyenne localement (flou gaussien de taille σw) les produits
 *          Jxx = <fx²>     Jyy = <fy²>     Jxy = <fx·fy>
 *      On moyenne des produits (et pas fx, fy directement) car un gradient et
 *      son opposé (bord gauche / bord droit d'une cellule) s'annuleraient.
 *   3. En chaque point on en déduit :
 *          angle      θ = ½ · atan2(2·Jxy, Jyy − Jxx)
 *          cohérence  C = √((Jyy − Jxx)² + 4·Jxy²) / (Jxx + Jyy)
 *      C = 1 : toutes les structures sont parallèles ; C = 0 : aucune direction
 *      ne domine (bruit, zone vide, cellules dans tous les sens).
 *      Les points dont la cohérence est trop faible sont ignorés dans les moyennes.
 *
 *  CONVENTION DES ANGLES
 *   θ est entre 0° et 180° : une orientation n'a pas de sens (une cellule à 10°
 *   est la même qu'à 190°). 0° = horizontale, 90° = verticale, angle compté dans
 *   le sens trigonométrique à l'écran (vers le haut). Attention : dans une image,
 *   l'axe y pointe vers le BAS ; la formule ci-dessus en tient déjà compte.
 *
 *  PARAMÈTRE D'ORDRE NÉMATIQUE S
 *   Mesure si les cellules sont alignées entre elles : S = |moyenne de e^(2iθ)|.
 *   S = 1 : toutes parallèles ; S = 0 : orientées au hasard.
 *   On travaille avec 2θ pour que 0° et 180° (même orientation) comptent pareil.
 *
 *  RÉSULTATS (dossier <image>_analyse, à côté de l'image)
 *   <image>_orientation_champ.csv   un angle par point de grille et par image
 *   <image>_orientation_resume.csv  par image : S, angle moyen, cohérence moyenne
 *   <image>_orientation_profil.csv  angle moyen selon la position à travers la
 *                                   piste (moyenné le long de la piste et dans le temps)
 *   <image>_orientation_profil.png  graphique de ce profil
 *  + des traits colorés dessinés sur l'image (couleur = angle).
 */

import ij.IJ
import ij.ImagePlus
import ij.gui.Line
import ij.gui.Overlay
import ij.gui.Plot
import ij.gui.Roi
import ij.measure.ResultsTable
import ij.process.Blitter
import ij.process.FloatProcessor
import java.awt.Color

// ============================================================================
//  FONCTIONS
// ============================================================================

/** Multiplie deux images pixel par pixel et renvoie le résultat (nouvelle image). */
FloatProcessor multiplier(FloatProcessor a, FloatProcessor b) {
    FloatProcessor resultat = (FloatProcessor) a.duplicate()
    resultat.copyBits(b, 0, 0, Blitter.MULTIPLY)
    return resultat
}

/**
 * Calcule les 3 images du tenseur de structure : [Jxx, Jyy, Jxy] (voir l'en-tête).
 * Tout est fait avec des fonctions d'ImageJ sur l'image entière : pas de boucle sur les pixels.
 */
List<FloatProcessor> tenseurDeStructure(FloatProcessor image, double sigmaGradient, double sigmaFenetre) {
    // a) Léger flou, pour que le bruit des pixels ne domine pas le gradient.
    FloatProcessor lisse = (FloatProcessor) image.duplicate()
    if (sigmaGradient > 0) lisse.blurGaussian(sigmaGradient)

    // b) Gradient par différence centrée :  fx(x,y) = [ I(x+1,y) − I(x−1,y) ] / 2   (idem pour fy).
    //    convolve() fait glisser le petit noyau [-0.5, 0, 0.5] sur toute l'image :
    //    noyau de 3x1 pixels pour la direction x, de 1x3 pixels pour la direction y.
    float[] noyau = [-0.5f, 0f, 0.5f] as float[]
    FloatProcessor fx = (FloatProcessor) lisse.duplicate()
    fx.convolve(noyau, 3, 1)
    FloatProcessor fy = (FloatProcessor) lisse.duplicate()
    fy.convolve(noyau, 1, 3)

    // c) Produits des gradients, puis moyenne locale par un flou gaussien de taille σw.
    FloatProcessor jxx = multiplier(fx, fx)
    FloatProcessor jyy = multiplier(fy, fy)
    FloatProcessor jxy = multiplier(fx, fy)
    jxx.blurGaussian(sigmaFenetre)
    jyy.blurGaussian(sigmaFenetre)
    jxy.blurGaussian(sigmaFenetre)
    return [jxx, jyy, jxy]
}

/** Indique à Fiji sur quelle image t de la séquence afficher un dessin (trait, flèche...). */
void placerSurImage(Roi dessin, ImagePlus imp, int canal, int t, boolean tempsEnFrames) {
    if (imp.isHyperStack()) dessin.setPosition(canal, tempsEnFrames ? 1 : t, tempsEnFrames ? t : 1)
    else dessin.setPosition(t)
}

// ============================================================================
//  ÉTAPE 1 : PRÉPARATION
// ============================================================================

// Selon le fichier, le temps est rangé dans les "frames" (T) ou dans les "slices" (Z).
boolean tempsEnFrames = imp.getNFrames() > 1
int nbImages = tempsEnFrames ? imp.getNFrames() : imp.getNSlices()

// Zone analysée : le rectangle tracé sur l'image, ou toute l'image s'il n'y en a pas.
int x0 = 0, y0 = 0, largeur = imp.getWidth(), hauteur = imp.getHeight()
Roi selection = imp.getRoi()
if (selection != null && selection.isArea()) {
    def cadre = selection.getBounds()
    x0 = cadre.x; y0 = cadre.y; largeur = cadre.width; hauteur = cadre.height
}

// Grille de mesure : on découpe la zone en cases de "pas" x "pas" pixels,
// et on mesure l'orientation au centre de chaque case.
int nbColonnes = largeur.intdiv(pas)
int nbLignes = hauteur.intdiv(pas)
if (nbColonnes == 0 || nbLignes == 0) { IJ.error("Champ d'orientation", "Zone trop petite : réduis le pas de la grille."); return }

// Profil à travers la piste : piste verticale -> on regroupe les points par COLONNE de la grille,
// piste horizontale -> par LIGNE. Pour chaque groupe on cumule cos 2θ, sin 2θ (voir l'en-tête).
boolean pisteVerticale = directionPiste == "Verticale"
int nbPositions = pisteVerticale ? nbColonnes : nbLignes
double[] profilCos = new double[nbPositions]
double[] profilSin = new double[nbPositions]
int[] profilNombre = new int[nbPositions]

ResultsTable champ = new ResultsTable()     // un point de grille par ligne
ResultsTable resume = new ResultsTable()    // une image par ligne

// Dessins sur l'image : on garde ceux déjà présents (ex : flèches de la PIV),
// mais on efface les traits laissés par un lancement précédent de ce script.
Overlay dessins = imp.getOverlay() ?: new Overlay()
dessins.remove("orientation")
int MAX_TRAITS = 200000   // au-delà, Fiji devient très lent : on arrête de dessiner (les CSV restent complets)

// ============================================================================
//  ÉTAPE 2 : ANALYSE DE CHAQUE IMAGE DU FILM
// ============================================================================

for (int t = 1; t <= nbImages; t++) {
    IJ.showStatus("Orientation : image " + t + " / " + nbImages)
    IJ.showProgress(t, nbImages)

    // a) Image numéro t, convertie en 32 bits (nombres à virgule) pour les calculs.
    int index = tempsEnFrames ? imp.getStackIndex(canal, 1, t) : imp.getStackIndex(canal, t, 1)
    FloatProcessor image = imp.getStack().getProcessor(index).convertToFloatProcessor()

    // b) Tenseur de structure sur toute l'image.
    def (jxx, jyy, jxy) = tenseurDeStructure(image, sigmaGradient, sigmaFenetre)

    // c) Angle et cohérence en chaque point de la grille.
    double sommeCos = 0, sommeSin = 0, sommeCoherence = 0
    int nbValides = 0
    for (int j = 0; j < nbLignes; j++) {
        for (int i = 0; i < nbColonnes; i++) {
            int x = x0 + i * pas + pas.intdiv(2)     // centre de la case (i, j)
            int y = y0 + j * pas + pas.intdiv(2)
            double a = jxx.getf(x, y), b = jyy.getf(x, y), c = jxy.getf(x, y)

            double angle = Math.toDegrees(0.5 * Math.atan2(2 * c, b - a))   // entre -90° et +90°
            if (angle < 0) angle += 180                                      // ramené entre 0° et 180°
            double coherence = (a + b) > 0 ? Math.sqrt((b - a) * (b - a) + 4 * c * c) / (a + b) : 0
            boolean valide = coherence >= coherenceMin

            champ.incrementCounter()
            champ.addValue("image", t)
            champ.addValue("x_px", x)
            champ.addValue("y_px", y)
            champ.addValue("x_um", x * taillePixel)
            champ.addValue("y_um", y * taillePixel)
            champ.addValue("angle_deg", angle)
            champ.addValue("coherence", coherence)
            champ.addValue("valide", valide ? 1 : 0)
            if (!valide) continue

            // Pour moyenner des orientations, on additionne les vecteurs (cos 2θ, sin 2θ).
            double cos2 = Math.cos(Math.toRadians(2 * angle))
            double sin2 = Math.sin(Math.toRadians(2 * angle))
            sommeCos += cos2; sommeSin += sin2; sommeCoherence += coherence; nbValides++
            int p = pisteVerticale ? i : j
            profilCos[p] += cos2; profilSin[p] += sin2; profilNombre[p]++

            // Trait centré sur le point, dans la direction θ, coloré selon l'angle (teinte = θ).
            if (dessins.size() < MAX_TRAITS) {
                double demiLongueur = 0.42 * pas
                double dx = Math.cos(Math.toRadians(angle)) * demiLongueur
                double dy = -Math.sin(Math.toRadians(angle)) * demiLongueur   // "−" : l'axe y de l'image va vers le bas
                Line trait = new Line(x - dx, y - dy, x + dx, y + dy)
                trait.setStrokeColor(Color.getHSBColor((float) (angle / 180), 1f, 1f))
                trait.setStrokeWidth(1.5)
                trait.setName("orientation")
                placerSurImage(trait, imp, canal, t, tempsEnFrames)
                dessins.add(trait)
            }
        }
    }

    // d) Bilan de l'image : paramètre d'ordre S = longueur du vecteur moyen (cos 2θ, sin 2θ),
    //    et angle moyen = moitié de l'angle de ce vecteur moyen.
    double S = nbValides > 0 ? Math.hypot(sommeCos, sommeSin) / nbValides : Double.NaN
    double angleMoyen = Math.toDegrees(0.5 * Math.atan2(sommeSin, sommeCos))
    if (angleMoyen < 0) angleMoyen += 180
    resume.incrementCounter()
    resume.addValue("image", t)
    resume.addValue("n_valides", nbValides)
    resume.addValue("n_points", nbColonnes * nbLignes)
    resume.addValue("S_ordre_nematique", S)
    resume.addValue("angle_moyen_deg", nbValides > 0 ? angleMoyen : Double.NaN)
    resume.addValue("coherence_moyenne", nbValides > 0 ? sommeCoherence / nbValides : Double.NaN)
}
IJ.showProgress(1.0)

// ============================================================================
//  ÉTAPE 3 : PROFIL D'ORIENTATION À TRAVERS LA PISTE (moyenné le long de la piste et dans le temps)
// ============================================================================

ResultsTable profil = new ResultsTable()
double largeurPiste = pisteVerticale ? largeur : hauteur
for (int p = 0; p < nbPositions; p++) {
    if (profilNombre[p] == 0) continue

    // Position du centre de la colonne (ou ligne) par rapport au MILIEU de la piste, en µm.
    double position = (p * pas + pas / 2.0 - largeurPiste / 2.0) * taillePixel

    double Slocal = Math.hypot(profilCos[p], profilSin[p]) / profilNombre[p]
    double angle = Math.toDegrees(0.5 * Math.atan2(profilSin[p], profilCos[p]))   // entre -90° et +90°
    // Piste verticale : les angles tournent autour de 90°, on les met entre 0° et 180°.
    // Piste horizontale : ils tournent autour de 0°, on les laisse entre -90° et +90°.
    // Ainsi la courbe ne fait pas de saut artificiel (ex. 179° -> 1°).
    if (pisteVerticale && angle < 0) angle += 180
    // Écart-type "circulaire" des orientations (statistiques circulaires, appliquées à 2θ).
    double ecartType = Math.toDegrees(0.5 * Math.sqrt(-2 * Math.log(Slocal)))

    profil.incrementCounter()
    profil.addValue("position_um", position)
    profil.addValue("position_sur_largeur", position / (largeurPiste * taillePixel))   // de -0.5 à +0.5
    profil.addValue("angle_moyen_deg", angle)
    profil.addValue("ecart_type_deg", ecartType)
    profil.addValue("S_local", Slocal)
    profil.addValue("n", profilNombre[p])
}

// S global, sur tous les points valides de toutes les images.
double Sglobal = Math.hypot(profilCos.sum() as double, profilSin.sum() as double) / (profilNombre.sum() as int)

// ============================================================================
//  ÉTAPE 4 : ENREGISTREMENT ET AFFICHAGE
// ============================================================================

// Dossier de sortie "<image>_analyse", à côté du fichier de l'image (ou dans le dossier personnel).
String nom = imp.getShortTitle()
String dossierImage = imp.getOriginalFileInfo()?.directory ?: System.getProperty("user.home")
File dossier = new File(dossierImage, nom + "_analyse")
dossier.mkdirs()

[champ, resume, profil].each { it.showRowNumbers(false) }
champ.save(new File(dossier, nom + "_orientation_champ.csv").getPath())
resume.save(new File(dossier, nom + "_orientation_resume.csv").getPath())
profil.save(new File(dossier, nom + "_orientation_profil.csv").getPath())

Plot graphique = new Plot("Profil d'orientation - " + nom, "Position à travers la piste (µm)", "Angle (°)")
graphique.setColor(Color.BLUE)
graphique.addPoints(profil.getColumn("position_um"), profil.getColumn("angle_moyen_deg"),
                    profil.getColumn("ecart_type_deg"), Plot.CONNECTED_CIRCLES)   // barres = écart-type
graphique.setColor(Color.GRAY)
graphique.addText("S global = " + IJ.d2s(Sglobal, 3), 0.02, 0.08)
IJ.saveAs(graphique.getImagePlus(), "PNG", new File(dossier, nom + "_orientation_profil.png").getPath())

imp.setOverlay(dessins)
resume.show("Orientation - résumé par image")
graphique.show()

IJ.log("[Orientation] " + nbImages + " image(s), " + (nbColonnes * nbLignes) + " points par image.")
IJ.log("[Orientation] S global = " + IJ.d2s(Sglobal, 3) + "  (1 = cellules toutes parallèles, 0 = au hasard)")
IJ.log("[Orientation] Résultats dans : " + dossier.getPath())
