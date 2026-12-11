#@ ImagePlus imp
#@ String (visibility=MESSAGE, value="<html><b>Champ de vitesse des cellules (PIV)</b><br>vx &gt; 0 vers la droite, vy &gt; 0 vers le HAUT de l'image.<br>Astuce : trace un rectangle sur la piste avant de lancer. Sans sélection, toute l'image est analysée.</html>", required=false) aide
#@ Integer (label="Canal à analyser", value=1, min=1) canal
#@ Integer (label="Taille des fenêtres (px)", value=32, min=8) tailleFenetre
#@ Integer (label="Pas entre deux fenêtres (px)", value=16, min=1) pas
#@ Integer (label="Déplacement maximal cherché entre 2 images (px)", value=15, min=1) dMax
#@ Double (label="Taille d'un pixel (µm)", value=0.918, min=0.0) taillePixel
#@ Double (label="Temps entre deux images (min)", value=15.0, min=0.0) intervalle
#@ Double (label="Corrélation minimale (0 à 1)", value=0.2, min=0.0, max=1.0, stepSize=0.05) correlationMin
#@ Double (label="Seuil du test de la médiane", value=2.0, min=0.5, stepSize=0.5) seuilMediane
#@ String (label="Direction de la piste", choices={"Verticale", "Horizontale"}, style="radioButtonHorizontal") directionPiste
#@ Double (label="Échelle des flèches (longueur = déplacement x échelle)", value=2.0, min=0.1) echelle

/*
 * ============================================================================
 *  CHAMP DE VITESSE (PIV)  -  Projet CellCancer (ESME x Institut Curie)
 * ============================================================================
 *
 *  À QUOI ÇA SERT
 *  Mesurer comment les cellules se déplacent d'une image à la suivante, en
 *  chaque point d'une grille : on obtient un champ de vecteurs vitesse.
 *
 *  LES LIGNES "#@" TOUT EN HAUT
 *  Fiji les lit pour construire la fenêtre de réglages qui s'ouvre au lancement.
 *  Chaque ligne crée une variable (tailleFenetre, pas, ...) utilisable dans le script.
 *
 *  PRINCIPE DE LA PIV (Particle Image Velocimetry)
 *   1. On découpe l'image t en petites fenêtres carrées (32 x 32 px par défaut),
 *      espacées de "pas" pixels (16 px : les fenêtres se chevauchent de moitié).
 *   2. Pour chaque fenêtre, on cherche où ce motif se retrouve dans l'image t+1 :
 *      on décale la fenêtre de (dx, dy) pixels, pour tous les décalages entre
 *      −dMax et +dMax, et on mesure à chaque fois la ressemblance avec le
 *      coefficient de corrélation de Pearson r :
 *          r = Σ a·b / √(Σ a² · Σ b²)     (a, b = pixels moins leur moyenne)
 *          r = 1 : motifs identiques ;  r ≈ 0 : aucun rapport.
 *   3. Le décalage qui donne le r le plus grand est le déplacement de la fenêtre.
 *      On l'affine à une fraction de pixel près en faisant passer une parabole
 *      par le pic de r et ses deux voisins.
 *   4. Vitesse = déplacement (px) × taille du pixel (µm) / temps entre images (h).
 *
 *   Ce calcul "direct" (on essaie tous les décalages) est plus lent que la
 *   méthode par FFT du script d'origine, mais beaucoup plus simple à comprendre.
 *   Pour compenser, il est réparti sur tous les cœurs du processeur.
 *
 *  NETTOYAGE DES VECTEURS FAUX
 *   - Si r < corrélation minimale, le vecteur est rejeté (fenêtre sans motif net).
 *   - Test de la médiane normalisée (Westerweel & Scarano 2005) : un vecteur
 *     très différent de ses 8 voisins est sûrement une erreur ; on le remplace
 *     par la médiane de ses voisins.
 *   Colonne "flag" des résultats : 0 = mesuré, 1 = remplacé, 2 = rejeté (NaN).
 *
 *  CONVENTION
 *   vx > 0 vers la droite, vy > 0 vers le HAUT de l'image (même repère que les
 *   angles du script d'orientation). Vitesses en µm/h.
 *
 *  RÉSULTATS (dossier <image>_analyse, à côté de l'image)
 *   <image>_PIV_champ.csv    un vecteur par fenêtre et par paire d'images
 *   <image>_PIV_resume.csv   par paire d'images : vitesses moyennes, v_rms
 *   <image>_PIV_profil.csv   vx et vy moyens selon la position à travers la piste
 *                            (moyennés le long de la piste et dans le temps)
 *   <image>_PIV_profil.png   graphique de ce profil
 *  + des flèches jaunes dessinées sur l'image (déplacement x échelle).
 */

import ij.IJ
import ij.ImagePlus
import ij.gui.Arrow
import ij.gui.Overlay
import ij.gui.Plot
import ij.gui.Roi
import ij.measure.ResultsTable
import groovy.transform.CompileStatic
import java.awt.Color
import java.util.function.IntConsumer
import java.util.stream.IntStream

// ============================================================================
//  LE CŒUR DE LA PIV : LA CORRÉLATION
//  Cette partie fait des milliards d'opérations : "@CompileStatic" la fait
//  compiler comme du Java, ce qui la rend environ 50 fois plus rapide.
// ============================================================================

@CompileStatic
class Correlation {

    /** Valeur du pixel (x, y). En dehors de l'image, on prend le pixel du bord le plus proche. */
    static float pixel(float[] image, int largeur, int hauteur, int x, int y) {
        x = Math.max(0, Math.min(largeur - 1, x))
        y = Math.max(0, Math.min(hauteur - 1, y))
        return image[y * largeur + x]
    }

    /**
     * Cherche où la fenêtre n x n de l'image A (coin haut-gauche en x0, y0) se retrouve dans l'image B.
     * Renvoie {dx, dy, r} : déplacement en pixels (dy compté vers le BAS, comme dans l'image)
     * et corrélation obtenue ; ou null si on ne trouve rien de fiable.
     */
    static double[] deplacement(float[] A, float[] B, int largeur, int hauteur, int x0, int y0, int n, int dMax) {
        // a) Pixels de la fenêtre dans l'image A, moins leur moyenne :
        //    Pearson compare les variations d'intensité, pas le niveau de gris moyen.
        double[] a = new double[n * n]
        double moyenne = 0
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) {
                a[j * n + i] = pixel(A, largeur, hauteur, x0 + i, y0 + j)
                moyenne += a[j * n + i]
            }
        }
        moyenne /= n * n
        double sommeA2 = 0
        for (int k = 0; k < n * n; k++) {
            a[k] -= moyenne
            sommeA2 += a[k] * a[k]
        }
        if (sommeA2 == 0) return null   // fenêtre uniforme : aucun motif à suivre

        // b) On essaie tous les décalages (dx, dy) et on calcule r pour chacun.
        //    Pour aller vite, on accumule en un seul passage Σb, Σb² et Σa·b,
        //    puis Σ(b − moyenne de b)² = Σb² − (Σb)²/N.
        int cote = 2 * dMax + 1
        double[] r = new double[cote * cote]
        for (int dy = -dMax; dy <= dMax; dy++) {
            for (int dx = -dMax; dx <= dMax; dx++) {
                double sB = 0, sB2 = 0, sAB = 0
                for (int j = 0; j < n; j++) {
                    for (int i = 0; i < n; i++) {
                        double b = pixel(B, largeur, hauteur, x0 + i + dx, y0 + j + dy)
                        sB += b
                        sB2 += b * b
                        sAB += a[j * n + i] * b
                    }
                }
                double sommeB2 = sB2 - sB * sB / (n * n)
                r[(dy + dMax) * cote + (dx + dMax)] = sommeB2 > 0 ? sAB / Math.sqrt(sommeA2 * sommeB2) : 0
            }
        }

        // c) Le meilleur décalage est celui qui donne le plus grand r.
        int meilleur = 0
        for (int k = 1; k < r.length; k++) {
            if (r[k] > r[meilleur]) meilleur = k
        }
        int dxPic = meilleur % cote - dMax
        int dyPic = meilleur.intdiv(cote) - dMax
        // Pic au bord de la zone de recherche : le vrai déplacement dépasse peut-être dMax -> rejeté.
        if (Math.abs(dxPic) == dMax || Math.abs(dyPic) == dMax) return null

        // d) Précision sous-pixel : parabole par le pic et ses 2 voisins, en x puis en y.
        double rPic = r[meilleur]
        double ddx = sommetParabole(r[meilleur - 1], rPic, r[meilleur + 1])
        double ddy = sommetParabole(r[meilleur - cote], rPic, r[meilleur + cote])
        return [dxPic + ddx, dyPic + ddy, rPic] as double[]
    }

    /** Position (entre -0.5 et +0.5) du sommet de la parabole passant par (-1, gauche), (0, centre), (+1, droite). */
    static double sommetParabole(double gauche, double centre, double droite) {
        double courbure = gauche - 2 * centre + droite
        return courbure < 0 ? (gauche - droite) / (2 * courbure) : 0
    }

    /**
     * Déplacement de TOUTES les fenêtres entre les images A et B (cx, cy = centres des fenêtres).
     * Les lignes de la grille sont réparties entre les cœurs du processeur (".parallel()").
     * Résultats rangés dans u, v (déplacement en px) et r (corrélation) ; NaN si échec.
     */
    static void champ(float[] A, float[] B, int largeur, int hauteur, int[] cx, int[] cy, int n, int dMax,
                      double[][] u, double[][] v, double[][] r) {
        int demi = n.intdiv(2)
        IntStream.range(0, cy.length).parallel().forEach({ int j ->
            for (int i = 0; i < cx.length; i++) {
                double[] res = deplacement(A, B, largeur, hauteur, cx[i] - demi, cy[j] - demi, n, dMax)
                u[j][i] = res != null ? res[0] : Double.NaN
                v[j][i] = res != null ? res[1] : Double.NaN
                r[j][i] = res != null ? res[2] : 0
            }
        } as IntConsumer)
    }
}

// ============================================================================
//  AUTRES FONCTIONS
// ============================================================================

/** Pixels de l'image numéro t de la séquence, en 32 bits (nombres à virgule). */
float[] pixelsImage(ImagePlus imp, int canal, int t, boolean tempsEnFrames) {
    int index = tempsEnFrames ? imp.getStackIndex(canal, 1, t) : imp.getStackIndex(canal, t, 1)
    return (float[]) imp.getStack().getProcessor(index).convertToFloatProcessor().getPixels()
}

/** Médiane d'une liste de nombres (valeur du milieu une fois triés). */
double mediane(List<Double> valeurs) {
    List<Double> triees = valeurs.sort(false)   // copie triée (la liste d'origine n'est pas modifiée)
    int m = triees.size().intdiv(2)
    return triees.size() % 2 == 1 ? triees[m] : (triees[m - 1] + triees[m]) / 2
}

/**
 * Nettoie le champ (u, v) : rejette les vecteurs peu fiables, remplace les vecteurs aberrants.
 * Renvoie le "flag" de chaque vecteur : 0 = mesuré, 1 = remplacé, 2 = rejeté.
 */
int[][] nettoyer(double[][] u, double[][] v, double[][] r, double correlationMin, double seuil) {
    int ny = u.length, nx = u[0].length
    int[][] flag = new int[ny][nx]

    // a) Corrélation trop faible (ou aucun pic trouvé) -> vecteur rejeté.
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            if (Double.isNaN(u[j][i]) || r[j][i] < correlationMin) {
                u[j][i] = Double.NaN; v[j][i] = Double.NaN; flag[j][i] = 2
            }
        }
    }

    // b) Test de la médiane normalisée. On lit les valeurs dans une COPIE du champ,
    //    pour que les remplacements déjà faits ne faussent pas le test des vecteurs suivants.
    double[][] u0 = u.collect { it.clone() } as double[][]
    double[][] v0 = v.collect { it.clone() } as double[][]
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            if (flag[j][i] == 2) continue

            // Vecteurs valides parmi les 8 voisins (case de 3 x 3 autour du vecteur).
            List<Double> voisinsU = [], voisinsV = []
            for (int dj = -1; dj <= 1; dj++) {
                for (int di = -1; di <= 1; di++) {
                    int jj = j + dj, ii = i + di
                    if (di == 0 && dj == 0) continue                        // le vecteur lui-même
                    if (jj < 0 || ii < 0 || jj >= ny || ii >= nx) continue  // hors de la grille
                    if (flag[jj][ii] == 2) continue                         // voisin rejeté
                    voisinsU << u0[jj][ii]
                    voisinsV << v0[jj][ii]
                }
            }
            if (voisinsU.size() < 3) continue   // trop peu de voisins pour juger

            // Écart du vecteur à la médiane de ses voisins, divisé par l'écart "habituel"
            // des voisins à cette médiane (+ 0.1 px pour ne jamais diviser par ~0).
            double mu = mediane(voisinsU), mv = mediane(voisinsV)
            double ecartU = mediane(voisinsU.collect { Math.abs(it - mu) }) + 0.1
            double ecartV = mediane(voisinsV.collect { Math.abs(it - mv) }) + 0.1
            if (Math.abs(u0[j][i] - mu) / ecartU > seuil || Math.abs(v0[j][i] - mv) / ecartV > seuil) {
                u[j][i] = mu; v[j][i] = mv; flag[j][i] = 1
            }
        }
    }
    return flag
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
if (nbImages < 2) { IJ.error("Champ de vitesse", "Il faut une séquence d'au moins 2 images."); return }

// Zone analysée : le rectangle tracé sur l'image, ou toute l'image s'il n'y en a pas.
int x0 = 0, y0 = 0, largeur = imp.getWidth(), hauteur = imp.getHeight()
Roi selection = imp.getRoi()
if (selection != null && selection.isArea()) {
    def cadre = selection.getBounds()
    x0 = cadre.x; y0 = cadre.y; largeur = cadre.width; hauteur = cadre.height
}

// Grille des fenêtres : autant de fenêtres que possible dans la zone, espacées de "pas",
// et centrées (même marge à gauche et à droite, en haut et en bas).
int nbX = (largeur - tailleFenetre).intdiv(pas) + 1
int nbY = (hauteur - tailleFenetre).intdiv(pas) + 1
if (largeur < tailleFenetre || hauteur < tailleFenetre) { IJ.error("Champ de vitesse", "Zone plus petite qu'une fenêtre."); return }
int margeX = (largeur - tailleFenetre - (nbX - 1) * pas).intdiv(2)
int margeY = (hauteur - tailleFenetre - (nbY - 1) * pas).intdiv(2)
int[] cx = (0..<nbX).collect { x0 + margeX + tailleFenetre.intdiv(2) + it * pas } as int[]   // centres en x
int[] cy = (0..<nbY).collect { y0 + margeY + tailleFenetre.intdiv(2) + it * pas } as int[]   // centres en y

// Conversion : déplacement en pixels entre 2 images  ->  vitesse en µm/h.
double facteur = taillePixel / (intervalle / 60.0)

// Profil à travers la piste : piste verticale -> on regroupe par COLONNE de fenêtres,
// piste horizontale -> par LIGNE. On cumule les sommes de vx, vx², vy, vy² et le nombre de vecteurs.
boolean pisteVerticale = directionPiste == "Verticale"
int nbPositions = pisteVerticale ? nbX : nbY
double[] sVx = new double[nbPositions], sVx2 = new double[nbPositions]
double[] sVy = new double[nbPositions], sVy2 = new double[nbPositions]
int[] nProfil = new int[nbPositions]

ResultsTable champ = new ResultsTable()     // un vecteur par ligne
ResultsTable resume = new ResultsTable()    // une paire d'images par ligne

// Dessins : on garde ceux déjà présents (ex : traits d'orientation), on efface les anciennes flèches.
Overlay dessins = imp.getOverlay() ?: new Overlay()
dessins.remove("PIV")
int MAX_FLECHES = 200000   // au-delà, Fiji devient très lent : on arrête de dessiner (les CSV restent complets)

// ============================================================================
//  ÉTAPE 2 : PIV SUR CHAQUE PAIRE D'IMAGES (t, t+1)
// ============================================================================

long debut = System.currentTimeMillis()
for (int t = 1; t < nbImages; t++) {
    IJ.showStatus("PIV : images " + t + " -> " + (t + 1) + " / " + nbImages)
    IJ.showProgress(t, nbImages - 1)

    // a) Déplacement de chaque fenêtre entre l'image t et l'image t+1 (en pixels).
    double[][] u = new double[nbY][nbX], v = new double[nbY][nbX], r = new double[nbY][nbX]
    Correlation.champ(pixelsImage(imp, canal, t, tempsEnFrames), pixelsImage(imp, canal, t + 1, tempsEnFrames),
                      imp.getWidth(), imp.getHeight(), cx, cy, tailleFenetre, dMax, u, v, r)

    // b) Nettoyage des vecteurs faux.
    int[][] flag = nettoyer(u, v, r, correlationMin, seuilMediane)

    // c) Conversion en vitesses, tableaux, profil et flèches.
    double tHeures = (t - 1) * intervalle / 60.0
    double sommeVx = 0, sommeVy = 0, sommeNorme = 0, sommeV2 = 0
    int nMesures = 0, nRemplaces = 0, nRejetes = 0
    for (int j = 0; j < nbY; j++) {
        for (int i = 0; i < nbX; i++) {
            double vx = u[j][i] * facteur
            double vy = -v[j][i] * facteur     // "−" : dans l'image y va vers le bas, on veut vy > 0 vers le haut

            champ.incrementCounter()
            champ.addValue("image_t", t)
            champ.addValue("t_h", tHeures)
            champ.addValue("x_px", cx[i])
            champ.addValue("y_px", cy[j])
            champ.addValue("x_um", cx[i] * taillePixel)
            champ.addValue("y_um", cy[j] * taillePixel)
            champ.addValue("vx_um_h", vx)
            champ.addValue("vy_um_h", vy)
            champ.addValue("correlation", r[j][i])
            champ.addValue("flag", flag[j][i])

            if (flag[j][i] == 2) { nRejetes++; continue }
            if (flag[j][i] == 1) nRemplaces++ else nMesures++
            sommeVx += vx; sommeVy += vy
            sommeNorme += Math.hypot(vx, vy)
            sommeV2 += vx * vx + vy * vy

            int p = pisteVerticale ? i : j
            sVx[p] += vx; sVx2[p] += vx * vx
            sVy[p] += vy; sVy2[p] += vy * vy
            nProfil[p]++

            // Flèche du centre de la fenêtre vers sa nouvelle position (déplacement x échelle).
            if (dessins.size() < MAX_FLECHES) {
                Arrow fleche = new Arrow(cx[i], cy[j], cx[i] + u[j][i] * echelle, cy[j] + v[j][i] * echelle)
                fleche.setStrokeColor(Color.YELLOW)
                fleche.setStrokeWidth(1.2)
                fleche.setHeadSize(3)
                fleche.setName("PIV")
                placerSurImage(fleche, imp, canal, t, tempsEnFrames)
                dessins.add(fleche)
            }
        }
    }

    // d) Bilan de la paire d'images.
    int nValides = nMesures + nRemplaces
    resume.incrementCounter()
    resume.addValue("image_t", t)
    resume.addValue("t_h", tHeures)
    resume.addValue("n_mesures", nMesures)
    resume.addValue("n_remplaces", nRemplaces)
    resume.addValue("n_rejetes", nRejetes)
    resume.addValue("vx_moyen_um_h", sommeVx / nValides)
    resume.addValue("vy_moyen_um_h", sommeVy / nValides)
    resume.addValue("vitesse_moyenne_um_h", sommeNorme / nValides)     // moyenne de |v|
    resume.addValue("v_rms_um_h", Math.sqrt(sommeV2 / nValides))       // racine de la moyenne de |v|²
}
IJ.showProgress(1.0)
double duree = (System.currentTimeMillis() - debut) / 1000.0

// ============================================================================
//  ÉTAPE 3 : PROFILS DE VITESSE À TRAVERS LA PISTE (moyennés le long de la piste et dans le temps)
// ============================================================================

ResultsTable profil = new ResultsTable()
double centrePiste = pisteVerticale ? x0 + largeur / 2.0 : y0 + hauteur / 2.0
double largeurPiste = pisteVerticale ? largeur : hauteur
for (int p = 0; p < nbPositions; p++) {
    int n = nProfil[p]
    if (n == 0) continue
    // Position de la colonne (ou ligne) de fenêtres par rapport au MILIEU de la piste, en µm.
    double position = ((pisteVerticale ? cx[p] : cy[p]) - centrePiste) * taillePixel
    double mx = sVx[p] / n, my = sVy[p] / n
    // Écart-type à partir des sommes : √( moyenne des carrés − carré de la moyenne ).
    double ecartX = Math.sqrt(Math.max(0, sVx2[p] / n - mx * mx))
    double ecartY = Math.sqrt(Math.max(0, sVy2[p] / n - my * my))

    profil.incrementCounter()
    profil.addValue("position_um", position)
    profil.addValue("position_sur_largeur", position / (largeurPiste * taillePixel))   // de -0.5 à +0.5
    profil.addValue("vx_moyen_um_h", mx)
    profil.addValue("vx_ecart_type", ecartX)
    profil.addValue("vy_moyen_um_h", my)
    profil.addValue("vy_ecart_type", ecartY)
    profil.addValue("n", n)
}

// ============================================================================
//  ÉTAPE 4 : ENREGISTREMENT ET AFFICHAGE
// ============================================================================

// Dossier de sortie "<image>_analyse", à côté du fichier de l'image (ou dans le dossier personnel).
String nom = imp.getShortTitle()
String dossierImage = imp.getOriginalFileInfo()?.directory ?: System.getProperty("user.home")
File dossier = new File(dossierImage, nom + "_analyse")
dossier.mkdirs()

[champ, resume, profil].each { it.showRowNumbers(false) }
champ.save(new File(dossier, nom + "_PIV_champ.csv").getPath())
resume.save(new File(dossier, nom + "_PIV_resume.csv").getPath())
profil.save(new File(dossier, nom + "_PIV_profil.csv").getPath())

Plot graphique = new Plot("Profils de vitesse - " + nom, "Position à travers la piste (µm)", "Vitesse (µm/h)")
graphique.setLineWidth(2)
graphique.setColor(Color.RED)
graphique.add("line", profil.getColumn("position_um"), profil.getColumn("vx_moyen_um_h"))
graphique.setColor(Color.BLUE)
graphique.add("line", profil.getColumn("position_um"), profil.getColumn("vy_moyen_um_h"))
graphique.setColor(Color.BLACK)
graphique.addLegend("vx (vers la droite)\nvy (vers le haut)")
graphique.setLimitsToFit(false)   // axes ajustés aux DEUX courbes (sinon Fiji ne s'ajuste qu'à la première)
IJ.saveAs(graphique.getImagePlus(), "PNG", new File(dossier, nom + "_PIV_profil.png").getPath())

imp.setOverlay(dessins)
resume.show("PIV - résumé par paire d'images")
graphique.show()

IJ.log("[PIV] " + (nbImages - 1) + " paire(s) d'images, grille de " + nbX + " x " + nbY + " fenêtres de " +
       tailleFenetre + " px, calculées en " + IJ.d2s(duree, 1) + " s.")
IJ.log("[PIV] Vitesses en µm/h ; vx > 0 vers la droite, vy > 0 vers le haut. Flèches jaunes = déplacement x " + echelle + ".")
IJ.log("[PIV] Résultats dans : " + dossier.getPath())
