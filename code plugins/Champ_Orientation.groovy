#@ ImagePlus imp
#@ String (visibility=MESSAGE, value="<html><b>Champ d'orientation (tenseur de structure, convention OrientationJ)</b><br>Angle en degrés, sens trigonométrique depuis l'axe x : 90° = cellule verticale.<br>Astuce : trace un rectangle sur la piste avant de lancer, pour restreindre l'analyse et calculer le profil à travers la largeur.</html>", required=false) msg
#@ Integer (label="Canal", value=1, min=1) channel
#@ Double (label="σ du gradient (px)", value=1.0, min=0.0, stepSize=0.5) sigmaGrad
#@ Double (label="Fenêtre locale σw (px), ~ demi-largeur d'une cellule", value=8.0, min=1.0, stepSize=1.0) sigmaWin
#@ Integer (label="Pas de la grille des directeurs (px)", value=16, min=2) gridStep
#@ Double (label="Cohérence minimale (0-1)", value=0.10, min=0.0, max=1.0, stepSize=0.05) minCoh
#@ Double (label="Énergie minimale (fraction du 99e percentile)", value=0.05, min=0.0, max=1.0, stepSize=0.01) minEnergy
#@ Integer (label="Première image", value=1, min=1) tStart
#@ Integer (label="Dernière image (0 = jusqu'à la fin)", value=0, min=0) tEnd
#@ Integer (label="Pas temporel (1 = toutes les images)", value=1, min=1) tStep
#@ String (label="Direction de la piste (pour le profil)", choices={"Verticale", "Horizontale"}, style="radioButtonHorizontal") stripeDir
#@ Boolean (label="Dessiner les directeurs sur l'image", value=true) drawOverlay
#@ Boolean (label="Longueur des traits proportionnelle à la cohérence", value=false) scaleByCoh
#@ Boolean (label="Carte couleur (teinte = angle, saturation = cohérence)", value=true) makeSurvey
#@ Boolean (label="Afficher tableaux et graphiques", value=true) showPlots
#@ File (label="Dossier de sortie (vide = à côté de l'image)", style="directory", required=false) outDir

/*
 * Projet CellCancer (ESME x Institut Curie) - champ d'orientation cellulaire.
 *
 * Méthode : tenseur de structure local (Bigün & Granlund 1987), identique à OrientationJ :
 *   - lissage gaussien σ_gradient puis gradient (différences centrées) -> fx, fy
 *   - J = < [fx², fx·fy ; fx·fy, fy²] >  moyenné par une gaussienne σw
 *   - θ = ½ atan2(2 Jxy, Jyy − Jxx)   (direction des structures, pas du gradient)
 *   - cohérence C = sqrt((Jyy−Jxx)² + 4 Jxy²) / (Jxx + Jyy),  énergie E = Jxx + Jyy
 * θ est donné dans [0°, 180°), sens trigonométrique à l'écran (y vers le haut) : 0° = horizontal, 90° = vertical.
 *
 * Sorties (dossier <image>_analyse) :
 *   <image>_orientation_champ.csv    : un directeur par point de grille et par image
 *   <image>_orientation_resume.csv   : par image, paramètre d'ordre nématique S et directeur moyen
 *   <image>_orientation_profil.csv   : profil de l'angle à travers la piste (moyenné le long de la piste et dans le temps)
 *   <image>_orientation_carte.tif    : carte couleur (option)
 */

import ij.IJ
import ij.ImagePlus
import ij.ImageStack
import ij.io.FileSaver
import ij.gui.Line
import ij.gui.Overlay
import ij.gui.Plot
import ij.gui.Roi
import ij.measure.Calibration
import ij.measure.ResultsTable
import ij.plugin.filter.GaussianBlur
import ij.process.ColorProcessor
import ij.process.FloatProcessor
import groovy.transform.CompileStatic
import java.awt.Color
import java.awt.GraphicsEnvironment
import java.awt.Rectangle

@CompileStatic
class OrientCore {

    /** Renvoie {theta (deg, [0,180)), cohérence, énergie} pour chaque pixel. */
    static float[][] structureTensor(FloatProcessor src, double sg, double sw) {
        int w = src.getWidth()
        int h = src.getHeight()
        FloatProcessor fp = (FloatProcessor) src.duplicate()
        GaussianBlur gb = new GaussianBlur()
        if (sg > 0) gb.blurGaussian(fp, sg, sg, 0.002d)
        float[] p = (float[]) fp.getPixels()
        float[] jxx = new float[w * h]
        float[] jyy = new float[w * h]
        float[] jxy = new float[w * h]
        for (int y = 0; y < h; y++) {
            int ym = y > 0 ? y - 1 : 0
            int yp = y < h - 1 ? y + 1 : h - 1
            double dyn = (double) (yp - ym)
            for (int x = 0; x < w; x++) {
                int xm = x > 0 ? x - 1 : 0
                int xp = x < w - 1 ? x + 1 : w - 1
                double fx = ((double) p[y * w + xp] - (double) p[y * w + xm]) / (double) (xp - xm)
                double fy = ((double) p[yp * w + x] - (double) p[ym * w + x]) / dyn
                int i = y * w + x
                jxx[i] = (float) (fx * fx)
                jyy[i] = (float) (fy * fy)
                jxy[i] = (float) (fx * fy)
            }
        }
        FloatProcessor pxx = new FloatProcessor(w, h, jxx)
        FloatProcessor pyy = new FloatProcessor(w, h, jyy)
        FloatProcessor pxy = new FloatProcessor(w, h, jxy)
        gb.blurGaussian(pxx, sw, sw, 0.002d)
        gb.blurGaussian(pyy, sw, sw, 0.002d)
        gb.blurGaussian(pxy, sw, sw, 0.002d)
        float[] th = new float[w * h]
        float[] co = new float[w * h]
        float[] en = new float[w * h]
        for (int i = 0; i < w * h; i++) {
            double a = jxx[i]
            double b = jyy[i]
            double c = jxy[i]
            double deg = Math.toDegrees(0.5d * Math.atan2(2d * c, b - a))
            if (deg < 0) deg += 180d
            if (deg >= 180d) deg -= 180d
            double e = a + b
            th[i] = (float) deg
            co[i] = e > 1e-12d ? (float) (Math.sqrt((b - a) * (b - a) + 4d * c * c) / e) : 0f
            en[i] = (float) e
        }
        float[][] out = new float[3][]
        out[0] = th
        out[1] = co
        out[2] = en
        return out
    }

    static double percentile(double[] v, int n, double q) {
        if (n == 0) return 0d
        double[] s = Arrays.copyOf(v, n)
        Arrays.sort(s)
        int k = (int) Math.min(n - 1, Math.max(0, Math.round(q * (n - 1))))
        return s[k]
    }

    /** Carte HSB : teinte = angle, saturation = cohérence, luminosité = image d'origine. */
    static ColorProcessor survey(FloatProcessor src, float[] th, float[] co) {
        int w = src.getWidth()
        int h = src.getHeight()
        float[] p = (float[]) src.getPixels()
        double[] sample = new double[Math.min(p.length, 200000)]
        int stride = Math.max(1, (int) (p.length / sample.length))
        int ns = 0
        for (int i = 0; i < p.length && ns < sample.length; i += stride) sample[ns++] = p[i]
        double lo = percentile(sample, ns, 0.005d)
        double hi = percentile(sample, ns, 0.995d)
        if (hi <= lo) hi = lo + 1d
        int[] rgb = new int[w * h]
        for (int i = 0; i < w * h; i++) {
            double b = (p[i] - lo) / (hi - lo)
            b = b < 0 ? 0d : (b > 1 ? 1d : b)
            double s = co[i] > 1f ? 1d : (double) co[i]
            rgb[i] = Color.HSBtoRGB((float) (th[i] / 180d), (float) s, (float) b)
        }
        return new ColorProcessor(w, h, rgb)
    }
}

// ---------------------------------------------------------------- utilitaires

double umPerUnit(String unit) {
    if (unit == null) return Double.NaN
    String u = unit.toLowerCase().trim()
    if (u in ["µm", "um", "micron", "microns", "micrometer", "micrometers", "micromètre", "micromètres", "μm"]) return 1d
    if (u in ["nm", "nanometer", "nanometers"]) return 1e-3d
    if (u in ["mm", "millimeter", "millimeters"]) return 1e3d
    return Double.NaN
}

String fmt(double v, int d = 4) {
    if (Double.isNaN(v) || Double.isInfinite(v)) return "NaN"
    return String.format(Locale.ROOT, "%." + d + "f", v)
}

// ---------------------------------------------------------------- vérifications

if (imp == null) { IJ.error("Champ d'orientation", "Ouvre d'abord une image ou une séquence."); return }
if (channel > imp.getNChannels()) { IJ.error("Champ d'orientation", "L'image n'a que " + imp.getNChannels() + " canal(aux)."); return }

int W = imp.getWidth()
int H = imp.getHeight()
Calibration cal = imp.getCalibration()
double pxUm = cal.pixelWidth * umPerUnit(cal.getUnit())
String posUnit = "um"
if (Double.isNaN(pxUm) || pxUm <= 0) {
    pxUm = 1d
    posUnit = "px"
    IJ.log("[Orientation] Image non calibrée en µm : positions données en pixels (Image > Properties pour calibrer).")
}

boolean timeIsFrames = imp.getNFrames() > 1
int nT = timeIsFrames ? imp.getNFrames() : imp.getNSlices()
int zFixed = timeIsFrames ? imp.getZ() : 1
int t1 = Math.max(1, Math.min(tStart, nT))
int t2 = (tEnd <= 0 || tEnd > nT) ? nT : Math.max(t1, tEnd)
List<Integer> frames = []
for (int t = t1; t <= t2; t += tStep) frames << t

Roi roi = imp.getRoi()
boolean useRoi = roi != null && roi.isArea()
Rectangle r = useRoi ? roi.getBounds() : new Rectangle(0, 0, W, H)
int rX = r.@x, rY = r.@y, rW = r.@width, rH = r.@height

// points de grille
List<int[]> pts = []
int half = (int) (gridStep / 2)
for (int y = rY + half; y < rY + rH; y += gridStep) {
    for (int x = rX + half; x < rX + rW; x += gridStep) {
        if (x >= W || y >= H) continue
        if (useRoi && !roi.contains(x, y)) continue
        pts << ([x, y] as int[])
    }
}
if (pts.isEmpty()) { IJ.error("Champ d'orientation", "Aucun point de grille dans la zone : réduis le pas de grille."); return }

// dossier de sortie
String base = imp.getTitle().replaceAll(/\.[A-Za-z0-9]{2,4}$/, "").replaceAll(/[\\\/:*?"<>|]/, "_")
File dir = outDir
if (dir == null || dir.getPath().trim().isEmpty()) {
    def fi = imp.getOriginalFileInfo()
    String d = (fi != null && fi.directory != null && !fi.directory.isEmpty()) ? fi.directory : System.getProperty("user.home")
    dir = new File(d)
}
dir = new File(dir, base + "_analyse")
dir.mkdirs()

boolean vertical = stripeDir.startsWith("Vert")
// coordonnée transverse : x pour une piste verticale, y pour une piste horizontale
double tCenter = vertical ? (rX + rW / 2.0d) : (rY + rH / 2.0d)
double Lpx = vertical ? rW : rH
int nBins = (int) Math.ceil(Lpx / (double) gridStep)
double[] bC = new double[nBins], bS = new double[nBins], bCoh = new double[nBins]
int[] bN = new int[nBins]

boolean headless = GraphicsEnvironment.isHeadless()
boolean doSurvey = makeSurvey && ((long) W * H * frames.size() <= 400_000_000L)
if (makeSurvey && !doSurvey) IJ.log("[Orientation] Carte couleur ignorée (séquence trop grande) : réduis la plage d'images ou augmente le pas temporel.")
ImageStack surveyStack = doSurvey ? new ImageStack(W, H) : null

Overlay ov = imp.getOverlay()
if (ov == null) ov = new Overlay()
ov.remove("CC_orientation")
// affichage allégé : au plus ~2500 directeurs par image et 300 000 au total (les CSV contiennent tous les points)
int drawEvery = Math.max(1, (int) Math.ceil(Math.sqrt(pts.size() / 2500.0d)))
long maxLines = 300000L
long drawn = 0

File fField = new File(dir, base + "_orientation_champ.csv")
BufferedWriter wf = fField.newWriter("UTF-8")
wf.write("frame,x_px,y_px,x_" + posUnit + ",y_" + posUnit + ",theta_deg,coherence,energie,valide\n")

ResultsTable rt = new ResultsTable()
List<String> summaryLines = []
double gC = 0, gS = 0
int gN = 0

ImageStack stack = imp.getStack()
int k = 0
for (int t : frames) {
    IJ.showStatus("Orientation : image " + t + " / " + t2)
    IJ.showProgress(k++, frames.size())
    int idx = timeIsFrames ? imp.getStackIndex(channel, zFixed, t) : imp.getStackIndex(channel, t, 1)
    FloatProcessor fp = stack.getProcessor(idx).convertToFloatProcessor()
    float[][] res = OrientCore.structureTensor(fp, sigmaGrad, sigmaWin)
    float[] th = res[0], co = res[1], en = res[2]

    double[] eg = new double[pts.size()]
    for (int i = 0; i < pts.size(); i++) { int[] q = pts[i]; eg[i] = en[q[1] * W + q[0]] }
    double p99 = OrientCore.percentile(eg, eg.length, 0.99d)
    double eMin = minEnergy * p99

    double sc = 0, ss = 0, sco = 0
    int nv = 0
    for (int i = 0; i < pts.size(); i++) {
        int[] q = pts[i]
        int pi = q[1] * W + q[0]
        double theta = th[pi]
        double c = co[pi]
        double e = en[pi]
        boolean ok = c >= minCoh && e >= eMin && e > 0
        wf.write(t + "," + q[0] + "," + q[1] + "," + fmt(q[0] * pxUm, 3) + "," + fmt(q[1] * pxUm, 3) + "," +
                 fmt(theta, 3) + "," + fmt(c, 4) + "," + fmt(e, 4) + "," + (ok ? 1 : 0) + "\n")
        if (!ok) continue
        double a2 = Math.toRadians(2 * theta)
        sc += Math.cos(a2); ss += Math.sin(a2); sco += c; nv++
        int bin = (int) Math.floor(((vertical ? q[0] : q[1]) - (vertical ? rX : rY)) / (double) gridStep)
        if (bin >= 0 && bin < nBins) { bC[bin] += Math.cos(a2); bS[bin] += Math.sin(a2); bCoh[bin] += c; bN[bin]++ }
        if (drawOverlay && drawn < maxLines && (int) ((q[0] - rX) / gridStep) % drawEvery == 0 && (int) ((q[1] - rY) / gridStep) % drawEvery == 0) {
            drawn++
            double len = 0.85d * gridStep * (scaleByCoh ? Math.min(1d, c) : 1d)
            double dx = Math.cos(Math.toRadians(theta)) * len / 2d
            double dy = -Math.sin(Math.toRadians(theta)) * len / 2d   // y image vers le bas
            Line ln = new Line(q[0] - dx, q[1] - dy, q[0] + dx, q[1] + dy)
            ln.setStrokeColor(Color.getHSBColor((float) (theta / 180d), 1f, 1f))
            ln.setStrokeWidth(1.5d)
            ln.setName("CC_orientation")
            if (imp.isHyperStack()) ln.setPosition(channel, timeIsFrames ? zFixed : t, timeIsFrames ? t : 1)
            else if (imp.getStackSize() > 1) ln.setPosition(idx)
            ov.add(ln)
        }
    }
    gC += sc; gS += ss; gN += nv
    double S = nv > 0 ? Math.hypot(sc, ss) / nv : Double.NaN
    double mean = nv > 0 ? Math.toDegrees(0.5d * Math.atan2(ss, sc)) : Double.NaN
    if (mean < 0) mean += 180d
    double t_h = cal.frameInterval > 0 ? (t - 1) * cal.frameInterval : Double.NaN
    summaryLines << (t + "," + fmt(t_h, 4) + "," + nv + "," + pts.size() + "," + fmt(S, 4) + "," + fmt(mean, 3) + "," + fmt(nv > 0 ? sco / nv : Double.NaN, 4))
    rt.incrementCounter()
    rt.addValue("Image", t)
    rt.addValue("Points valides", nv)
    rt.addValue("S (ordre nématique)", S)
    rt.addValue("Directeur moyen (deg)", mean)
    rt.addValue("Cohérence moyenne", nv > 0 ? sco / nv : Double.NaN)

    if (doSurvey) surveyStack.addSlice("t=" + t, OrientCore.survey(fp, th, co))
}
wf.close()
IJ.showProgress(1.0d)

// résumé par image
File fSum = new File(dir, base + "_orientation_resume.csv")
fSum.withWriter("UTF-8") { w ->
    w.write("frame,t_" + (cal.getTimeUnit() ?: "unit") + ",n_valides,n_points,S_ordre_nematique,directeur_moyen_deg,coherence_moyenne\n")
    summaryLines.each { w.write(it + "\n") }
}

// profil à travers la piste
double offsetAngle = vertical ? 0d : -90d   // piste horizontale : angles ramenés dans [-90, 90)
double[] px_ = new double[nBins], ang = new double[nBins], sd = new double[nBins], Sb = new double[nBins]
List<Double> plotX = [], plotY = [], plotE = []
File fProf = new File(dir, base + "_orientation_profil.csv")
fProf.withWriter("UTF-8") { w ->
    w.write("position_" + posUnit + ",position_sur_L,angle_moyen_deg,ecart_type_deg,S_local,coherence_moyenne,n\n")
    for (int b = 0; b < nBins; b++) {
        double centerPx = (vertical ? rX : rY) + (b + 0.5d) * gridStep
        double pos = (centerPx - tCenter) * pxUm
        double xl = (centerPx - tCenter) / Lpx
        if (bN[b] == 0) { w.write(fmt(pos, 3) + "," + fmt(xl, 4) + ",NaN,NaN,NaN,NaN,0\n"); continue }
        double R = Math.hypot(bC[b], bS[b]) / bN[b]
        double m = Math.toDegrees(0.5d * Math.atan2(bS[b], bC[b]))
        if (vertical) { if (m < 0) m += 180d } else { if (m >= 90d) m -= 180d }
        double s = R > 0 ? Math.toDegrees(0.5d * Math.sqrt(Math.max(0d, -2d * Math.log(R)))) : Double.NaN
        w.write(fmt(pos, 3) + "," + fmt(xl, 4) + "," + fmt(m, 3) + "," + fmt(s, 3) + "," + fmt(R, 4) + "," + fmt(bCoh[b] / bN[b], 4) + "," + bN[b] + "\n")
        plotX << pos; plotY << m; plotE << s
    }
}

double Sg = gN > 0 ? Math.hypot(gC, gS) / gN : Double.NaN
double mg = gN > 0 ? Math.toDegrees(0.5d * Math.atan2(gS, gC)) : Double.NaN
if (mg < 0) mg += 180d

Plot plot = null
if (!plotX.isEmpty()) {
    plot = new Plot("Profil d'orientation - " + base, "Position à travers la piste (" + posUnit + ")", "Angle (deg)")
    plot.setColor(Color.BLUE)
    plot.addPoints(plotX as double[], plotY as double[], plotE as double[], Plot.CONNECTED_CIRCLES)
    plot.setColor(Color.GRAY)
    plot.addText("S global = " + fmt(Sg, 3) + " ; directeur moyen = " + fmt(mg, 1) + " deg", 0.02d, 0.08d)
    try { new FileSaver(plot.getImagePlus()).saveAsPng(new File(dir, base + "_orientation_profil.png").getPath()) } catch (Throwable ex) { IJ.log("[Orientation] PNG du profil non enregistré : " + ex) }
}

if (doSurvey && surveyStack.getSize() > 0) {
    ImagePlus sv = new ImagePlus(base + "_orientation_carte", surveyStack)
    sv.setCalibration(cal.copy())
    IJ.saveAsTiff(sv, new File(dir, base + "_orientation_carte.tif").getPath())
    if (showPlots && !headless) sv.show()
}

if (drawOverlay) { imp.setOverlay(ov); imp.updateAndDraw() }
if (showPlots && !headless) {
    rt.show("Orientation - résumé par image")
    if (plot != null) plot.show()
}

IJ.log("[Orientation] " + frames.size() + " image(s), " + pts.size() + " points de grille par image.")
IJ.log("[Orientation] S global = " + fmt(Sg, 3) + " ; directeur moyen = " + fmt(mg, 2) + " deg ; " + gN + " directeurs valides.")
IJ.log("[Orientation] Résultats : " + dir.getPath())
