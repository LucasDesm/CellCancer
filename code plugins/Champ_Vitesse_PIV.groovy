#@ ImagePlus imp
#@ String (visibility=MESSAGE, value="<html><b>Champ de vitesse (PIV : corrélation croisée FFT, 2 passes, test de la médiane normalisée)</b><br>Convention : vx &gt; 0 vers la droite, vy &gt; 0 vers le HAUT de l'image (même repère que les angles).<br>Astuce : trace un rectangle sur la piste avant de lancer, pour restreindre l'analyse et obtenir les profils vx, vy.</html>", required=false) msg
#@ Integer (label="Canal", value=1, min=1) channel
#@ String (label="Taille de fenêtre (px)", choices={"32", "16", "64", "128"}) winStr
#@ String (label="Recouvrement des fenêtres", choices={"0.5", "0.75", "0"}) overlapStr
#@ Integer (label="Écart entre images comparées (dt, en images)", value=1, min=1) dtFrames
#@ Integer (label="Première image", value=1, min=1) tStart
#@ Integer (label="Dernière image (0 = jusqu'à la fin)", value=0, min=0) tEnd
#@ Double (label="Taille de pixel en µm (0 = calibration de l'image)", value=0.0, min=0.0) pixelSizeIn
#@ Double (label="Intervalle entre images en min (0 = calibration de l'image)", value=0.0, min=0.0) intervalIn
#@ Double (label="Corrélation minimale (0-1)", value=0.2, min=0.0, max=1.0, stepSize=0.05) minCorr
#@ Double (label="Seuil du test de la médiane", value=2.0, min=0.5, stepSize=0.5) medThr
#@ Boolean (label="Deuxième passe avec décalage de fenêtre", value=true) twoPass
#@ String (label="Direction de la piste (pour les profils)", choices={"Verticale", "Horizontale"}, style="radioButtonHorizontal") stripeDir
#@ Boolean (label="Dessiner les flèches sur l'image", value=true) drawOverlay
#@ Double (label="Échelle des flèches (0 = automatique)", value=0.0, min=0.0) arrowScale
#@ Boolean (label="Afficher tableaux et graphiques", value=true) showPlots
#@ File (label="Dossier de sortie (vide = à côté de l'image)", style="directory", required=false) outDir

/*
 * Projet CellCancer (ESME x Institut Curie) - champ de vitesse cellulaire par PIV.
 *
 * Méthode (proche de MatPIV, utilisé dans Duclos et al., Nat. Phys. 2018) :
 *   - fenêtres carrées n x n (32 px par défaut), recouvrement 0.5
 *   - fenêtre d'interrogation n x n (image t) corrélée par FFT dans une zone de recherche 2n x 2n (image t+dt) :
 *     recouvrement complet, donc pas de biais vers zéro ; pic normalisé = coefficient de corrélation de Pearson
 *   - position sous-pixel du pic par ajustement gaussien 3 points
 *   - 2e passe : la fenêtre de l'image t+dt est décalée du déplacement entier de la 1re passe (réduit le biais)
 *   - validation : corrélation minimale + test de la médiane normalisée (Westerweel & Scarano 2005, ε = 0.1 px),
 *     les vecteurs aberrants sont remplacés par la médiane de leurs voisins (flag = 1)
 *
 * Sorties (dossier <image>_analyse) :
 *   <image>_PIV_champ.csv        : un vecteur par fenêtre et par paire d'images
 *   <image>_PIV_resume.csv       : par paire, vitesses moyennes, vitesse quadratique moyenne
 *   <image>_PIV_profil.csv       : profils vx, vy à travers la piste (moyennés le long de la piste et dans le temps)
 *   <image>_PIV_champ_moyen.csv  : champ moyenné dans le temps, + cartes vx/vy (tif)
 */

import ij.IJ
import ij.ImagePlus
import ij.ImageStack
import ij.io.FileSaver
import ij.gui.Arrow
import ij.gui.Overlay
import ij.gui.Plot
import ij.gui.Roi
import ij.measure.Calibration
import ij.measure.ResultsTable
import ij.process.FloatProcessor
import groovy.transform.CompileStatic
import java.awt.Color
import java.awt.GraphicsEnvironment
import java.awt.Rectangle
import java.util.function.IntConsumer
import java.util.function.Supplier
import java.util.stream.IntStream

@CompileStatic
final class FFT2D {
    final int n
    final double[] cs
    final double[] sn
    final int[] rev
    final double[] tr
    final double[] ti

    FFT2D(int n) {
        this.n = n
        int logn = Integer.numberOfTrailingZeros(n)
        cs = new double[n >> 1]
        sn = new double[n >> 1]
        for (int k = 0; k < (n >> 1); k++) {
            cs[k] = Math.cos(2d * Math.PI * k / (double) n)
            sn[k] = Math.sin(2d * Math.PI * k / (double) n)
        }
        rev = new int[n]
        for (int i = 0; i < n; i++) rev[i] = Integer.reverse(i) >>> (32 - logn)
        tr = new double[n]
        ti = new double[n]
    }

    void fft1(double[] re, double[] im, boolean inv) {
        for (int i = 0; i < n; i++) {
            int j = rev[i]
            if (j > i) {
                double t = re[i]; re[i] = re[j]; re[j] = t
                t = im[i]; im[i] = im[j]; im[j] = t
            }
        }
        int st = n >> 1
        for (int size = 2; size <= n; size <<= 1) {
            int h = size >> 1
            for (int i = 0; i < n; i += size) {
                for (int k = 0; k < h; k++) {
                    double wr = cs[k * st]
                    double wi = inv ? sn[k * st] : -sn[k * st]
                    int a = i + k
                    int b = a + h
                    double xr = wr * re[b] - wi * im[b]
                    double xi = wr * im[b] + wi * re[b]
                    re[b] = re[a] - xr
                    im[b] = im[a] - xi
                    re[a] = re[a] + xr
                    im[a] = im[a] + xi
                }
            }
            st = st >> 1
        }
    }

    void fft2(double[] re, double[] im, boolean inv) {
        for (int y = 0; y < n; y++) {
            int o = y * n
            for (int x = 0; x < n; x++) { tr[x] = re[o + x]; ti[x] = im[o + x] }
            fft1(tr, ti, inv)
            for (int x = 0; x < n; x++) { re[o + x] = tr[x]; im[o + x] = ti[x] }
        }
        for (int x = 0; x < n; x++) {
            for (int y = 0; y < n; y++) { tr[y] = re[y * n + x]; ti[y] = im[y * n + x] }
            fft1(tr, ti, inv)
            for (int y = 0; y < n; y++) { re[y * n + x] = tr[y]; im[y * n + x] = ti[y] }
        }
        if (inv) {
            double s = 1d / ((double) n * n)
            for (int i = 0; i < n * n; i++) { re[i] *= s; im[i] *= s }
        }
    }
}

@CompileStatic
final class PivWorker {
    final int n      // fenêtre d'interrogation n x n (image t)
    final int m      // fenêtre de recherche 2n x 2n (image t+dt) : pas de perte de paires, pas de biais vers 0
    final FFT2D f
    final double[] ar, ai, br, bi

    PivWorker(int n) {
        this.n = n
        this.m = 2 * n
        f = new FFT2D(m)
        ar = new double[m * m]; ai = new double[m * m]
        br = new double[m * m]; bi = new double[m * m]
    }

    static int clamp(int v, int lo, int hi) { return v < lo ? lo : (v > hi ? hi : v) }

    static double sub(double lo, double c, double hi) {
        if (lo > 0 && c > 0 && hi > 0) {
            double l1 = Math.log(lo), l0 = Math.log(c), l2 = Math.log(hi)
            double den = 2d * l1 - 4d * l0 + 2d * l2
            if (Math.abs(den) > 1e-12d) return (l1 - l2) / den
        }
        double den = 2d * lo - 4d * c + 2d * hi
        return Math.abs(den) > 1e-12d ? (lo - hi) / den : 0d
    }

    /**
     * Déplacement de la fenêtre A (image t, coin ax,ay, taille n) dans la zone de recherche B
     * (image t+dt, centrée sur la fenêtre de coin bx,by, taille 2n). Renvoie {dx, dy, coefficient de corrélation} ou null.
     */
    double[] correlate(float[] pa, float[] pb, int W, int H, int ax, int ay, int bx, int by) {
        int nn = n * n, mm = m * m, h = n >> 1
        for (int i = 0; i < mm; i++) { ar[i] = 0d; ai[i] = 0d; bi[i] = 0d }
        double ma = 0d
        for (int y = 0; y < n; y++) {
            int ya = clamp(ay + y, 0, H - 1)
            for (int x = 0; x < n; x++) {
                double va = pa[ya * W + clamp(ax + x, 0, W - 1)]
                ar[(y + h) * m + x + h] = va
                ma += va
            }
        }
        ma /= nn
        double sa = 0d
        for (int y = h; y < h + n; y++) for (int x = h; x < h + n; x++) {
            int i = y * m + x
            ar[i] -= ma
            sa += ar[i] * ar[i]
        }
        double mb = 0d
        for (int y = 0; y < m; y++) {
            int yb = clamp(by - h + y, 0, H - 1)
            for (int x = 0; x < m; x++) {
                double vb = pb[yb * W + clamp(bx - h + x, 0, W - 1)]
                br[y * m + x] = vb
                mb += vb
            }
        }
        mb /= mm
        for (int i = 0; i < mm; i++) br[i] -= mb
        if (sa <= 1e-9d * nn) return null
        f.fft2(ar, ai, false)
        f.fft2(br, bi, false)
        for (int i = 0; i < mm; i++) {
            double xr = ar[i] * br[i] + ai[i] * bi[i]
            double xi = ar[i] * bi[i] - ai[i] * br[i]
            ar[i] = xr; ai[i] = xi
        }
        f.fft2(ar, ai, true)   // ar[s] = somme_x A(x) B(x + s), sans repliement pour |s| <= n/2
        int best = -1
        double bv = -Double.MAX_VALUE
        for (int sy = -h + 1; sy < h; sy++) {
            int row = ((sy + m) % m) * m
            for (int sx = -h + 1; sx < h; sx++) {
                double c = ar[row + (sx + m) % m]
                if (c > bv) { bv = c; best = row + (sx + m) % m }
            }
        }
        if (best < 0 || bv <= 0) return null
        int px = best % m
        int py = best.intdiv(m)
        int dx = px < m / 2 ? px : px - m
        int dy = py < m / 2 ? py : py - m
        if (Math.abs(dx) >= h - 1 || Math.abs(dy) >= h - 1) return null   // pic au bord de la zone de recherche
        double sx_ = sub(ar[py * m + (px - 1 + m) % m], bv, ar[py * m + (px + 1) % m])
        double sy_ = sub(ar[((py - 1 + m) % m) * m + px], bv, ar[((py + 1) % m) * m + px])
        // coefficient de corrélation de Pearson au pic entier
        double s1 = 0d, s2 = 0d
        for (int y = 0; y < n; y++) {
            int yb = clamp(by + dy + y, 0, H - 1)
            for (int x = 0; x < n; x++) {
                double vb = pb[yb * W + clamp(bx + dx + x, 0, W - 1)]
                s1 += vb; s2 += vb * vb
            }
        }
        double sb = s2 - s1 * s1 / nn
        if (sb <= 1e-9d * nn) return null
        double[] out = new double[3]
        out[0] = dx + sx_
        out[1] = dy + sy_
        out[2] = bv / Math.sqrt(sa * sb)
        return out
    }
}

@CompileStatic
final class PivCore {

    static void pass(float[] pa, float[] pb, int W, int H, int n, int[] cx, int[] cy, boolean[][] mask,
                     double[][] u0, double[][] v0, double[][] u, double[][] v, double[][] cc,
                     ThreadLocal<PivWorker> tl) {
        int nx = cx.length
        IntStream.range(0, cy.length).parallel().forEach({ int j ->
            PivWorker wk = tl.get()
            for (int i = 0; i < nx; i++) {
                u[j][i] = Double.NaN; v[j][i] = Double.NaN; cc[j][i] = 0d
                if (!mask[j][i]) continue
                int ox = 0, oy = 0
                if (u0 != null && !Double.isNaN(u0[j][i]) && !Double.isNaN(v0[j][i])) {
                    ox = (int) Math.round(u0[j][i])
                    oy = (int) Math.round(v0[j][i])
                }
                int ax = cx[i] - (n >> 1) - Math.floorDiv(ox, 2)
                int ay = cy[j] - (n >> 1) - Math.floorDiv(oy, 2)
                double[] res = wk.correlate(pa, pb, W, H, ax, ay, ax + ox, ay + oy)
                if (res != null) {
                    u[j][i] = ox + res[0]
                    v[j][i] = oy + res[1]
                    cc[j][i] = res[2]
                }
            }
        } as IntConsumer)
    }

    static double median(double[] a, int n) {
        double[] s = Arrays.copyOf(a, n)
        Arrays.sort(s)
        int m = n >> 1
        return (n % 2 == 1) ? s[m] : 0.5d * (s[m - 1] + s[m])
    }

    /** Seuil de corrélation + test de la médiane normalisée ; flag : 0 = ok, 1 = remplacé, 2 = invalide. */
    static void validate(double[][] u, double[][] v, double[][] cc, boolean[][] mask, double minCorr, double thr, int[][] flag) {
        int ny = u.length
        int nx = u[0].length
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            if (!mask[j][i]) { flag[j][i] = 2; continue }
            if (Double.isNaN(u[j][i]) || cc[j][i] < minCorr) { u[j][i] = Double.NaN; v[j][i] = Double.NaN; flag[j][i] = 2 }
            else flag[j][i] = 0
        }
        double eps = 0.1d
        boolean[][] out = new boolean[ny][nx]
        double[] nu = new double[8], nv = new double[8], ru = new double[8], rv = new double[8]
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            if (flag[j][i] != 0) continue
            int k = 0
            for (int dj = -1; dj <= 1; dj++) for (int di = -1; di <= 1; di++) {
                if (di == 0 && dj == 0) continue
                int jj = j + dj, ii = i + di
                if (jj < 0 || ii < 0 || jj >= ny || ii >= nx || flag[jj][ii] != 0) continue
                nu[k] = u[jj][ii]; nv[k] = v[jj][ii]; k++
            }
            if (k < 3) continue
            double mu = median(nu, k), mv = median(nv, k)
            for (int q = 0; q < k; q++) { ru[q] = Math.abs(nu[q] - mu); rv[q] = Math.abs(nv[q] - mv) }
            double rmu = median(ru, k), rmv = median(rv, k)
            if (Math.abs(u[j][i] - mu) / (rmu + eps) > thr || Math.abs(v[j][i] - mv) / (rmv + eps) > thr) out[j][i] = true
        }
        double[][] uu = new double[ny][nx], vv = new double[ny][nx]
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) { uu[j][i] = u[j][i]; vv[j][i] = v[j][i] }
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            if (!out[j][i]) continue
            int k = 0
            for (int dj = -1; dj <= 1; dj++) for (int di = -1; di <= 1; di++) {
                if (di == 0 && dj == 0) continue
                int jj = j + dj, ii = i + di
                if (jj < 0 || ii < 0 || jj >= ny || ii >= nx || flag[jj][ii] != 0 || out[jj][ii]) continue
                nu[k] = uu[jj][ii]; nv[k] = vv[jj][ii]; k++
            }
            if (k > 0) { u[j][i] = median(nu, k); v[j][i] = median(nv, k); flag[j][i] = 1 }
            else { u[j][i] = Double.NaN; v[j][i] = Double.NaN; flag[j][i] = 2 }
        }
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

double minutesPerUnit(String unit) {
    if (unit == null) return Double.NaN
    String u = unit.toLowerCase().trim()
    if (u in ["s", "sec", "secs", "second", "seconds", "seconde", "secondes"]) return 1d / 60d
    if (u in ["min", "mins", "minute", "minutes"]) return 1d
    if (u in ["h", "hr", "hrs", "hour", "hours", "heure", "heures"]) return 60d
    if (u in ["ms", "msec"]) return 1d / 60000d
    return Double.NaN
}

String fmt(double v, int d = 4) {
    if (Double.isNaN(v) || Double.isInfinite(v)) return "NaN"
    return String.format(Locale.ROOT, "%." + d + "f", v)
}

// ---------------------------------------------------------------- paramètres et vérifications

if (imp == null) { IJ.error("Champ de vitesse", "Ouvre d'abord une séquence d'images."); return }
if (channel > imp.getNChannels()) { IJ.error("Champ de vitesse", "L'image n'a que " + imp.getNChannels() + " canal(aux)."); return }

boolean timeIsFrames = imp.getNFrames() > 1
int nT = timeIsFrames ? imp.getNFrames() : imp.getNSlices()
if (nT < 2) { IJ.error("Champ de vitesse", "La PIV demande une séquence d'au moins 2 images (dimension temps ou slices)."); return }
int zFixed = timeIsFrames ? imp.getZ() : 1
int t1 = Math.max(1, Math.min(tStart, nT))
int t2 = (tEnd <= 0 || tEnd > nT) ? nT : tEnd
if (t2 - t1 < dtFrames) { IJ.error("Champ de vitesse", "Plage d'images trop courte pour dt = " + dtFrames + "."); return }

int n = Integer.parseInt(winStr.toString().trim())
double overlap = Double.parseDouble(overlapStr.toString().trim())
int step = Math.max(1, (int) Math.round(n * (1d - overlap)))
int W = imp.getWidth()
int H = imp.getHeight()
Calibration cal = imp.getCalibration()

double pxUm = pixelSizeIn > 0 ? pixelSizeIn : cal.pixelWidth * umPerUnit(cal.getUnit())
boolean pxKnown = !Double.isNaN(pxUm) && pxUm > 0
if (!pxKnown) { pxUm = 1d; IJ.log("[PIV] Taille de pixel inconnue : distances en pixels.") }
double intervalMin = intervalIn > 0 ? intervalIn : cal.frameInterval * minutesPerUnit(cal.getTimeUnit())
boolean tKnown = !Double.isNaN(intervalMin) && intervalMin > 0
if (!tKnown) { intervalMin = 60d; IJ.log("[PIV] Intervalle entre images inconnu : vitesses en " + (pxKnown ? "µm" : "px") + " par image.") }
String posUnit = pxKnown ? "um" : "px"
String velUnit = (pxKnown ? "um" : "px") + (tKnown ? "_per_h" : "_per_frame")
// facteur : déplacement (px sur dt images) -> vitesse
double factor = pxUm / (dtFrames * (tKnown ? intervalMin / 60d : 1d))

Roi roi = imp.getRoi()
boolean useRoi = roi != null && roi.isArea()
Rectangle r = useRoi ? roi.getBounds() : new Rectangle(0, 0, W, H)
int rX = r.@x, rY = r.@y, rW = r.@width, rH = r.@height

// grille symétrique dans la zone
int[] axisCenters(int start, int len, int n_, int step_) {
    if (len < n_) return [start + (int) (len / 2)] as int[]
    int cnt = (int) Math.floor((len - n_) / (double) step_) + 1
    int off = (int) ((len - n_ - (cnt - 1) * step_) / 2)
    int[] c = new int[cnt]
    for (int i = 0; i < cnt; i++) c[i] = start + off + (int) (n_ / 2) + i * step_
    return c
}
int[] cx = axisCenters(rX, rW, n, step)
int[] cy = axisCenters(rY, rH, n, step)
int nx = cx.length, ny = cy.length
boolean[][] mask = new boolean[ny][nx]
int nMask = 0
for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
    mask[j][i] = !useRoi || roi.contains(cx[i], cy[j])
    if (mask[j][i]) nMask++
}
if (nMask == 0) { IJ.error("Champ de vitesse", "Aucune fenêtre dans la zone sélectionnée."); return }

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
boolean headless = GraphicsEnvironment.isHeadless()
double tCenter = vertical ? (rX + rW / 2.0d) : (rY + rH / 2.0d)
double Lpx = vertical ? rW : rH

// ---------------------------------------------------------------- boucle sur les paires d'images

ThreadLocal<PivWorker> tl = ThreadLocal.withInitial({ new PivWorker(n) } as Supplier<PivWorker>)
ImageStack stack = imp.getStack()
def pixelsAt = { int t ->
    int idx = timeIsFrames ? imp.getStackIndex(channel, zFixed, t) : imp.getStackIndex(channel, t, 1)
    return (float[]) stack.getProcessor(idx).convertToFloatProcessor().getPixels()
}

List<Integer> pairT = []
for (int t = t1; t + dtFrames <= t2; t++) pairT << t
int nP = pairT.size()
double[][][] U = new double[nP][][], V = new double[nP][][]
int[][][] F = new int[nP][][]

File fField = new File(dir, base + "_PIV_champ.csv")
BufferedWriter wf = fField.newWriter("UTF-8")
wf.write("frame_t,frame_t_plus_dt,t_h,x_px,y_px,x_" + posUnit + ",y_" + posUnit + ",u_px_image,v_px_image,vx_" + velUnit + ",vy_" + velUnit + ",correlation,flag\n")
List<String> sumLines = []
ResultsTable rt = new ResultsTable()
List<Double> plotT = [], plotVrms = []

int nPerBin = vertical ? nx : ny
double[] pSx = new double[nPerBin], pSx2 = new double[nPerBin], pSy = new double[nPerBin], pSy2 = new double[nPerBin]
int[] pN = new int[nPerBin]
double[][] mSx = new double[ny][nx], mSy = new double[ny][nx]
int[][] mN = new int[ny][nx]

long t0 = System.currentTimeMillis()
for (int p = 0; p < nP; p++) {
    int t = pairT[p]
    IJ.showStatus("PIV : paire " + (p + 1) + " / " + nP)
    IJ.showProgress(p, nP)
    float[] pa = (float[]) pixelsAt(t)
    float[] pb = (float[]) pixelsAt(t + dtFrames)
    double[][] u = new double[ny][nx], v = new double[ny][nx], cc = new double[ny][nx]
    int[][] flag = new int[ny][nx]
    PivCore.pass(pa, pb, W, H, n, cx, cy, mask, null, null, u, v, cc, tl)
    PivCore.validate(u, v, cc, mask, minCorr, medThr, flag)
    if (twoPass) {
        double[][] u2 = new double[ny][nx], v2 = new double[ny][nx]
        PivCore.pass(pa, pb, W, H, n, cx, cy, mask, u, v, u2, v2, cc, tl)
        u = u2; v = v2
        PivCore.validate(u, v, cc, mask, minCorr, medThr, flag)
    }
    U[p] = u; V[p] = v; F[p] = flag

    double th = tKnown ? (t - 1) * intervalMin / 60d : Double.NaN
    double sx = 0, sy = 0, ssp = 0, s2 = 0
    int nv = 0, nrep = 0, ninv = 0
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        if (!mask[j][i]) continue
        double vx = u[j][i] * factor
        double vy = -v[j][i] * factor      // repère écran : y vers le haut
        wf.write(t + "," + (t + dtFrames) + "," + fmt(th, 4) + "," + cx[i] + "," + cy[j] + "," + fmt(cx[i] * pxUm, 3) + "," + fmt(cy[j] * pxUm, 3) + "," +
                 fmt(u[j][i], 4) + "," + fmt(v[j][i], 4) + "," + fmt(vx, 4) + "," + fmt(vy, 4) + "," + fmt(cc[j][i], 4) + "," + flag[j][i] + "\n")
        if (flag[j][i] == 2) { ninv++; continue }
        if (flag[j][i] == 1) nrep++
        nv++
        sx += vx; sy += vy; ssp += Math.hypot(vx, vy); s2 += vx * vx + vy * vy
        int b = vertical ? i : j
        pSx[b] += vx; pSx2[b] += vx * vx; pSy[b] += vy; pSy2[b] += vy * vy; pN[b]++
        mSx[j][i] += vx; mSy[j][i] += vy; mN[j][i]++
    }
    double mvx = nv > 0 ? sx / nv : Double.NaN, mvy = nv > 0 ? sy / nv : Double.NaN
    double msp = nv > 0 ? ssp / nv : Double.NaN, vrms = nv > 0 ? Math.sqrt(s2 / nv) : Double.NaN
    sumLines << (t + "," + (t + dtFrames) + "," + fmt(th, 4) + "," + nv + "," + nrep + "," + ninv + "," + fmt(mvx, 4) + "," + fmt(mvy, 4) + "," + fmt(msp, 4) + "," + fmt(vrms, 4))
    rt.incrementCounter()
    rt.addValue("Image t", t)
    rt.addValue("t (h)", th)
    rt.addValue("Vecteurs valides", nv)
    rt.addValue("Remplacés", nrep)
    rt.addValue("Invalides", ninv)
    rt.addValue("<vx>", mvx)
    rt.addValue("<vy>", mvy)
    rt.addValue("<|v|>", msp)
    rt.addValue("v_rms", vrms)
    plotT << (tKnown ? th : (double) t); plotVrms << vrms
}
wf.close()
IJ.showProgress(1.0d)
double elapsed = (System.currentTimeMillis() - t0) / 1000d

new File(dir, base + "_PIV_resume.csv").withWriter("UTF-8") { w ->
    w.write("frame_t,frame_t_plus_dt,t_h,n_valides,n_remplaces,n_invalides,vx_moyen_" + velUnit + ",vy_moyen_" + velUnit + ",vitesse_moyenne_" + velUnit + ",v_rms_" + velUnit + "\n")
    sumLines.each { w.write(it + "\n") }
}

// ---------------------------------------------------------------- profils à travers la piste

List<Double> prX = [], prVx = [], prVy = []
new File(dir, base + "_PIV_profil.csv").withWriter("UTF-8") { w ->
    w.write("position_" + posUnit + ",position_sur_L,vx_moyen,vx_ecart_type,vx_sem,vy_moyen,vy_ecart_type,vy_sem,n\n")
    for (int b = 0; b < nPerBin; b++) {
        double cpx = vertical ? cx[b] : cy[b]
        double pos = (cpx - tCenter) * pxUm
        double xl = (cpx - tCenter) / Lpx
        int k = pN[b]
        if (k == 0) { w.write(fmt(pos, 3) + "," + fmt(xl, 4) + ",NaN,NaN,NaN,NaN,NaN,NaN,0\n"); continue }
        double mx = pSx[b] / k, my = pSy[b] / k
        double sdx = k > 1 ? Math.sqrt(Math.max(0d, (pSx2[b] - k * mx * mx) / (k - 1))) : Double.NaN
        double sdy = k > 1 ? Math.sqrt(Math.max(0d, (pSy2[b] - k * my * my) / (k - 1))) : Double.NaN
        w.write(fmt(pos, 3) + "," + fmt(xl, 4) + "," + fmt(mx, 4) + "," + fmt(sdx, 4) + "," + fmt(sdx / Math.sqrt(k), 4) + "," +
                fmt(my, 4) + "," + fmt(sdy, 4) + "," + fmt(sdy / Math.sqrt(k), 4) + "," + k + "\n")
        prX << pos; prVx << mx; prVy << my
    }
}

// ---------------------------------------------------------------- champ moyen dans le temps

FloatProcessor mapVx = new FloatProcessor(nx, ny), mapVy = new FloatProcessor(nx, ny)
new File(dir, base + "_PIV_champ_moyen.csv").withWriter("UTF-8") { w ->
    w.write("x_px,y_px,x_" + posUnit + ",y_" + posUnit + ",vx_moyen_" + velUnit + ",vy_moyen_" + velUnit + ",n\n")
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        double ax = mN[j][i] > 0 ? mSx[j][i] / mN[j][i] : Double.NaN
        double ay = mN[j][i] > 0 ? mSy[j][i] / mN[j][i] : Double.NaN
        mapVx.setf(i, j, (float) ax); mapVy.setf(i, j, (float) ay)
        if (mask[j][i]) w.write(cx[i] + "," + cy[j] + "," + fmt(cx[i] * pxUm, 3) + "," + fmt(cy[j] * pxUm, 3) + "," + fmt(ax, 4) + "," + fmt(ay, 4) + "," + mN[j][i] + "\n")
    }
}
ImageStack ms = new ImageStack(nx, ny)
ms.addSlice("vx moyen (" + velUnit + ")", mapVx)
ms.addSlice("vy moyen (" + velUnit + ")", mapVy)
ImagePlus mapImp = new ImagePlus(base + "_PIV_cartes_moyennes", ms)
Calibration mc = new Calibration()
mc.pixelWidth = step * pxUm; mc.pixelHeight = step * pxUm; mc.setUnit(pxKnown ? "um" : "px")
mc.xOrigin = -(cx[0] - step / 2.0d) / (double) step; mc.yOrigin = -(cy[0] - step / 2.0d) / (double) step
mapImp.setCalibration(mc)
IJ.saveAsTiff(mapImp, new File(dir, base + "_PIV_cartes_moyennes.tif").getPath())

// ---------------------------------------------------------------- flèches

if (drawOverlay) {
    List<Double> sp = []
    for (int p = 0; p < nP; p++) for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++)
        if (F[p][j][i] != 2) sp << Math.hypot(U[p][j][i], V[p][j][i])
    Collections.sort(sp)
    double p95 = sp.isEmpty() ? 1d : Math.max(1e-6d, sp[(int) (0.95d * (sp.size() - 1))])
    double p99 = sp.isEmpty() ? 1d : Math.max(1e-6d, sp[(int) (0.99d * (sp.size() - 1))])
    double scale = arrowScale > 0 ? arrowScale : 0.9d * step / p95
    int sub = 1
    while ((long) Math.ceil(nx / (double) sub) * Math.ceil(ny / (double) sub) > 2500) sub++
    long maxArrows = 300000L
    Overlay ov = imp.getOverlay()
    if (ov == null) ov = new Overlay()
    ov.remove("CC_PIV")
    long drawn = 0
    for (int p = 0; p < nP && drawn < maxArrows; p++) {
        int t = pairT[p]
        int idx = timeIsFrames ? imp.getStackIndex(channel, zFixed, t) : imp.getStackIndex(channel, t, 1)
        for (int j = 0; j < ny; j += sub) for (int i = 0; i < nx; i += sub) {
            if (F[p][j][i] == 2) continue
            double ux = U[p][j][i], vy = V[p][j][i]
            double s = Math.min(1d, Math.hypot(ux, vy) / p99)
            Arrow a = new Arrow(cx[i], cy[j], cx[i] + ux * scale, cy[j] + vy * scale)
            a.setStrokeColor(Color.getHSBColor((float) (0.66d * (1d - s)), 1f, 1f))
            a.setStrokeWidth(1.2d)
            a.setHeadSize(3d)
            a.setName("CC_PIV")
            if (imp.isHyperStack()) a.setPosition(channel, timeIsFrames ? zFixed : t, timeIsFrames ? t : 1)
            else a.setPosition(idx)
            ov.add(a)
            drawn++
        }
    }
    imp.setOverlay(ov)
    imp.updateAndDraw()
    IJ.log("[PIV] Flèches : échelle x" + fmt(scale, 2) + " (longueur à l'écran / déplacement), 1 fenêtre sur " + sub + " affichée" +
           (drawn >= maxArrows ? ", affichage limité aux premières paires" : "") + ". Bleu = lent, rouge = rapide.")
}

// ---------------------------------------------------------------- graphiques

Plot prof = null
if (!prX.isEmpty()) {
    prof = new Plot("Profils de vitesse - " + base, "Position à travers la piste (" + posUnit + ")", "Vitesse (" + velUnit.replace("_per_", "/") + ")")
    double ymin = 0d, ymax = 0d
    (prVx + prVy).each { double q -> if (!Double.isNaN(q)) { ymin = Math.min(ymin, q); ymax = Math.max(ymax, q) } }
    double pad = 0.08d * Math.max(1e-6d, ymax - ymin)
    double xpad = prX.size() > 1 ? 0.03d * (prX[prX.size() - 1] - prX[0]) : 1d
    prof.setLimits(prX[0] - xpad, prX[prX.size() - 1] + xpad, ymin - pad, ymax + pad)
    prof.setLineWidth(2)
    prof.setColor(Color.RED)
    prof.add("line", prX as double[], prVx as double[])
    prof.setColor(Color.BLUE)
    prof.add("line", prX as double[], prVy as double[])
    prof.setLineWidth(1)
    prof.setColor(Color.GRAY)
    prof.drawLine(prX[0] - xpad, 0d, prX[prX.size() - 1] + xpad, 0d)
    prof.setColor(Color.BLACK)
    prof.addLegend("vx (à travers la piste si verticale)\nvy (le long de la piste si verticale)")
    try { new FileSaver(prof.getImagePlus()).saveAsPng(new File(dir, base + "_PIV_profil.png").getPath()) } catch (Throwable ex) { IJ.log("[PIV] PNG non enregistré : " + ex) }
}
Plot tp = new Plot("Vitesse quadratique moyenne - " + base, tKnown ? "t (h)" : "image", "v_rms (" + velUnit.replace("_per_", "/") + ")")
tp.addPoints(plotT as double[], plotVrms as double[], Plot.CONNECTED_CIRCLES)

if (showPlots && !headless) {
    rt.show("PIV - résumé par paire")
    if (prof != null) prof.show()
    tp.show()
    mapImp.show()
}

IJ.log("[PIV] " + nP + " paire(s), grille " + nx + " x " + ny + " (" + nMask + " fenêtres de " + n + " px, pas " + step + " px), " + fmt(elapsed, 1) + " s.")
IJ.log("[PIV] Unités : vitesses en " + velUnit.replace("_per_", "/") + " ; vx > 0 vers la droite, vy > 0 vers le haut.")
IJ.log("[PIV] Résultats : " + dir.getPath())
