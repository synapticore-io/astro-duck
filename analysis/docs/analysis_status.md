# Bestandsaufnahme: Ausgangspipeline

Stand: `scripts/curvature_real_data.py` (Commit 3fc835c), Ergebnis Ω_k = +0,13 (−0,14 / +0,16).

## Daten
| Eingabe | Quelle | Stand |
|---|---|---|
| Supernovae: zHD, MU_SH0ES, CEPH_DIST, Kovarianz STAT+SYS | github.com/PantheonPlusSH0ES/DataRelease | Commit 82af1443 |
| D_dt-Posteriors von 5 Linsen | github.com/shsuyu/H0LiCOW-public, `h0licow_distance_chains` | Commit 57cf9735 |
| B1608+656: verschobene Lognormalverteilung | ebd., `B1608_Dd_Ddt_params.dat` (Suyu et al. 2010) | ebd. |
| Rotverschiebungen der Linsen | ebd., `likelihoods/timedelay_6lenses/__init__.py` | ebd. |

## Modell, Priors, Gitter
- Summenregel ohne Kosmologiemodell. Ω_m kommt nicht vor.
- d(z) = H0·D_M/c als Polynom 3. Ordnung in ln(1+z).
- H0, Nullpunkt und Polynom: Gauß-Näherung des SN-Fits, 4000 Ziehungen. H0 war damit nicht fest.
- Ω_k: flach auf [−1,5; 2,0], 701 Gitterpunkte.
- D_dt-Dichte: geglättetes Histogramm, Bins 5 Mpc.
- Schnitt: zHD > 0,01 oder Kalibrator.

## Prüfung der zwei genannten Schwächen
1. „H0 war fest“: trifft nicht zu. Das Skript marginalisiert H0 über den SN-Fit.
2. „Symmetrische Fehler, keine SN-Kovarianz“: trifft nicht zu. Das Skript nutzt die volle Kovarianz und die asymmetrischen Posteriors.

## Vereinfachungen
1. D_L = (1+zHD)·D_M. Die Pantheon+-Likelihood nutzt (1+zHEL).
2. Polynom 3. Ordnung. Die Validierung zeigt einen Bias (siehe validation.md).
3. Gauß-Näherung des SN-Posteriors ohne Gegenprobe.
4. Nur D_dt. Die Distanz D_d zur Linse (B1608, RXJ1131, SDSS1206, PG1115) bleibt ungenutzt.
5. Linsen untereinander unabhängig. Keine gemeinsame Massenmodell-Systematik.
6. Linsen und Supernovae unabhängig.
7. Keine Validierung mit Mock-Daten.

## H0 und Doppelzählung
d = H0·D_M/c hängt nicht von H0 ab. H0 geht genau einmal ein: D_dt = (c/H0)·d_l·d_s/d_ls.
Die Cepheiden-Kalibratoren bestimmen H0. Ein zusätzlicher H0-Prior aus demselben SN-Fit zählt die Daten doppelt.
Läufe mit H0-Prior nutzen deshalb die Supernovae ohne Kalibratoren.
