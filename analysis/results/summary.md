# Raumkrümmung aus sechs Zeitverzögerungslinsen und Pantheon+

## Hauptergebnis
**Ω_k = +0,11 (-0,16 / +0,17)**, verträglich mit flach (Abstand zu null: 0,7 σ).

| Lauf | Ω_k (68 %) | H0 |
|---|---|---|
| **Hauptergebnis: Summenregel, modellfrei** | +0,11 (-0,16 / +0,17) | 73,7 |
| ΛCDM, gemeinsamer Fit | +0,09 (-0,11 / +0,12) | 73,6 |

## Annahmen
- Ω_k flach in [−0,6; 0,6], H0 flach in [50; 90], Ω_m (nur ΛCDM) flach in [0,05; 0,6].
- d = H0·D_M/c; D_L = (1+zHEL)·D_M(zHD); D_dt = (c/H0)·d_l·d_s/d_ls.
- SN-Distanzen: Polynom 5. Ordnung in ln(1+z), volle Kovarianz STAT+SYS, Cepheiden-Kalibratoren.
- D_dt: veröffentlichte Posterior-Samples (B1608: veröffentlichte Lognormal-Anpassung), Linsen unabhängig.

## Ω_k hängt stark an H0
| Lauf | Ω_k (68 %) | H0 |
|---|---|---|
| modellfrei, H0-Prior aus SN-Fit | +0,14 (-0,16 / +0,17) | 73,8 |
| modellfrei, H0 = 67,4 ± 0,5 | -0,18 (-0,13 / +0,13) | 67,5 |
| modellfrei, H0 nur aus Linsen | +0,39 (-0,24 / +0,15) (Priorrand) | 78,1 |
| ΛCDM, H0-Prior aus SN-Fit | +0,11 (-0,12 / +0,12) | 73,6 |
| ΛCDM, H0 = 67,4 ± 0,5 | -0,00 (-0,12 / +0,12) | 67,7 |
| ΛCDM, H0 nur aus Linsen | +0,13 (-0,13 / +0,13) | 74,2 |

Die Läufe mit H0-Prior nutzen die Supernovae ohne Kalibratoren. So zählt H0 nur einmal.
„H0 nur aus Linsen“ bestimmt Ω_k im modellfreien Test nicht: die Verteilung liegt am Priorrand.

## Systematik
| Lauf | Ω_k (68 %) | H0 |
|---|---|---|
| SN-Polynom Ordnung 3 (verzerrt) | +0,14 (-0,14 / +0,15) | 73,9 |
| SN-Polynom Ordnung 4 | +0,12 (-0,15 / +0,16) | 73,8 |
| Split-Normal-Likelihood | +0,16 (-0,17 / +0,18) | 73,7 |
| symmetrische Gauß-Likelihood | +0,13 (-0,17 / +0,18) | 73,8 |
| D_L mit (1+zHD) | +0,10 (-0,16 / +0,17) | 73,7 |
| +5 % je Linse | +0,12 (-0,18 / +0,20) | 73,6 |
| +10 % je Linse | +0,11 (-0,23 / +0,24) | 73,5 |
| 5 % gemeinsam auf alle Linsen | +0,26 (-0,23 / +0,21) (Priorrand) | 73,6 |
| ohne B1608+656 | +0,06 (-0,16 / +0,18) | 73,8 |
| ohne RXJ1131-1231 | +0,15 (-0,16 / +0,18) | 73,5 |
| ohne HE0435-1223 | +0,10 (-0,16 / +0,18) | 73,7 |
| ohne SDSS1206+4332 | +0,11 (-0,16 / +0,18) | 73,7 |
| ohne WFI2033-4723 | +0,13 (-0,17 / +0,19) | 73,7 |
| ohne PG1115+080 | +0,14 (-0,16 / +0,18) | 73,7 |

Ohne je eine Linse liegt der Median zwischen +0,06 und +0,15.

## Änderung gegenüber dem ersten Ergebnis (+0,13 −0,14 / +0,16)
| Schritt | Ω_k | Ursache |
|---|---|---|
| erstes Ergebnis | +0,13 | Ordnung 3, (1+zHD), Prior [−1,5; 2,0] |
| Ordnung 3 in der neuen Pipeline | +0,14 | (1+zHEL), neuer Prior, Kerndichte, exakte SN-Gewichte |
| Ordnung 5 (Hauptlauf) | +0,11 | Ordnung 3 ist für Ω_k = −0,3 verzerrt |

## Prognose: Linsen, um Ω_k = 0,1 mit 3 σ von null zu trennen
| D_dt-Fehler je Linse | modellfrei, Pantheon+ | ΛCDM, Pantheon+ | modellfrei, 10× SN | ΛCDM, 10× SN |
|---|---|---|---|---|
| 7 % | nicht erreichbar (> 100 000) | 6040 | nicht erreichbar (> 100 000) | 370 |
| 5 % | nicht erreichbar (> 100 000) | 3082 | nicht erreichbar (> 100 000) | 190 |
| 3 % | nicht erreichbar (> 100 000) | 1109 | 84219 | 70 |
| 2 % | nicht erreichbar (> 100 000) | 494 | 37431 | 31 |
| 1 % | nicht erreichbar (> 100 000) | 124 | 9357 | 9 |

Modellfrei bleibt σ(Ω_k) mit Pantheon+ auch bei 800 Linsen mit 1 % bei 0,107.
Die SN-Distanzen bei hoher Rotverschiebung begrenzen das Ergebnis.
„10× SN“ ist eine angenommene Stichprobe mit zehnmal kleinerer Kovarianz.
3 σ bezieht sich auf den erwarteten Fehler: eine einzelne Messung erreicht die Schwelle in etwa der Hälfte der Fälle.
Die Prognose wiederholt die sechs heutigen Rotverschiebungspaare.

## Grenzen
- Die Massenmodelle der Linsen (Mass-Sheet-Entartung) stecken nur so weit in den Fehlern, wie H0LiCOW sie annimmt.
  TDCOSMO findet ohne diese Annahmen deutlich größere Fehler. Die Zusatzläufe ersetzen keine Neuanalyse.
- Die Distanz zur Linse D_d bleibt ungenutzt.
- Sechs Linsen; die Quellen bei z > 1,4 liegen in einem Bereich mit wenigen Supernovae.
- ΛCDM-Zahlen gelten nur unter ΛCDM.

## Eingabedaten
| Linse | z_l | z_s | D_dt in Mpc (Median, 68 %) | Quelle |
|---|---|---|---|---|
| B1608+656 | 0.6304 | 1.394 | 5156 (-235 / +294) | Suyu et al. 2010, ApJ 711, 201 (analytische Anpassung) |
| RXJ1131-1231 | 0.295 | 0.654 | 2096 (-83 / +98) | Chen et al. 2019, MNRAS 490, 1743; Suyu et al. 2014, ApJ 788, L35 |
| HE0435-1223 | 0.4546 | 1.693 | 2707 (-168 / +182) | Chen et al. 2019; Wong et al. 2017, MNRAS 465, 4895 |
| SDSS1206+4332 | 0.745 | 1.789 | 5769 (-469 / +586) | Birrer et al. 2019, MNRAS 484, 4726 |
| WFI2033-4723 | 0.6575 | 1.662 | 4785 (-247 / +396) | Rusu et al. 2019, arXiv:1905.09338 |
| PG1115+080 | 0.311 | 1.722 | 1470 (-126 / +137) | Chen et al. 2019, MNRAS 490, 1743 |

Daten: github.com/shsuyu/H0LiCOW-public (57cf9735), github.com/PantheonPlusSH0ES/DataRelease (82af1443;
Scolnic et al. 2022, Brout et al. 2022, Riess et al. 2022). H0 = 67,4 ± 0,5: Planck 2018, arXiv:1807.06209.
Rotverschiebungen: H0LiCOW-public, `likelihoods/timedelay_6lenses`.
