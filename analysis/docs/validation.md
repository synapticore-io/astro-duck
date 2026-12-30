# Validierung mit synthetischen Daten

Die synthetischen Daten prüfen die Methode. Kein Ergebnis in summary.md stammt aus ihnen.

## Aufbau
- Wahrheit: ΛCDM mit Ω_m = 0,3, H0 = 73, Ω_k = −0,3 / 0 / +0,15 / +0,3.
- SN: dieselben Rotverschiebungen, Rauschen aus der vollen Pantheon+-Kovarianz.
- Linsen: dieselben Rotverschiebungen; Fehlerform der echten Posteriors, auf den wahren D_dt skaliert.
- 400 Realisierungen je Wert. `modellfrei_asimov`: rauschfreie SN und sehr genaue Linsen, zeigt den Bias des Polynoms.
- Abdeckung: Anteil der Realisierungen, in denen das Intervall den wahren Wert enthält.
  Bei 400 Realisierungen streut die 68-%-Abdeckung um etwa 2,3 Prozentpunkte.

## Zahlen
| Modell | Ordnung | Ω_k wahr | n | Bias (Mittel) | Bias (Median) | Streuung | 68 % | 95 % |
|---|---|---|---|---|---|---|---|---|
| LambdaCDM | – | -0,30 | 400 | +0,001 | +0,003 | 0,088 | 0,67 | 0,96 |
| LambdaCDM | – | +0,00 | 400 | -0,004 | -0,001 | 0,114 | 0,67 | 0,96 |
| LambdaCDM | – | +0,15 | 400 | -0,006 | -0,011 | 0,122 | 0,66 | 0,95 |
| LambdaCDM | – | +0,30 | 400 | -0,005 | -0,003 | 0,111 | 0,76 | 0,96 |
| modellfrei | 3 | -0,30 | 400 | +0,054 | +0,055 | 0,100 | 0,59 | 0,91 |
| modellfrei | 3 | +0,00 | 400 | +0,005 | +0,011 | 0,144 | 0,62 | 0,95 |
| modellfrei | 3 | +0,15 | 400 | -0,015 | -0,004 | 0,154 | 0,67 | 0,94 |
| modellfrei | 3 | +0,30 | 400 | -0,031 | -0,020 | 0,139 | 0,76 | 0,97 |
| modellfrei | 5 | -0,30 | 400 | +0,011 | +0,005 | 0,107 | 0,68 | 0,96 |
| modellfrei | 5 | +0,00 | 400 | -0,004 | -0,006 | 0,160 | 0,66 | 0,94 |
| modellfrei | 5 | +0,15 | 400 | -0,010 | +0,010 | 0,166 | 0,69 | 0,94 |
| modellfrei | 5 | +0,30 | 400 | -0,037 | -0,033 | 0,149 | 0,74 | 0,98 |
| modellfrei_asimov | 3 | -0,30 | 1 | +0,049 | +0,049 | – | – | – |
| modellfrei_asimov | 3 | +0,00 | 1 | +0,006 | +0,006 | – | – | – |
| modellfrei_asimov | 3 | +0,15 | 1 | -0,003 | -0,003 | – | – | – |
| modellfrei_asimov | 3 | +0,30 | 1 | -0,007 | -0,007 | – | – | – |
| modellfrei_asimov | 5 | -0,30 | 1 | +0,002 | +0,002 | – | – | – |
| modellfrei_asimov | 5 | +0,00 | 1 | -0,001 | -0,001 | – | – | – |
| modellfrei_asimov | 5 | +0,15 | 1 | -0,001 | -0,001 | – | – | – |
| modellfrei_asimov | 5 | +0,30 | 1 | -0,000 | -0,000 | – | – | – |
| modellfrei_prior_1.2 | 5 | -0,30 | 400 | +0,008 | +0,005 | 0,111 | 0,68 | 0,96 |
| modellfrei_prior_1.2 | 5 | +0,00 | 400 | -0,003 | -0,006 | 0,163 | 0,65 | 0,94 |
| modellfrei_prior_1.2 | 5 | +0,15 | 400 | +0,000 | +0,013 | 0,180 | 0,66 | 0,94 |
| modellfrei_prior_1.2 | 5 | +0,30 | 400 | +0,003 | -0,020 | 0,193 | 0,70 | 0,95 |

## Befund und Behebung
1. **Ordnung 3 ist verzerrt.** Größter rauschfreier Fehler: 0,049 in Ω_k.
   Ursache: das Polynom folgt der Distanzkurve für Ω_k = −0,3 nicht.
2. **Behebung: Ordnung 5.** Größter rauschfreier Fehler: 0,002.
   Der Preis: die Streuung wächst. Das Hauptergebnis nutzt Ordnung 5.
3. **Restabweichung bei Ω_k = +0,3.** Ursache-Prüfung mit denselben Ziehungen und Prior [−1,2; 1,2]:
   Bias +0,008 bei -0,30, -0,003 bei +0,00, +0,000 bei +0,15, +0,003 bei +0,30.
   Mit weitem Prior verschwindet die Abweichung im Mittel. Die Ursache ist der vorgegebene Prior [−0,6; 0,6]:
   er schneidet die Verteilung bei großem Ω_k ab. Der Hauptlauf liegt weit genug vom Rand
   (Dichte am Rand: 0,03 des Maximums).
