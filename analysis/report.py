#!/usr/bin/env python3
"""Write results/summary.md and docs/validation.md from the result tables.

Usage: python report.py OUTPUT_DIR DOCS_DIR
"""
import sys
from pathlib import Path

import duckdb

REFERENCES = {
    "B1608+656": "Suyu et al. 2010, ApJ 711, 201 (analytische Anpassung)",
    "RXJ1131-1231": "Chen et al. 2019, MNRAS 490, 1743; Suyu et al. 2014, ApJ 788, L35",
    "HE0435-1223": "Chen et al. 2019; Wong et al. 2017, MNRAS 465, 4895",
    "SDSS1206+4332": "Birrer et al. 2019, MNRAS 484, 4726",
    "WFI2033-4723": "Rusu et al. 2019, arXiv:1905.09338",
    "PG1115+080": "Chen et al. 2019, MNRAS 490, 1743",
}


def number(x, digits=3):
    return f"{x:+.{digits}f}".replace(".", ",")


def plain(x, digits=2):
    return f"{x:.{digits}f}".replace(".", ",")


def interval(row):
    return f"{number(row[0], 2)} ({number(row[1], 2)} / {number(row[2], 2)})"


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    return "\n".join(lines + ["| " + " | ".join(str(v) for v in row) + " |" for row in rows])


def main():
    out, docs = Path(sys.argv[1]), Path(sys.argv[2])
    con = duckdb.connect(str(out / "results.duckdb"), read_only=True)
    q = lambda sql, *args: con.execute(sql, list(args)).fetchall()
    runs = {r[0]: r[1:] for r in q("SELECT run_id, omega_k_median, err_lo, err_hi, mode FROM runs")}
    details = {r[0]: r[1:] for r in q("SELECT run_id, h0_mean, density_at_prior_edge FROM run_details")}

    def row(run_id, label):
        r = runs[run_id]
        h0, edge = details[run_id]
        note = " (Priorrand)" if edge > 0.3 else ""
        return [label, interval(r) + note, plain(h0, 1)]

    def sigmas(run_id):
        median, lo, hi, _ = runs[run_id]
        return abs(median) / (-lo if median > 0 else hi)

    head = ["Lauf", "Ω_k (68 %)", "H0"]
    main_rows = [row("main", "**Hauptergebnis: Summenregel, modellfrei**"), row("lcdm_main", "ΛCDM, gemeinsamer Fit")]
    h0_rows = [row("h0_prior_sn", "modellfrei, H0-Prior aus SN-Fit"),
               row("h0_prior_planck", "modellfrei, H0 = 67,4 ± 0,5"),
               row("h0_flat_lenses", "modellfrei, H0 nur aus Linsen"),
               row("lcdm_h0_prior_sn", "ΛCDM, H0-Prior aus SN-Fit"),
               row("lcdm_h0_prior_planck", "ΛCDM, H0 = 67,4 ± 0,5"),
               row("lcdm_h0_flat_lenses", "ΛCDM, H0 nur aus Linsen")]
    loo = [v[0] for k, v in runs.items() if k.startswith("loo_")]
    sys_rows = [row("order3", "SN-Polynom Ordnung 3 (verzerrt)"), row("order4", "SN-Polynom Ordnung 4"),
                row("like_split", "Split-Normal-Likelihood"), row("like_gauss", "symmetrische Gauß-Likelihood"),
                row("convention_zhd", "D_L mit (1+zHD)"), row("sys_5pct", "+5 % je Linse"),
                row("sys_10pct", "+10 % je Linse"), row("sys_common_5pct", "5 % gemeinsam auf alle Linsen")]
    sys_rows += [row(k, "ohne " + k[4:]) for k in runs if k.startswith("loo_")]

    required = {(m, f, p, c): n for m, f, p, c, n in q("SELECT * FROM forecast_required")}

    def lenses(model, factor, precision):
        n = required[model, factor, precision, 0.0]
        return "nicht erreichbar (> 100 000)" if n is None else str(n)

    forecast_rows = [[f"{int(100 * p)} %", lenses("modellfrei_ordnung5", 1, p), lenses("LambdaCDM", 1, p),
                      lenses("modellfrei_ordnung5", 10, p), lenses("LambdaCDM", 10, p)]
                     for p in (0.07, 0.05, 0.03, 0.02, 0.01)]
    floor = q("SELECT sigma_omega_k FROM forecast WHERE modell='modellfrei_ordnung5' AND sn_information_factor=1 "
              "AND n_lenses=800 AND ddt_precision=0.01 AND common_error=0 AND mock_realisations IS NULL")[0][0]

    inputs = q("SELECT * FROM lens_inputs")
    main_run = runs["main"]
    verdict = ("verträglich mit flach" if sigmas("main") < 2 else "Abweichung von flach") + \
        f" (Abstand zu null: {plain(sigmas('main'), 1)} σ)"

    summary = f"""# Raumkrümmung aus sechs Zeitverzögerungslinsen und Pantheon+

## Hauptergebnis
**Ω_k = {interval(main_run)}**, {verdict}.

{table(head, main_rows)}

## Annahmen
- Ω_k flach in [−0,6; 0,6], H0 flach in [50; 90], Ω_m (nur ΛCDM) flach in [0,05; 0,6].
- d = H0·D_M/c; D_L = (1+zHEL)·D_M(zHD); D_dt = (c/H0)·d_l·d_s/d_ls.
- SN-Distanzen: Polynom 5. Ordnung in ln(1+z), volle Kovarianz STAT+SYS, Cepheiden-Kalibratoren.
- D_dt: veröffentlichte Posterior-Samples (B1608: veröffentlichte Lognormal-Anpassung), Linsen unabhängig.

## Ω_k hängt stark an H0
{table(head, h0_rows)}

Die Läufe mit H0-Prior nutzen die Supernovae ohne Kalibratoren. So zählt H0 nur einmal.
„H0 nur aus Linsen“ bestimmt Ω_k im modellfreien Test nicht: die Verteilung liegt am Priorrand.

## Systematik
{table(head, sys_rows)}

Ohne je eine Linse liegt der Median zwischen {number(min(loo), 2)} und {number(max(loo), 2)}.

## Änderung gegenüber dem ersten Ergebnis (+0,13 −0,14 / +0,16)
| Schritt | Ω_k | Ursache |
|---|---|---|
| erstes Ergebnis | +0,13 | Ordnung 3, (1+zHD), Prior [−1,5; 2,0] |
| Ordnung 3 in der neuen Pipeline | {number(runs['order3'][0], 2)} | (1+zHEL), neuer Prior, Kerndichte, exakte SN-Gewichte |
| Ordnung 5 (Hauptlauf) | {number(main_run[0], 2)} | Ordnung 3 ist für Ω_k = −0,3 verzerrt |

## Prognose: Linsen, um Ω_k = 0,1 mit 3 σ von null zu trennen
{table(["D_dt-Fehler je Linse", "modellfrei, Pantheon+", "ΛCDM, Pantheon+",
        "modellfrei, 10× SN", "ΛCDM, 10× SN"], forecast_rows)}

Modellfrei bleibt σ(Ω_k) mit Pantheon+ auch bei 800 Linsen mit 1 % bei {plain(floor, 3)}.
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
{table(["Linse", "z_l", "z_s", "D_dt in Mpc (Median, 68 %)", "Quelle"],
       [[n, zl, zs, f"{m:.0f} ({lo:+.0f} / {hi:+.0f})", REFERENCES[n]] for n, zl, zs, m, lo, hi in inputs])}

Daten: github.com/shsuyu/H0LiCOW-public (57cf9735), github.com/PantheonPlusSH0ES/DataRelease (82af1443;
Scolnic et al. 2022, Brout et al. 2022, Riess et al. 2022). H0 = 67,4 ± 0,5: Planck 2018, arXiv:1807.06209.
Rotverschiebungen: H0LiCOW-public, `likelihoods/timedelay_6lenses`.
"""
    (out / "summary.md").write_text(summary)

    rows = q("SELECT * FROM validation ORDER BY modell, ordnung, omega_k_true")
    checks = [[m, o or "–", number(t, 2), n, number(b), number(bm),
               "–" if n == 1 else plain(sd, 3), "–" if n == 1 else plain(c68), "–" if n == 1 else plain(c95)]
              for m, o, t, n, b, sd, bm, c68, c95 in rows]

    def worst(model, order):
        return max(abs(r[4]) for r in rows if r[0] == model and r[1] == order)

    wide = [r for r in rows if r[0] == "modellfrei_prior_1.2"]
    text = f"""# Validierung mit synthetischen Daten

Die synthetischen Daten prüfen die Methode. Kein Ergebnis in summary.md stammt aus ihnen.

## Aufbau
- Wahrheit: ΛCDM mit Ω_m = 0,3, H0 = 73, Ω_k = −0,3 / 0 / +0,15 / +0,3.
- SN: dieselben Rotverschiebungen, Rauschen aus der vollen Pantheon+-Kovarianz.
- Linsen: dieselben Rotverschiebungen; Fehlerform der echten Posteriors, auf den wahren D_dt skaliert.
- 400 Realisierungen je Wert. `modellfrei_asimov`: rauschfreie SN und sehr genaue Linsen, zeigt den Bias des Polynoms.
- Abdeckung: Anteil der Realisierungen, in denen das Intervall den wahren Wert enthält.
  Bei 400 Realisierungen streut die 68-%-Abdeckung um etwa 2,3 Prozentpunkte.

## Zahlen
{table(["Modell", "Ordnung", "Ω_k wahr", "n", "Bias (Mittel)", "Bias (Median)", "Streuung", "68 %", "95 %"], checks)}

## Befund und Behebung
1. **Ordnung 3 ist verzerrt.** Größter rauschfreier Fehler: {plain(worst("modellfrei_asimov", 3), 3)} in Ω_k.
   Ursache: das Polynom folgt der Distanzkurve für Ω_k = −0,3 nicht.
2. **Behebung: Ordnung 5.** Größter rauschfreier Fehler: {plain(worst("modellfrei_asimov", 5), 3)}.
   Der Preis: die Streuung wächst. Das Hauptergebnis nutzt Ordnung 5.
3. **Restabweichung bei Ω_k = +0,3.** Ursache-Prüfung mit denselben Ziehungen und Prior [−1,2; 1,2]:
   Bias {", ".join(number(r[4]) + " bei " + number(r[2], 2) for r in wide)}.
   Mit weitem Prior verschwindet die Abweichung im Mittel. Die Ursache ist der vorgegebene Prior [−0,6; 0,6]:
   er schneidet die Verteilung bei großem Ω_k ab. Der Hauptlauf liegt weit genug vom Rand
   (Dichte am Rand: {plain(q("SELECT density_at_prior_edge FROM run_details WHERE run_id='main'")[0][0])} des Maximums).
"""
    (docs / "validation.md").write_text(text)


if __name__ == "__main__":
    main()
