"""Tabelas em Markdown do controle angular, a partir de resultados/controle_fase/decisao.json e redes.csv.gz.

  python scripts/controle_fase_tabelas.py      # grava resultados/controle_fase/tabelas.md
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "camada2"))
import controle_fase as C  # noqa: E402

NOME = {"hemibrain": "Hemibrain", "malecns": "Male CNS"}
FAM = {"angular": "Angular 30°", "referencia": "Referência", "w15": "15°", "w60": "60°", "w30_deslocada": "30° deslocada"}


def f(x, n=1):
    return "–" if x is None or not np.isfinite(x) else f"{x:.{n}f}".replace(".", ",")


def ic(v, n=1):
    return f"[{f(v[0], n)}; {f(v[1], n)}]"


def principal(dec: dict) -> list:
    out = ["| Métrica | Conjunto | D | Mediana angular | Mediana referência | Q1: angular − D [IC] | p Holm | Q2: referência − D [IC] | p Holm | Q3: referência − angular [IC] | Q4: fração [IC] | Leitura |",
           "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    for m, r in dec["principal"].items():
        for cj, x in r["por_conjunto"].items():
            a, b, q3, q4 = x["Q1_D_contra_angular"], x["Q2_D_contra_referencia"], x["Q3_referencia_menos_angular"], x["Q4_fracao_explicada"]
            out.append(f"| {m} | {NOME[cj]} | {f(a['D'], 2)} | {f(a['mediana'])} | {f(b['mediana'])} | {f(a['ganho'])} {ic(a['ic95'])} ({a['classe']}) | {f(a['p_holm'], 3)} | "
                       f"{f(b['ganho'])} {ic(b['ic95'])} ({b['classe']}) | {f(b['p_holm'], 3)} | {f(q3['delta'])} {ic(q3['ic95_delta'])} ({q3['classe']}) | "
                       f"{f(q4['fracao'], 2)} {ic(q4['ic95'], 2)} | {x['leitura']} |")
        out.append(f"| {m} | **geral** | | | | {r['classes_gerais']['Q1_D_contra_angular']} | | {r['classes_gerais']['Q2_D_contra_referencia']} | | "
                   f"{r['classes_gerais']['Q3_referencia_menos_angular']} | | **{r['leitura_geral']}** |")
    return out


def sensibilidade(dec: dict) -> list:
    out = ["| Métrica | Conjunto | Família | Mediana | Família − D [IC] | Referência − família [IC] | Fração [IC] |", "|---|---|---|---:|---:|---:|---:|"]
    for m, r in dec["sensibilidade"].items():
        for fam, por in r.items():
            for cj, x in por.items():
                a, q3, q4 = x["Q1_D_contra_angular"], x["Q3_referencia_menos_angular"], x["Q4_fracao_explicada"]
                out.append(f"| {m} | {NOME[cj]} | {FAM[fam]} | {f(a['mediana'])} | {f(a['ganho'])} {ic(a['ic95'])} | {f(q3['delta'])} {ic(q3['ic95_delta'])} | {f(q4['fracao'], 2)} {ic(q4['ic95'], 2)} |")
    return out


def estrutura(df: pd.DataFrame, dec: dict) -> list:
    x = df[df["comparacao"] == C.AV["comparacao"]]
    out = ["| Conjunto | Família | Estratos | Unitários | Arestas permutáveis | Alteradas, esperado | Alteradas, observado (mediana) | Sinapses deslocadas | "
           "Correlação do perfil a 10° | |H1| PFNd / D | |H2| PFNd / D | |H1| PFNv / D | CV do total por hΔB |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for cj in C.CJS:
        d = x[(x["conjunto"] == cj) & (x["familia"] == "medida")].iloc[0]
        out.append(f"| {NOME[cj]} | D | – | – | – | – | 0 | 0 | 1 | 1 | 1 | 1 | {f(d['cv_total_por_hdb'], 3)} |")
        for fam in C.CFG["familias"]:
            y, e = x[(x["conjunto"] == cj) & (x["familia"] == fam)], dec["estratos"][f"{cj}|{fam}"]
            if y.empty:
                continue
            med = lambda cs: float(y[cs].mean(axis=1).median())  # noqa: E731
            out.append(f"| {NOME[cj]} | {FAM[fam]} | {e['estratos']} | {e['unitarios']} | {f(100 * e['fracao_arestas_permutaveis'])}% | {f(100 * e['fracao_alterada_esperada'])}% | "
                       f"{f(100 * y['fracao_arestas_alteradas'].median())}% | {f(100 * y['fracao_sinapses_deslocadas'].median())}% | {f(y['correlacao_perfil_10graus'].median(), 3)} | "
                       f"{f(med(['razao_amp_PFNd_left_h1', 'razao_amp_PFNd_right_h1']), 2)} | {f(med(['razao_amp_PFNd_left_h2', 'razao_amp_PFNd_right_h2']), 2)} | "
                       f"{f(med(['razao_amp_PFNv_left_h1', 'razao_amp_PFNv_right_h1']), 2)} | {f(y['cv_total_por_hdb'].median(), 3)} |")
    return out


def relatos(df: pd.DataFrame) -> list:
    x = df[df["comparacao"] == C.AV["comparacao"]]
    cols = ["angulo_cruzeiro", "magnitude_cruzeiro", "angulo_geral", "magnitude_geral", "erro_frente", "erro_obliquo", "erro_lateral", "erro_obliquo_tras", "erro_tras"]
    out = ["| Conjunto | Família | " + " | ".join(cols) + " | calibrou | sem folga |", "|---|---|" + "---:|" * (len(cols) + 2)]
    for cj in C.CJS:
        for fam in ["medida", *C.CFG["familias"]]:
            y = x[(x["conjunto"] == cj) & (x["familia"] == fam)]
            if y.empty:
                continue
            out.append(f"| {NOME[cj]} | {FAM.get(fam, 'D')} | " + " | ".join(f(y[c].median(), 2) for c in cols) +
                       f" | {int(y['calibrou'].astype(bool).sum())}/{len(y)} | {int((~y['atingiu_folga'].astype(bool)).sum())} |")
    return out


def main() -> Path:
    dec = json.loads((C.SAIDA / "decisao.json").read_text(encoding="utf-8"))
    df = pd.read_csv(C.SAIDA / "redes.csv.gz")
    partes = ["# Tabelas do controle angular", "", "Geradas por `scripts/controle_fase_tabelas.py`. Erros em % da distância; diferenças em p.p.; IC de 95%.", "",
              "## Conferências", "", *[f"- {k}: {v}" for k, v in dec["conferencias"].items()], "",
              "## Decisões (Q1 a Q4)", "", *principal(dec["decisoes"]), "", "## Sensibilidade (relato)", "", *sensibilidade(dec["decisoes"]), "",
              "## Estratos e preservação do perfil angular", "", *estrutura(df, dec), "", "## Medianas das métricas de relato", "", *relatos(df), ""]
    out = C.SAIDA / "tabelas.md"
    out.write_text("\n".join(partes), encoding="utf-8")
    return out


if __name__ == "__main__":
    print(main())
