"""Camada 2, sub-etapa 2.5: calibração justa e comparação (conectoma × nulos do anel × controle).

Para cada modelo:
  1) avalia os MESMOS candidatos (calibracao.amostrar_candidatos) no conjunto de CALIBRAÇÃO;
  2) escolhe o melhor pelo escore lexicográfico congelado (empate -> menor índice);
  3) avalia esse candidato UMA vez no conjunto de AVALIAÇÃO (ângulos e omegas reservados).
Depois compara: em que posição o conectoma fica na distribuição dos nulos, por família de nulo.

Saídas em resultados/camada2/etapa2_5/:
  {modelo}/calibracao.csv        — todos os candidatos com escore e métricas principais
  {modelo}/avaliacao/...         — métricas, exemplo, figuras e metadados (via etapa2_bussola.salvar)
  resumo.csv, resumo.json, comparacao.png/pdf

Uso (na raiz do projeto):  python src/camada2/calibrar_comparar.py [--processos 8] [--limite-modelos N]
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import calibracao
import etapa2_bussola as e2

RAIZ = Path(__file__).resolve().parents[2]
SAIDA = RAIZ / "resultados" / "camada2" / "etapa2_5"
PASTA_NULOS = RAIZ / "data" / "processed" / e2.CONFIG["circuito"] / "nulos_anel"


def lista_modelos() -> list[dict]:
    modelos = [{"id": "conectoma", "familia": "conectoma", "tipo": "conectoma", "arestas": None},
               {"id": "controle", "familia": "controle", "tipo": "controle", "arestas": None}]
    for fam in sorted(p.name for p in PASTA_NULOS.iterdir() if p.is_dir()):
        for sem in sorted((PASTA_NULOS / fam).glob("semente_*"), key=lambda q: int(q.name.split("_")[1])):
            modelos.append({"id": f"{fam}/{sem.name}", "familia": fam, "tipo": "conectoma",
                            "arestas": str(sem / "arestas.csv")})
    return modelos


def rodar_modelo(modelo: dict) -> dict:
    circ = e2.carregar_modelo(modelo["tipo"], arestas_csv=modelo["arestas"])
    linhas, melhor, melhor_escore = [], None, None
    for cand in calibracao.amostrar_candidatos(e2.CONFIG):
        aval = e2.avaliar(circ, cand, "calibracao")
        esc = tuple(aval["escore"])
        r1 = aval["p1"]["resumo"]
        r2 = aval["p2"]["resumo"] if aval["p2"] else {}
        linhas.append({**{k: cand[k] for k in ("indice", "estrato", *e2.CONFIG["calibracao"]["espaco"])},
                       "escore_1": esc[0], "escore_2": esc[1], "escore_3": esc[2],
                       "p1_manteve": r1["fracao_angulos_manteve"], "p1_formou": r1["fracao_angulos_formou"],
                       "p2_valida": r2.get("resposta_valida", False), "p2_r2": r2.get("r2_linear", np.nan),
                       "p2_ganho": r2.get("ganho_graus_por_s_por_omega", np.nan)})
        if melhor_escore is None or esc > melhor_escore:   # estritamente maior: empate fica no menor índice
            melhor, melhor_escore = cand, esc
    destino = SAIDA / modelo["id"]
    destino.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(linhas).to_csv(destino / "calibracao.csv", index=False)

    aval = e2.avaliar(circ, melhor, "avaliacao", sempre_p2=True)
    e2.salvar(modelo["id"], circ, melhor, aval, raiz=SAIDA)
    r1, r2 = aval["p1"]["resumo"], aval["p2"]["resumo"]
    return {"modelo": modelo["id"], "familia": modelo["familia"], "indice_melhor": melhor["indice"],
            "estrato_melhor": melhor["estrato"], "calib_escore_1": melhor_escore[0], "calib_escore_2": melhor_escore[1],
            "calib_n_candidatos_com_pico": int(sum(l["p1_manteve"] > 0 for l in linhas)),
            "aval_p1_manteve": r1["fracao_angulos_manteve"], "aval_p1_deriva": r1["deriva_mediana_abs_graus_por_s"],
            "aval_p1_duracao_continua_s": r1["duracao_continua_mediana_s"],
            "aval_p2_valida": r2["resposta_valida"], "aval_p2_manteve": r2["fracao_omegas_manteve_pico"],
            "aval_p2_r2": r2["r2_linear"], "aval_p2_ganho": r2["ganho_graus_por_s_por_omega"],
            "aval_escore_1": aval["escore"][0], "aval_escore_2": aval["escore"][1],
            **{f"param_{k}": melhor[k] for k in e2.CONFIG["calibracao"]["espaco"]}}


def comparar(res: pd.DataFrame) -> dict:
    """Posição do conectoma entre os nulos: fração de nulos com escore de avaliação >= o do conectoma."""
    con = res[res["modelo"] == "conectoma"].iloc[0]
    out = {}
    for fam, g in res[~res["familia"].isin(["conectoma", "controle"])].groupby("familia"):
        d = {}
        for m in ("aval_escore_1", "aval_escore_2", "aval_p1_duracao_continua_s"):
            d[m] = {"conectoma": float(con[m]), "nulos_mediana": float(g[m].median()),
                    "fracao_nulos_maior_ou_igual": float((g[m] >= con[m]).mean()),
                    "fracao_nulos_estritamente_maior": float((g[m] > con[m]).mean()), "n_nulos": int(len(g))}
        out[fam] = d
    return out


def figura(res: pd.DataFrame) -> None:
    metricas = [("aval_escore_1", "P1: fração de ângulos com pico mantido"),
                ("aval_escore_2", "P2: rotação válida × manteve × R²"),
                ("aval_p1_duracao_continua_s", "P1: duração contínua mediana do pico (s)")]
    fams = sorted(set(res["familia"]) - {"conectoma", "controle"})
    fig, axs = plt.subplots(1, len(metricas), figsize=(5 * len(metricas), 4))
    for ax, (m, rot) in zip(axs, metricas):
        for k, fam in enumerate(fams):
            v = res.loc[res["familia"] == fam, m].to_numpy()
            ax.scatter(np.full(len(v), k) + np.linspace(-0.15, 0.15, len(v)), v, s=14, color="#898781", label="nulos" if k == 0 else None)
        for nome, cor, x in (("conectoma", "#eb6834", len(fams)), ("controle", "#2a78d6", len(fams) + 1)):
            ax.scatter([x], res.loc[res["modelo"] == nome, m], s=60, color=cor, marker="D", label=nome)
        ax.set_xticks(range(len(fams) + 2), [f.replace("_", "\n") for f in fams] + ["conectoma", "controle\npositivo"], fontsize=8)
        ax.set_title(rot, fontsize=10)
    axs[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Etapa 2.5 — avaliação nos conjuntos reservados (cada modelo com o melhor dos mesmos candidatos)")
    fig.tight_layout()
    for fmt in ("png", "pdf"):
        fig.savefig(SAIDA / f"comparacao.{fmt}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--processos", type=int, default=8)
    ap.add_argument("--limite-modelos", type=int, default=None, help="só para teste rápido")
    args = ap.parse_args()
    modelos = lista_modelos()[: args.limite_modelos]
    SAIDA.mkdir(parents=True, exist_ok=True)
    inicio = datetime.now(timezone.utc)
    print(f"{len(modelos)} modelos x {e2.CONFIG['calibracao']['orcamento']} candidatos; {args.processos} processos")
    resultados = []
    with ProcessPoolExecutor(max_workers=args.processos) as ex:
        futuros = {ex.submit(rodar_modelo, m): m["id"] for m in modelos}
        for f in as_completed(futuros):
            r = f.result()
            resultados.append(r)
            print(f"  [{len(resultados)}/{len(modelos)}] {r['modelo']}: calib {r['calib_escore_1']:.2f}/{r['calib_escore_2']:.2f} "
                  f"({r['calib_n_candidatos_com_pico']} cand. c/ pico) -> aval P1 {r['aval_p1_manteve']:.2f}, "
                  f"P2 válida {r['aval_p2_valida']}", flush=True)
    res = pd.DataFrame(resultados).sort_values("modelo")
    res.to_csv(SAIDA / "resumo.csv", index=False)
    resumo = {"gerado_em": datetime.now(timezone.utc).isoformat(), "duracao_s": (datetime.now(timezone.utc) - inicio).total_seconds(),
              "commit_git": e2.commit_git(), "config_etapa2": e2.CONFIG, "n_modelos": len(modelos),
              "comparacao": comparar(res) if "conectoma" in set(res["modelo"]) and len(res) > 2 else None}
    (SAIDA / "resumo.json").write_text(json.dumps(resumo, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    if resumo["comparacao"]:
        figura(res)
    print(f"Resumo em {SAIDA}")


if __name__ == "__main__":
    main()
