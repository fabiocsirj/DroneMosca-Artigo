"""Tabelas e figuras da generalização da soma vetorial, a partir dos dados gravados (escrito antes dos resultados finais).

  python scripts/generalizacao_soma_tabelas.py [--pasta resultados/generalizacao_soma]

M (propriedades da fiação) é exploratório: as tabelas M1–M3 saem daqui, sem decisão.
"""
import argparse
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.stats  # noqa: E402
import yaml  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
CFG = yaml.safe_load((RAIZ / "config/generalizacao_soma.yaml").read_text(encoding="utf-8"))
FAM, UNI, MET = CFG["G"]["familias"], CFG["G"]["uniformes"], CFG["metricas"]
CJS = ["flywire", "hemibrain", "malecns"]
NOME = {"flywire": "FlyWire v783", "hemibrain": "Hemibrain v1.2", "malecns": "Male CNS v0.9", "pesos_embaralhados": "embaralhado", "religado_graus": "religado (graus)",
        "embaralhado_blocos": "embaralhado em blocos", "religado_blocos": "religado em blocos", "erro_cruzeiro": "voo frontal", "erro_geral": "todas as direções"}
AZUL, LARANJA, AQUA, CINZA, TEXTO = "#257de0", "#f47230", "#00b894", "#9c9c9c", "#191919"     # paleta de referência (slots 1–3) e neutros
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#666666", "axes.labelcolor": TEXTO,
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True})


def ler(pasta: Path) -> tuple:
    d = pd.read_csv(pasta / "regime.csv.gz", low_memory=False)
    for k in ("controle", "relato", "mecanismo"):
        if k not in d:
            d[k] = np.nan
    d["rep"] = d["controle"].astype(str).eq("reproducao")
    d["mec"] = d["mecanismo"].fillna(False).astype(bool)
    d["rel"] = d["relato"].fillna(False).astype(bool)
    infos = json.loads(gzip.decompress((pasta / "fiacoes.json.gz").read_bytes()))
    return d, infos, json.loads((pasta / "decisao_regime.json").read_text(encoding="utf-8"))


def sel(d: pd.DataFrame, le: str = "L3", celula: str = "propria") -> pd.DataFrame:
    return d[(d["leitura"] == le) & (d["celula"] == celula) & (d["nivel"] == "D") & ~d["rep"]].fillna({m: 100.0 for m in MET})


def f(x: float, n: int = 1) -> str:
    return f"{x:.{n}f}".replace(".", ",")


def tab_estagio1(r: dict, rotulo: dict) -> list:
    out = []
    for cj, x in r["por_conjunto"].items():
        for fam, y in x.items():
            out.append({**rotulo, "conjunto": cj, "familia": fam, "D": y["D"], "mediana_nulos": y["mediana_nulos"], "ganho": y["ganho"], "ic95_lo": y["ic95"][0], "ic95_hi": y["ic95"][1],
                        "nulos_ate_D": y["nulos_ate_D"], "n": y["n"], "p_holm": y["p_holm"], "classe": y["classe"], "decisao": r["decisao"][fam]})
    return out


def tabelas(pasta: Path) -> dict:
    d, infos, dec = ler(pasta)
    D = dec["decisoes"]
    T = {}
    T["G_regime"] = pd.DataFrame([y for m in MET for y in tab_estagio1(D["G"][m], {"metrica": m})])
    T["L_leituras"] = pd.DataFrame([y for le, v in D["L"].items() for m in MET for y in tab_estagio1(v[m], {"leitura": le, "metrica": m})] +
                                   [y for le, v in D["L_relato_flywire"].items() for m in MET for y in tab_estagio1(v[m], {"leitura": le, "metrica": m, "relato": True})])
    T["P"] = pd.DataFrame([{"pergunta": "P1", "metrica": m, "conjunto": cj, "familia": fam, **{k: (v if not isinstance(v, list) else ";".join(f(z, 3) for z in v)) for k, v in y.items()},
                            "decisao": D["P"]["P1"][m]["decisao"][fam]} for m in MET for cj, x in D["P"]["P1"][m]["por_conjunto"].items() for fam, y in x.items()] +
                          [{"pergunta": "P2", "metrica": m, "conjunto": cj, **{k: (v if not isinstance(v, list) else ";".join(f(z, 3) for z in v)) for k, v in y.items()},
                            "decisao": D["P"]["P2"][m]["decisao"]} for m in MET for cj, y in D["P"]["P2"][m]["por_conjunto"].items()])
    # todas as variantes de perturbação, inclusive as de relato
    x3 = sel(d)
    pt = x3[x3["familia"] == "perturbada"]
    ref = x3[x3["familia"] == "medida"].set_index("conjunto")
    nul = x3[x3["familia"].isin(FAM) & ~x3["mec"]]
    lin = []
    for (cj, a, fo), g in pt.groupby(["conjunto", "amplitude", "forma"]):
        for m in MET:
            v, n = g[m].to_numpy(), nul.loc[nul["conjunto"] == cj, m].to_numpy()
            lin.append({"conjunto": cj, "amplitude": a, "forma": fo, "metrica": m, "n": len(v), "D": ref.loc[cj, m], "mediana": np.median(v), "q05": np.quantile(v, 0.05),
                        "q95": np.quantile(v, 0.95), "max": v.max(), "melhor_nulo": n.min(), "fracao_abaixo_do_melhor_nulo": float((v < n.min()).mean()),
                        "fracao_ate_D_mais_1": float((v <= ref.loc[cj, m] + 1).mean())})
    T["P_variantes"] = pd.DataFrame(lin)
    # leituras em D e relatos de ruído
    lin = []
    for cj in CJS:
        for le in ("L3", "LW", "LF"):
            for cel in ("propria", "de_L3"):
                y = d[(d["conjunto"] == cj) & (d["familia"] == "medida") & (d["leitura"] == le) & (d["celula"] == cel) & ~d["rep"]]
                if len(y):
                    y = y.iloc[0]
                    lin.append({"conjunto": cj, "leitura": le, "celula": cel, **{k: y.get(k, np.nan) for k in ("fracao", "alvo", "J_m", *MET, "erro_cruzeiro_ruido_0.01", "erro_geral_ruido_0.01",
                                                                                                              "erro_cruzeiro_ruido_0.05", "erro_geral_ruido_0.05")}})
    T["L_em_D"] = pd.DataFrame(lin)
    # nulos iguais ou melhores que D com ruído e com o linear ótimo (relato)
    lin = []
    for cj in CJS:
        x = d[(d["conjunto"] == cj) & (d["nivel"] == "D") & ~d["rep"] & ~d["mec"] & d["familia"].isin(["medida", *FAM])]
        for le in ("L3", "LW", "LF", "LO_0.0", "LO_0.01", "LO_0.05"):
            for cel in ("propria", "de_L3"):
                y = x[(x["leitura"] == le) & (x["celula"] == cel)]
                if not len(y) or not (y["familia"] == "medida").any():
                    continue
                for col in [c for c in y.columns if c.startswith(("erro_cruzeiro", "erro_geral")) and not c.endswith(("_max",)) and y[c].notna().any()]:
                    if col not in ("erro_cruzeiro", "erro_geral") and "ruido" not in col:
                        continue
                    dv = float(y.loc[y["familia"] == "medida", col].iloc[0])
                    yy = y[y["familia"] != "medida"][col].fillna(100.0)
                    lin.append({"conjunto": cj, "leitura": le, "celula": cel, "medida": col, "D": dv, "mediana_nulos": yy.median(), "nulos_ate_D": int((yy <= dv).sum()), "n": len(yy)})
    T["L_ruido_relato"] = pd.DataFrame(lin)
    # M1: associações
    props = ["alinhamento_PFNd", "alinhamento_PFNv", "cv_total_por_hdb", "alinhamento_fase_fiacao", "fracao_arestas_originais", "peso_PFN_PFN_rel", "peso_hdb_rec_rel"]
    pr = pd.DataFrame([{**{k: i[k] for k in ("conjunto", "familia", "semente")}, "amplitude": i.get("amplitude"), **i["propriedades"]} for i in infos if i["propriedades"] and i.get("controle") != "reproducao" and i["nivel"] == "D"])
    x = sel(d).merge(pr, on=["conjunto", "familia", "semente"], how="inner", suffixes=("", "_p"))
    lin, rng = [], np.random.default_rng(CFG["semente_bootstrap"])
    for grupo, g in (("nulos", x[x["familia"].isin(FAM) & ~x["mec"]]), ("perturbados_030", x[(x["familia"] == "perturbada") & (x["amplitude"] == 0.3) & (x["forma"] == "aresta")])):
        for cj in CJS:
            gg = g[g["conjunto"] == cj]
            if len(gg) < 10:
                continue
            for m in MET:
                for p in props:
                    a, b = gg[p].to_numpy(float), gg[m].to_numpy(float)
                    if np.ptp(a) == 0:
                        continue
                    rho = scipy.stats.spearmanr(a, b).statistic
                    bs = [scipy.stats.spearmanr(a[i], b[i]).statistic for i in (rng.integers(0, len(a), len(a)) for _ in range(500))]
                    lin.append({"grupo": grupo, "conjunto": cj, "metrica": m, "propriedade": p, "n": len(a), "rho": rho, "ic95_lo": np.nanquantile(bs, 0.025), "ic95_hi": np.nanquantile(bs, 0.975)})
    T["M1_associacoes"] = pd.DataFrame(lin)
    T["M_propriedades_D"] = pr[pr["familia"] == "medida"]
    # M2 e M3: intervenções
    lin = []
    for cj in CJS:
        y = x3[x3["conjunto"] == cj]
        dv = y[y["familia"] == "medida"].iloc[0]
        for fam in sorted(y["familia"].unique()):
            if not fam.startswith(("embaralhar_", "uniformizar_")):
                continue
            g = y[y["familia"] == fam]
            lin.append({"conjunto": cj, "manipulacao": fam, "n": len(g), **{f"{m}_D": dv[m] for m in MET}, **{f"{m}_mediana": g[m].median() for m in MET},
                        **{f"{m}_q25": g[m].quantile(0.25) for m in MET}, **{f"{m}_q75": g[m].quantile(0.75) for m in MET}})
        base = y[(y["familia"] == "religado_graus") & y["mec"]].set_index("semente")
        for fam in ("transplante_PFN_hdb", "totais_hdb_iguais"):
            g = y[y["familia"] == fam].set_index("semente")
            if not len(g):
                continue
            k = g.index.intersection(base.index)
            lin.append({"conjunto": cj, "manipulacao": fam, "n": len(k), **{f"{m}_D": dv[m] for m in MET}, **{f"{m}_mediana": g.loc[k, m].median() for m in MET},
                        **{f"{m}_nulo_sem_manipulacao": base.loc[k, m].median() for m in MET},
                        **{f"{m}_melhora_pareada_mediana": float(np.median(base.loc[k, m] - g.loc[k, m])) for m in MET},
                        **{f"{m}_fracao_melhora": float((g.loc[k, m] < base.loc[k, m]).mean()) for m in MET}})
    T["M2_M3_intervencoes"] = pd.DataFrame(lin)
    # FlyWire: A, B e uniformes no regime (relato), falhas e controles
    y = d[(d["conjunto"] == "flywire") & (d["leitura"] == "L3") & (d["celula"] == "propria") & (d["familia"].isin(["medida", "nivel_A", "nivel_B", *UNI]))]
    T["G_modelos_regime"] = y[["familia", "nivel", *MET, "erro_frente", "erro_lateral", "erro_tras", "fracao", "alvo", "repouso_m_s"]]
    falhas = []
    for cj in CJS:
        z = sel(d)
        z = z[(z["conjunto"] == cj) & z["familia"].isin(FAM) & ~z["mec"]]
        falhas.append({"conjunto": cj, "nulos": len(z), "sem_calibracao": int((~z["calibrou"].astype(bool)).sum()), "sem_folga": int((~z["atingiu_folga"].fillna(True).astype(bool)).sum()),
                       "biestaveis": int(z["biestavel"].fillna(False).astype(bool).sum()), "saturados": int((z["saturados_grade"].fillna(0) > 0).sum())})
    T["falhas"] = pd.DataFrame(falhas)
    T["controles"] = pd.DataFrame([{**{k: i[k] for k in ("conjunto", "familia", "nivel")}, **i["controles"]} for i in infos if i["controles"]])
    if (pasta / "decisao_missoes.json").exists():
        dm = json.loads((pasta / "decisao_missoes.json").read_text(encoding="utf-8"))["decisoes"]
        T["G_missoes_F"] = pd.DataFrame([{"chave": k, **{a: (b if not isinstance(b, list) else ";".join(f(z, 3) for z in b)) for a, b in v.items()}} for k, v in dm["F"].items()])
        T["G_missoes_relato"] = pd.DataFrame([{"comparacao": k, "metrica": m, "media": v["media"], "ic95": ";".join(f(z, 3) for z in v["ic95"]), "classe_a_melhor": v["classe_a_melhor"]}
                                              for k, x in dm["relato"].items() for m, v in x.items()])
        T["G_missoes_medias"] = pd.DataFrame(dm["medias"])
    for k, v in T.items():
        v.to_csv(pasta / f"tabela_{k}.csv", index=False, float_format="%.4g")
    return T


# ------------------------------------------------------------------------------------------------ figuras (imagem estática: rótulos diretos, cinza para nulos)
def fig_regime(pasta: Path, d: pd.DataFrame, le: str, nome: str) -> None:
    x = sel(d, le)
    fig, ax = plt.subplots(2, 3, figsize=(10, 5.6), sharey="row")
    for j, cj in enumerate(CJS):
        y = x[(x["conjunto"] == cj) & ~x["mec"]]
        for i, m in enumerate(MET):
            a = ax[i, j]
            for k, fam in enumerate(FAM):
                v = y.loc[y["familia"] == fam, m].to_numpy()
                a.scatter(k + np.random.default_rng(k).uniform(-0.25, 0.25, len(v)), v, s=8, color=CINZA, alpha=0.55, linewidths=0)
                a.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color="#666666", lw=1.5)
            dv = float(y.loc[y["familia"] == "medida", m].iloc[0])
            a.axhline(dv, color=AZUL, lw=2)
            a.text(3.45, dv, f"D {f(dv)}", color=TEXTO, va="bottom", ha="right", fontsize=8)
            a.set_yscale("log")
            a.set_xticks(range(len(FAM)), [NOME[z].replace(" em ", "\nem ") for z in FAM], fontsize=7)
            if i == 0:
                a.set_title(NOME[cj])
            if j == 0:
                a.set_ylabel(f"erro, {NOME[m]} (m/100 m)")
    fig.suptitle(f"Fiação medida D (linha azul) contra fiações nulas recalibradas (pontos cinza), leitura {le}", fontsize=10)
    fig.tight_layout()
    fig.savefig(pasta / nome, dpi=150)
    plt.close(fig)


def fig_perturbacao(pasta: Path, d: pd.DataFrame) -> None:
    x = sel(d)
    fig, ax = plt.subplots(2, 3, figsize=(10, 5.4), sharey="row")
    for j, cj in enumerate(CJS):
        y = x[x["conjunto"] == cj]
        for i, m in enumerate(MET):
            a = ax[i, j]
            grupos = [("±15%", y[(y["familia"] == "perturbada") & (y["amplitude"] == 0.15)], LARANJA), ("±30%", y[(y["familia"] == "perturbada") & (y["amplitude"] == 0.3) & (y["forma"] == "aresta")], AZUL),
                      ("±50%", y[(y["familia"] == "perturbada") & (y["amplitude"] == 0.5)], AQUA), ("±30% bloco", y[(y["familia"] == "perturbada") & (y["forma"] == "bloco")], CINZA),
                      ("nulos", y[y["familia"].isin(FAM) & ~y["mec"]], CINZA)]
            for k, (rot, g, cor) in enumerate(grupos):
                v = g[m].to_numpy()
                if not len(v):
                    continue
                a.scatter(k + np.random.default_rng(k).uniform(-0.25, 0.25, len(v)), v, s=8, color=cor, alpha=0.6 if rot != "nulos" else 0.3, linewidths=0)
                a.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color=TEXTO, lw=1.2)
            dv = float(y.loc[y["familia"] == "medida", m].iloc[0])
            a.axhline(dv, color=TEXTO, lw=1, ls="--")
            a.set_yscale("log")
            a.set_xticks(range(len(grupos)), [g[0] for g in grupos], fontsize=7)
            if i == 0:
                a.set_title(NOME[cj])
            if j == 0:
                a.set_ylabel(f"erro, {NOME[m]} (m/100 m)")
    fig.suptitle("D com pesos perturbados, recalibrado (tracejado: D medido)", fontsize=10)
    fig.tight_layout()
    fig.savefig(pasta / "fig_perturbacao.png", dpi=150)
    plt.close(fig)


def fig_blocos(pasta: Path, T: dict) -> None:
    x = T["M2_M3_intervencoes"]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    for i, m in enumerate(MET):
        a = ax[i]
        for j, cj in enumerate(CJS):
            y = x[x["conjunto"] == cj].reset_index(drop=True)
            k = np.arange(len(y)) + j * 0.27 - 0.27
            a.barh(k, y[f"{m}_mediana"], height=0.25, color=[AZUL, LARANJA, AQUA][j], label=NOME[cj], edgecolor="white", linewidth=1)
            a.axvline(float(y[f"{m}_D"].iloc[0]), color=[AZUL, LARANJA, AQUA][j], lw=1, ls="--")
        a.set_yticks(range(len(y)), [z.replace("_", " ") for z in y["manipulacao"]], fontsize=7)
        a.set_xscale("log")
        a.set_xlabel(f"erro mediano, {NOME[m]} (m/100 m)")
    ax[0].legend(fontsize=7, frameon=False)
    fig.suptitle("M (exploratório): manipular um bloco de D, ou devolver o bloco medido a religados (tracejado: D)", fontsize=10)
    fig.tight_layout()
    fig.savefig(pasta / "fig_mecanismo.png", dpi=150)
    plt.close(fig)


def figuras(pasta: Path, T: dict) -> None:
    d = ler(pasta)[0]
    fig_regime(pasta, d, "L3", "fig_regime_L3.png")
    fig_regime(pasta, d, "LW", "fig_regime_LW.png")
    fig_regime(pasta, d, "LF", "fig_regime_LF.png")
    fig_perturbacao(pasta, d)
    fig_blocos(pasta, T)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pasta", type=Path, default=RAIZ / CFG["saida"])
    a_ = ap.parse_args()
    T_ = tabelas(a_.pasta)
    figuras(a_.pasta, T_)
    print("tabelas:", ", ".join(T_))
