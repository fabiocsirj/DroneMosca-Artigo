"""Recalcula as tabelas de resultados do artigo e a Tabela S3 do suplemento a partir dos dados arquivados. Não simula nada.

  python scripts/tabelas_artigo.py          # imprime e grava artigo/tabelas/*.csv

O procedimento de cada tabela está na seção S3 do suplemento. Nos dados, `leitura = L3` é a leitura anatômica,
`comparacao = B` é a recalibração individual (sem relação com a rede B) e a família `medida` é a rede D.
"""
import json
from pathlib import Path

import pandas as pd

RAIZ = Path(__file__).resolve().parents[1]
FINAL, EXT = RAIZ / "resultados/interface_fiacao/final", RAIZ / "resultados/generalizacao_soma"
SAIDA = RAIZ / "artigo/tabelas"
CJ = {"hemibrain": "Hemibrain", "malecns": "Male CNS"}
FAM = {"pesos_embaralhados": "Embaralhamento global", "religado_graus": "Religação por graus",
       "embaralhado_blocos": "Embaralhamento em blocos", "religado_blocos": "Religação em blocos"}
UNI = {"uniforme_global": "Uniforme global", "uniforme_blocos": "Uniforme por par de tipos"}
SEMENTES_INTERVENCAO = range(19621, 19641)
LEITURAS = {"L3": "Leitura anatômica", "linear_otimo": "Decodificador livre"}


def composicao() -> pd.DataFrame:
    r = []
    for c, nome in CJ.items():
        n = pd.read_csv(RAIZ / f"data/processed/cx_{c}_lim5/neuronios.csv").set_index("root_id")["tipo"]
        n = n[n.isin(["PFNd", "PFNv", "hDeltaB"])]
        a = pd.read_csv(RAIZ / f"data/processed/cx_{c}_lim5/arestas.csv")
        a = a[a["pre_pt_root_id"].isin(n.index) & a["post_pt_root_id"].isin(n.index)]
        ph = a["pre_pt_root_id"].map(n).str.startswith("PFN") & (a["post_pt_root_id"].map(n) == "hDeltaB")
        r.append({"conjunto": nome, **n.value_counts()[["PFNd", "PFNv", "hDeltaB"]], "neuronios": len(n), "arestas": len(a), "PFN_hDeltaB": int(ph.sum())})
    return pd.DataFrame(r)


def principal() -> pd.DataFrame:
    d = pd.read_csv(FINAL / "regime.csv.gz")
    return d[(d["comparacao"] == "B") & (d["leitura"] == "L3")]


def erros(d: pd.DataFrame) -> pd.DataFrame:
    e = pd.read_csv(RAIZ / "resultados/interface_fiacao/etapa2_leituras.csv")
    e = e[(e["leitura"] == "L3") & (e["tipo"] == "interface_fixa")]
    dec = json.loads((FINAL / "decisao_estagio1_regime.json").read_text(encoding="utf-8"))["decisoes"]   # IC95% registrados
    r = []
    for c, nome in CJ.items():
        x = d[d["conjunto"] == c]
        med = x[x["familia"] == "medida"].iloc[0]
        r.append({"conjunto": nome, "rede": "D", "frontal": med["erro_cruzeiro"], "multidirecional": med["erro_geral"]})
        for f, rot in FAM.items():
            z = {"conjunto": nome, "rede": rot}
            for m, k in (("erro_cruzeiro", "frontal"), ("erro_geral", "multidirecional")):
                q = dec[m]["por_conjunto"][c][f]
                v = x.loc[x["familia"] == f, m].fillna(100).median()
                assert abs(v - med[m] - q["ganho"]) < 1e-5, "a decisão registrada não corresponde aos dados"
                z |= {k: v, f"ganho_{k}": v - med[m], f"ic_{k}_inf": q["ic95"][0], f"ic_{k}_sup": q["ic95"][1]}
            r.append(z)
        for n in "BA":
            q = e[(e["conjunto"] == c) & (e["nivel"] == n)]
            r.append({"conjunto": nome, "rede": n, "frontal": q["erro_cruzeiro"].iloc[0], "multidirecional": q["erro_geral"].iloc[0]})
    return pd.DataFrame(r)


def decodificador() -> pd.DataFrame:
    d, r = pd.read_csv(FINAL / "decodificador.csv.gz"), []
    for (dec, rui), x in d[d["decodificador"].isin(LEITURAS)].groupby(["decodificador", "ruido_rel"]):
        z = {"leitura": LEITURAS[dec], "ruido": rui}
        for m, k in (("erro_cruzeiro", "frontal"), ("erro_geral", "multidirecional")):
            med = x[x["familia"] == "medida"].set_index("conjunto")[m]
            nul = x[x["familia"].isin(FAM)]
            q = nul.groupby(["conjunto", "familia"])[m].median()
            z |= {f"D_{k}_{c}": med[c] for c in CJ} | {f"mediana_{k}_min": q.min(), f"mediana_{k}_max": q.max()}
            z |= {f"iguais_ou_menores_{k}_{c}": int((nul.loc[nul["conjunto"] == c, m] <= med[c]).sum()) for c in CJ}
        r.append(z)
    return pd.DataFrame(r)


def rapidez(d: pd.DataFrame) -> pd.DataFrame:
    cs, r = ["erro_geral", "angulo_geral", "magnitude_geral", "magnitude_frente", "magnitude_tras"], []
    for f, rot in {"medida": "D", **UNI}.items():
        x = d[d["familia"] == f].set_index("conjunto")
        r.append({"rede": rot, **{f"{c}_{k}": x.loc[k, c] for c in cs for k in CJ}})
    for rot, fs in (("Embaralhamentos", ["pesos_embaralhados", "embaralhado_blocos"]), ("Religações", ["religado_graus", "religado_blocos"])):
        q = d[d["familia"].isin(fs)].groupby(["conjunto", "familia"])[cs].median()
        r.append({"rede": rot, **{f"{c}_{k}": v for c in cs for k, v in (("min", q[c].min()), ("max", q[c].max()))}})
    return pd.DataFrame(r)


def intervencoes() -> pd.DataFrame:
    t = pd.read_csv(EXT / "tabela_M2_M3_intervencoes.csv").set_index(["conjunto", "manipulacao"])
    d = pd.read_csv(EXT / "regime.csv.gz")
    d = d[(d["leitura"] == "L3") & d["semente"].isin(SEMENTES_INTERVENCAO)]
    r = []
    for c, nome in CJ.items():
        e, i = t.loc[(c, "embaralhar_PFN_hdb")], t.loc[(c, "transplante_PFN_hdb")]
        z = {"conjunto": nome, "D": e["erro_cruzeiro_D"], "bloco_embaralhado": e["erro_cruzeiro_mediana"],
             "religado": i["erro_cruzeiro_nulo_sem_manipulacao"], "restaurado": i["erro_cruzeiro_mediana"], "restaurado_multidirecional": i["erro_geral_mediana"]}
        x = d[d["conjunto"] == c].pivot(index="semente", columns="familia", values=["erro_cruzeiro", "erro_geral"])
        for m, k in (("erro_cruzeiro", "frontal"), ("erro_geral", "multidirecional")):
            for man, s in (("transplante_PFN_hdb", "restaurar"), ("totais_hdb_iguais", "igualar_totais")):
                v = (x[m]["religado_graus"] - x[m][man]).dropna()
                z |= {f"{s}_reducao_{k}": v.median(), f"{s}_melhoraram_{k}": int((v > 0).sum()), f"{s}_n_{k}": len(v)}
        r.append(z)
    return pd.DataFrame(r)


def limite(d: pd.DataFrame) -> pd.DataFrame:
    x = d[d["familia"].isin(["medida", *UNI]) & d["conjunto"].isin(CJ)]
    return pd.DataFrame({"conjunto": x["conjunto"].map(CJ), "rede": x["familia"].map({"medida": "D", **UNI}), "razao_media": x["magnitude_tras"],
                         "limite_inferior": 100 * (x["magnitude_tras"] - 1).abs(), "erro_observado": x["erro_tras"], "erro_angular": x["angulo_tras"]})


def main() -> None:
    d = principal()
    SAIDA.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    for nome, t in (("tabela1_composicao", composicao()), ("tabela2_erros", erros(d)), ("tabela3_decodificador", decodificador()),
                    ("tabela4_rapidez", rapidez(d)), ("tabela5_intervencoes", intervencoes()), ("tabelaS3_limite", limite(d))):
        t.to_csv(SAIDA / f"{nome}.csv", index=False, float_format="%.6g")
        print(f"\n== {nome}\n{t.round(3).T.to_string(header=False)}" if len(t.columns) > 9 else f"\n== {nome}\n{t.round(3).to_string(index=False)}")


if __name__ == "__main__":
    main()
