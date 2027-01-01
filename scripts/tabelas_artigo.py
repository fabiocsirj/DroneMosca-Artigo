"""Recalcula as Tabelas 2 a 9 do artigo e a Tabela S3 do suplemento a partir dos dados arquivados. Não simula nada.

  python scripts/tabelas_artigo.py          # imprime e grava artigo/tabelas/*.csv

O procedimento das Tabelas 2 a 6 e S3 está na seção S3 do suplemento, e o das Tabelas 7, 8 e 9, nas seções S9, S10 e S11. Nos dados,
`leitura = L3` é a leitura anatômica, `comparacao = B` é a recalibração individual (sem relação com a rede B) e a família
`medida` é a rede D.

Nas Tabelas 3, 7, 8 e 9, os valores pontuais (erro de D, medianas, ganhos, contagens e frações) são recalculados a partir dos erros
por rede e conferidos com as decisões registradas. Os IC95%, os valores-p de Holm e as classes vêm das decisões registradas, pois
dependem de reamostragens já feitas.
"""
import json
import math
from pathlib import Path

import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[1]
FINAL, EXT = RAIZ / "resultados/interface_fiacao/final", RAIZ / "resultados/generalizacao_soma"
CALIB, ANG = RAIZ / "resultados/calibracao_direcional", RAIZ / "resultados/controle_fase"
TON = RAIZ / "resultados/limite_tonica"
SAIDA = RAIZ / "artigo/tabelas"
CJ = {"hemibrain": "Hemibrain", "malecns": "Male CNS"}
FAM = {"pesos_embaralhados": "Embaralhamento global", "religado_graus": "Religação por graus",
       "embaralhado_blocos": "Embaralhamento em blocos", "religado_blocos": "Religação em blocos"}
UNI = {"uniforme_global": "Uniforme global", "uniforme_blocos": "Uniforme por par de tipos"}
SEMENTES_INTERVENCAO = range(19621, 19641)
LEITURAS = {"L3": "Leitura anatômica", "linear_otimo": "Decodificador livre"}
METRICAS = {"erro_geral": "Grade multidirecional", "erro_cruzeiro": "Cruzeiro frontal"}
OBJETIVOS = {"missao": "Original", "equilibrado": "Equilibrado", "relativo": "Relativo"}   # sem as variantes de sensibilidade

def conferir(recalculado: float, registrado: float, o_que: str) -> float:
    """Os CSVs e JSONs registrados guardam cerca de 9 algarismos significativos."""
    if not math.isclose(recalculado, registrado, rel_tol=1e-6, abs_tol=1e-5):
        raise AssertionError(f"{o_que}: recalculado {recalculado!r}, registrado {registrado!r}")
    return recalculado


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


def calibracao() -> pd.DataFrame:
    """Tabela 7: ganhos de D com os objetivos de calibração original, equilibrado e relativo (seção S9)."""
    d = pd.read_csv(CALIB / "redes.csv.gz")
    reg = pd.read_csv(CALIB / "tabela_contrastes.csv").set_index(["objetivo", "metrica", "conjunto", "familia"])

    def erros_de(o, c, f, m):
        return d[(d["objetivo"] == o) & (d["conjunto"] == c) & (d["familia"] == f)].set_index("semente")[m].sort_index()

    r = []
    for o, rot_o in OBJETIVOS.items():
        for m, rot_m in METRICAS.items():
            for c, nome in CJ.items():
                med = conferir(float(erros_de(o, c, "medida", m).iloc[0]), reg.loc[(o, m, c, next(iter(FAM))), "erro_D"], f"D {o} {m} {c}")
                for f, rot in FAM.items():
                    q, x = reg.loc[(o, m, c, f)], erros_de(o, c, f, m)
                    assert len(x) == q["n"] == 200, "faltam redes"
                    z = {"objetivo": rot_o, "metrica": rot_m, "conjunto": nome, "rede": rot, "D": med,
                         "mediana_controles": conferir(x.median(), q["mediana_controles"], f"mediana {o} {m} {c} {f}"),
                         "ganho": conferir(x.median() - med, q["ganho_pp"], f"ganho {o} {m} {c} {f}"), "ic_inf": q["ic95_inf"], "ic_sup": q["ic95_sup"],
                         "iguais_ou_menores": int(conferir(int((x <= med).sum()), q["k"], f"k {o} {m} {c} {f}")), "p_holm": q["p_holm"], "classe": q["classe"]}
                    if o != "missao":   # mudança do ganho em relação ao objetivo original, com as mesmas redes nos dois objetivos
                        x0, d0 = erros_de("missao", c, f, m), float(erros_de("missao", c, "medida", m).iloc[0])
                        assert x0.index.equals(x.index), "as redes dos dois objetivos não são as mesmas"
                        g0 = x0.median() - d0
                        z |= {"mudanca": conferir(z["ganho"] - g0, q["mudanca_pp"], f"mudança {o} {m} {c} {f}"), "mudanca_ic_inf": q["mudanca_inf"],
                              "mudanca_ic_sup": q["mudanca_sup"], "parcela": conferir(z["ganho"] / g0, q["fracao_mantida"], f"parcela {o} {m} {c} {f}"),
                              "parcela_ic_inf": q["fracao_inf"], "parcela_ic_sup": q["fracao_sup"], "classe_mudanca": q["classe_mudanca"]}
                    r.append(z)
    return pd.DataFrame(r)


def controle_angular() -> pd.DataFrame:
    """Tabela 8: contrastes registrados do controle angular de 30° (seção S10). Q1 = angular − D, Q2 = referência − D,
    Q3 = referência − angular e Q4 = Q3/Q2."""
    d = pd.read_csv(ANG / "redes.csv.gz")
    d = d[d["comparacao"] == "B"]
    dec = json.loads((ANG / "decisao.json").read_text(encoding="utf-8"))
    assert all(dec["conferencias"].values()), "conferências registradas não aprovadas"
    r = []
    for m, reg in dec["decisoes"]["principal"].items():      # ordem registrada: cruzeiro frontal e grade multidirecional
        rot_m = METRICAS[m]
        for c, nome in CJ.items():
            x, q = d[d["conjunto"] == c], reg["por_conjunto"][c]
            med = float(x.loc[x["familia"] == "medida", m].iloc[0])
            ang, ref = (x.loc[x["familia"] == f, m] for f in ("angular", "referencia"))
            z = {"metrica": rot_m, "conjunto": nome, "D": conferir(med, q["Q1_D_contra_angular"]["D"], f"D {m} {c}"),
                 "mediana_angular": ang.median(), "mediana_referencia": ref.median()}
            for k, v, s in (("Q1", ang, "Q1_D_contra_angular"), ("Q2", ref, "Q2_D_contra_referencia")):
                assert len(v) == q[s]["n"] == 200, "faltam redes"
                z |= {k: conferir(v.median() - med, q[s]["ganho"], f"{k} {m} {c}"), f"{k}_ic_inf": q[s]["ic95"][0], f"{k}_ic_sup": q[s]["ic95"][1],
                      f"{k}_iguais_ou_menores": int(conferir(int((v <= med).sum()), q[s]["nulos_ate_D"], f"{k} k {m} {c}")),
                      f"{k}_p_holm": q[s]["p_holm"], f"{k}_classe": q[s]["classe"]}
            q3, q4 = q["Q3_referencia_menos_angular"], q["Q4_fracao_explicada"]
            delta = conferir(ref.median() - ang.median(), q3["delta"], f"Q3 {m} {c}")
            z |= {"Q3": delta, "Q3_ic_inf": q3["ic95_delta"][0], "Q3_ic_sup": q3["ic95_delta"][1],
                  "Q3_classe": q3["classe"], "Q4": conferir(delta / z["Q2"], q4["fracao"], f"Q4 {m} {c}"), "Q4_ic_inf": q4["ic95"][0], "Q4_ic_sup": q4["ic95"][1],
                  "leitura": q["leitura"], "leitura_geral": reg["leitura_geral"]}
            r.append(z)
    return pd.DataFrame(r)


def limite_tonica() -> pd.DataFrame:
    """Tabela 9: ganhos de D e resíduo angular com frações tônicas de até 1 (original) e de até 6 (seção S11).

    Uma linha por comparação. As faixas da tabela do artigo são o menor e o maior ganho entre as quatro famílias. No FlyWire, a rede que
    não reproduziu o erro publicado recebe o valor publicado até 1 e, até 6, cada um dos dois extremos do adendo (`cenario`).
    """
    d = pd.read_csv(TON / "redes.csv.gz")
    d = d[d["teto"].isin([1, 6])]
    reg = pd.read_csv(TON / "tabela_contrastes.csv")
    reg["cenario"] = reg["cenario"].fillna("")
    reg = reg.set_index(["grupo", "objetivo", "metrica", "teto", "conjunto", "comparacao", "cenario"]).sort_index()
    dec = json.loads((TON / "decisao_adendo.json").read_text(encoding="utf-8"))
    assert all(dec["conferencias"].values()), "conferências registradas não aprovadas"
    ad = yaml.safe_load((RAIZ / "config/limite_tonica_adendo.yaml").read_text(encoding="utf-8"))
    ex = ad["excecao"]
    pub = pd.read_csv(EXT / "regime.csv.gz", low_memory=False)
    pub = pub[(pub["leitura"] == "L3") & (pub["celula"] == "propria") & (pub["conjunto"] == ex["conjunto"]) & (pub["familia"] == ex["familia"]) & (pub["semente"] == ex["semente"])]
    assert len(pub) == 1, "a rede da exceção deve ter um só valor publicado"

    def erros_de(g, o, c, f, m, t, cen):
        x = d[(d["grupo"] == g) & (d["objetivo"] == o) & (d["conjunto"] == c) & (d["familia"] == f) & (d["teto"] == t)].set_index("semente")[m]
        if (g, o, c, f) == tuple(ex[k] for k in ("grupo", "objetivo", "conjunto", "familia")):
            assert ex["semente"] in x.index, "falta a rede da exceção"
            x.loc[ex["semente"]] = pub[m].iloc[0] if t == 1 else ad["cenarios"][cen]
        return x

    casos = [("principal", o, c, "") for o in OBJETIVOS for c in CJ] + [("flywire", "missao", "flywire", cen) for cen in ad["cenarios"]] + [("angular", "missao", c, "") for c in CJ]
    r = []
    for m, rot_m in METRICAS.items():
        for g, o, c, cen in casos:
            for f, rot in ({"angular": "Controle angular"} if g == "angular" else FAM).items():
                z = {"medida": "residuo_angular" if g == "angular" else "ganho", "objetivo": OBJETIVOS[o], "metrica": rot_m, "conjunto": {**CJ, "flywire": "FlyWire"}[c], "rede": rot, "cenario": cen}
                for t in (1, 6):
                    onde, k = f"{g} {o} {m} {c} {f} {cen} até {t}", f"ate_{t}"
                    q = reg.loc[(g, o, m, t, c, "Q1_D_contra_angular" if g == "angular" else f, cen)]
                    x = erros_de(g, o, c, f, m, t, cen)
                    med = float(erros_de("principal" if g == "angular" else g, o, c, "medida", m, t, cen).iloc[0])
                    assert len(x) == 200, "faltam redes"
                    z |= {f"D_{k}": conferir(med, q["erro_D"], f"D {onde}"), f"mediana_{k}": conferir(x.median(), q["mediana_controles"], f"mediana {onde}"),
                          f"diferenca_{k}": conferir(x.median() - med, q["ganho_pp"], f"diferença {onde}"), f"ic_inf_{k}": q["ic95_inf"], f"ic_sup_{k}": q["ic95_sup"],
                          f"iguais_ou_menores_{k}": int(conferir(int((x <= med).sum()), q["k"], f"k {onde}")), f"p_holm_{k}": q["p_holm"], f"classe_{k}": q["classe"]}
                    if g == "angular":     # parcela da vantagem sobre a referência preservada pelo controle angular (Q4)
                        ref, q4 = erros_de(g, o, c, "referencia", m, t, cen).median(), dec["decisoes"][f"{g}|{o}|{m}"]["tetos"][f"{t}.0"][c]["Q4_fracao_explicada"]
                        z |= {f"parcela_{k}": conferir((ref - x.median()) / (ref - med), q4["fracao"], f"parcela {onde}"), f"parcela_ic_inf_{k}": q4["ic95"][0], f"parcela_ic_sup_{k}": q4["ic95"][1]}
                r.append(z)
    return pd.DataFrame(r)


def main() -> None:
    d = principal()
    SAIDA.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    for nome, t in (("tabela2_composicao", composicao()), ("tabela3_erros", erros(d)), ("tabela4_decodificador", decodificador()),
                    ("tabela5_rapidez", rapidez(d)), ("tabela6_intervencoes", intervencoes()), ("tabelaS3_limite", limite(d)),
                    ("tabela7_calibracao", calibracao()), ("tabela8_controle_angular", controle_angular()),
                    ("tabela9_limite_tonica", limite_tonica())):
        t.to_csv(SAIDA / f"{nome}.csv", index=False, float_format="%.6g")
        transpor = len(t.columns) > 9 and len(t) <= 14    # tabelas largas e curtas ficam mais legíveis transpostas
        print(f"\n== {nome}\n{t.round(3).T.to_string(header=False)}" if transpor else f"\n== {nome}\n{t.round(3).to_string(index=False)}")


if __name__ == "__main__":
    main()
