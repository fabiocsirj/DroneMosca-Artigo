"""Tabelas da avaliação final (docs/interface_fiacao_final.md), a partir de resultados/interface_fiacao/final/. Escrito antes de rodar a avaliação.

As decisões vêm dos arquivos decisao_estagio*.json. Aqui há só descrição: tamanhos de efeito, direções, decodificadores, falhas e atribuição, sem decisão nova.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "camada2"))
import filtragem_equivalente as fe  # noqa: E402
import interface_pareada as P  # noqa: E402
import interface_prospectiva as R  # noqa: E402

FAM, UNI = R.E5["estagio1"]["familias"], P.CFG["nulos"]["uniformes"]
DIRECOES = ["erro_cruzeiro", "erro_geral", "erro_frente", "erro_obliquo", "erro_lateral", "erro_obliquo_tras", "erro_tras", "erro_15"]


def efeito(x: pd.DataFrame, metrica: str) -> list:
    """Por conectoma e família: posição de D, ganho e tamanhos de efeito. `x` tem uma linha por fiação; sem calibração vale 100."""
    out = []
    for cj, g in x.groupby("conjunto"):
        d = float(g.loc[g["familia"] == "medida", metrica].iloc[0])
        for f in FAM:
            v = g.loc[g["familia"] == f, metrica].fillna(100.0).to_numpy(float)
            p, e = R.posicao(d, v), R.ganho_fiacoes(d, v)
            out.append({"conjunto": cj, "familia": f, "metrica": metrica, "D": d, "nulos_mediana": np.median(v), "nulos_p5": np.percentile(v, 5), "nulos_p95": np.percentile(v, 95), "nulos_min": v.min(),
                        "nulos_ate_D": p["nulos_ate_D"], "n": p["n"], "fracao_ate_D_hi": p["ic95_fracao"][1], "p": p["p"], "ganho": e["ganho"], "ganho_lo": e["ic95"][0], "ganho_hi": e["ic95"][1],
                        "razao_mediana_D": np.median(v) / d, "prob_nulo_pior": float((v > d).mean() + 0.5 * (v == d).mean()), "ganho_em_dp": e["ganho"] / v.std(ddof=1) if len(v) > 1 else np.nan})
    return out


def estagio1(p: Path, s: Path) -> None:
    d, dec = pd.read_csv(p / "regime.csv.gz"), pd.read_csv(p / "decodificador.csv.gz")
    B = d[d["comparacao"] == "B"]
    pd.DataFrame([y for m in DIRECOES for y in efeito(B, m)]).to_csv(s / "tabela1_direcoes.csv", index=False, float_format="%.6g")
    outras = [{**y, "comparacao": c} for c in ("A", "B_estrita") for m in ("erro_cruzeiro", "erro_geral") for y in efeito(d[d["comparacao"] == c], m)]
    pd.DataFrame(outras).to_csv(s / "tabela1_outras_comparacoes.csv", index=False, float_format="%.6g")
    pd.DataFrame([{**y, "decodificador": k, "ruido_rel": q} for (k, q), g in dec.groupby(["decodificador", "ruido_rel"]) for m in ("erro_cruzeiro", "erro_geral") for y in efeito(g, m)]
                 ).to_csv(s / "tabela1_decodificadores.csv", index=False, float_format="%.6g")
    n = B[B["semente"] >= 0]
    b = lambda v: int(v.fillna(False).astype(bool).sum())  # noqa: E731
    n.groupby(["conjunto", "familia"]).agg(fiacoes=("semente", "size"), sem_calibracao=("calibrou", lambda v: int((~v.astype(bool)).sum())), usou_bisseccao=("metodo", lambda v: int((v == "bisseccao").sum())),
                                           abaixo_da_folga=("atingiu_folga", lambda v: int((v.fillna(0).astype(float) == 0).sum())), saturadas=("saturados_grade", lambda v: int((v > 0).sum())),
                                           biestaveis=("biestavel", b), com_hdb_calado=("hdb_calados", lambda v: int((v > 0).sum()))).reset_index().to_csv(s / "tabela1_falhas.csv", index=False)
    est = [k for k in B if k.startswith(("total_", "vetorial_", "cv_"))]
    B.groupby(["conjunto", "familia"])[est].median().reset_index().to_csv(s / "tabela1_estrutura.csv", index=False, float_format="%.5g")
    # topologia × pesos: descrição, sem decisão. religado = topologia sorteada; uniforme = topologia medida sem os pesos; embaralhado = topologia medida com os pesos trocados
    y = []
    for m in ("erro_cruzeiro", "erro_geral"):
        for cj, g in B.groupby("conjunto"):
            v = g.groupby("familia")[m].median()
            for a, u, e in (("religado_graus", "uniforme_global", "pesos_embaralhados"), ("religado_blocos", "uniforme_blocos", "embaralhado_blocos")):
                y.append({"conjunto": cj, "metrica": m, "D": v["medida"], "topologia_sorteada": v[a], "topologia_medida_pesos_uniformes": v[u], "topologia_medida_pesos_embaralhados": v[e],
                          "ganho_total": v[a] - v["medida"], "ganho_que_fica_sem_os_pesos": v[a] - v[u], "fracao_que_fica_sem_os_pesos": (v[a] - v[u]) / (v[a] - v["medida"]), "ganho_dos_pesos": v[u] - v["medida"]})
    pd.DataFrame(y).to_csv(s / "tabela1_topologia_pesos.csv", index=False, float_format="%.5g")


def resumo_voos(df: pd.DataFrame, chave: list) -> pd.DataFrame:
    """Média e IC de 95% por voo. Só descreve cada célula; as comparações são as pareadas dos arquivos de decisão."""
    f, out = P.CFG["etapa1"]["folga_principal"], []
    for k, g in df.groupby(chave, dropna=False):
        e = fe.ic_media(g["erro_vetor"].to_numpy(float))
        x = {**dict(zip(chave, k)), "voos": len(g), "erro": e["media"], "erro_lo": e["ic95"][0], "erro_hi": e["ic95"][1], "erro_mediano": g["erro_vetor"].median()}
        for nome, c in [("entrada", f"entrou_{f}"), ("parada", f"parou_{f}"), ("permanencia", f"permaneceu_{f}")] + [(f"permanencia_reserva_{q}", f"permaneceu_reserva_{q}") for q in P.CFG["etapa1"]["folgas_energia"]]:
            n, q = len(g), g[c].astype(float).mean()
            z = 1.959964
            m, h = (q + z ** 2 / (2 * n)) / (1 + z ** 2 / n), z * np.sqrt(q * (1 - q) / n + z ** 2 / (4 * n ** 2)) / (1 + z ** 2 / n)           # Wilson
            x |= {nome: q, f"{nome}_lo": m - h, f"{nome}_hi": m + h}
        out.append(x)
    return pd.DataFrame(out)


def estagio2(p: Path, s: Path) -> None:
    df, dc = pd.read_csv(p / "missoes.csv.gz", keep_default_na=False, na_values=["", "nan"]), json.loads((p / "decisao_estagio2_missoes.json").read_text(encoding="utf-8"))["decisoes"]
    resumo_voos(df, ["condicao", "conjunto", "modelo", "estrategia"]).to_csv(s / "tabela2_missoes.csv", index=False, float_format="%.6g")
    y = []
    for g, r in dc.items():
        if g.startswith(("G1", "G2", "G3", "G4")):
            for c, x in r.items():
                for cj, v in x["por_conjunto"].items():
                    for m, w in v.items():
                        y.append({"pergunta": g, "condicao": c, "conjunto": cj, "metrica": m, "diferenca": w["media"], "lo": w["ic95"][0], "hi": w["ic95"][1], "decisao": x["decisao"][m] if isinstance(x["decisao"], dict) else x["decisao"] if m == "erro" else "relato"})
        elif g.startswith("G5"):
            for c, x in r.items():
                y += [{"pergunta": g, "condicao": c, "conjunto": cj, "metrica": "parcela", "diferenca": v.get("parcela_interface"), "lo": v.get("ic95", [None])[0], "hi": v.get("ic95", [None])[-1], "decisao": x["decisao"]} for cj, v in x["por_conjunto"].items()]
        else:
            q, c = g.split("|")
            y += [{"pergunta": q, "condicao": c, "conjunto": cj, "metrica": "ganho_erro", "diferenca": v["ganho"], "lo": v["ic95"][0], "hi": v["ic95"][1], "decisao": r["decisao"]} for cj, v in r["por_conjunto"].items()]
    # relato, sem decisão: D corrigido contra a convencional
    import interface_avaliacao as V
    for c in V.E3["condicoes_decisao"]:
        for cj, v in V.comparar(df, ("D", V.E3["estrategia_principal"]), ("convencional", "-"), c).items():
            y += [{"pergunta": "D_convencional", "condicao": c, "conjunto": cj, "metrica": m, "diferenca": w["media"], "lo": w["ic95"][0], "hi": w["ic95"][1], "decisao": "relato"} for m, w in v.items()]
    pd.DataFrame(y).to_csv(s / "tabela2_comparacoes.csv", index=False, float_format="%.6g")


def estagio3(p: Path, s: Path) -> None:
    nu, dc = pd.read_csv(p / "fiacoes.csv.gz"), json.loads((p / "decisao_estagio3_fiacoes.json").read_text(encoding="utf-8"))["decisoes"]
    df = pd.read_csv(p / "missoes.csv.gz", keep_default_na=False, na_values=["", "nan"])
    resumo_voos(nu, ["condicao", "conjunto", "familia"]).drop(columns=["erro_lo", "erro_hi"]).to_csv(s / "tabela3_familias.csv", index=False, float_format="%.6g")      # voos não são réplicas da família
    y, f0 = [], P.CFG["etapa1"]["folga_principal"]
    for k, r in dc.items():
        fam, c, m = k.split("|")
        for cj, v in r["por_conjunto"].items():
            col = {"erro": "erro_vetor", "entrada": f"entrou_{f0}", "permanencia": f"permaneceu_{f0}"}[m]
            g = nu[(nu["condicao"] == c) & (nu["familia"] == fam) & (nu["conjunto"] == cj)]
            M = g.pivot(index="semente_fiacao", columns="semente", values=col).to_numpy(float)
            ids = sorted(g["semente"].unique())
            D = df[(df["condicao"] == c) & (df["modelo"] == "D") & (df["conjunto"] == cj) & (df["estrategia"] == "por_modelo_leitura")].set_index("semente").loc[ids, col].to_numpy(float).mean()
            w, s_ = M.mean(1), 1 if m == "erro" else -1
            y.append({"familia": fam, "condicao": c, "metrica": m, "conjunto": cj, "fiacoes": len(M), "D": D, "nulos_media": w.mean(), "melhor_nulo": (s_ * w).min() * s_, "nulos_ate_D": int((s_ * w <= s_ * D).sum()), "ganho": v["ganho"], "lo": v["ic95"][0], "hi": v["ic95"][1],
                      "classe": v["classe"], "decisao": r["decisao"], "decide": r["decide"], **(R.componentes(M) if len(M) > 1 else {})})
    pd.DataFrame(y).to_csv(s / "tabela3_comparacoes.csv", index=False, float_format="%.6g")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pasta", type=Path, default=P.SAIDA / "final")
    p_ = ap.parse_args().pasta
    for n_, f_, d_ in ((1, estagio1, "regime"), (2, estagio2, "missoes"), (3, estagio3, "fiacoes")):
        if (p_ / f"decisao_estagio{n_}_{d_}.json").exists():
            f_(p_, p_)
            print("estágio", n_, "ok")
