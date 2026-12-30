"""Etapa 1: efeito do pareamento dos sensores e permanência com reserva. Exploratório; sementes de desenvolvimento do PR #84."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "camada2"))
import filtragem_equivalente as fe  # noqa: E402
import interface_avaliacao as V  # noqa: E402
import interface_pareada as P  # noqa: E402
import interface_soma as I  # noqa: E402

CH, F, L = ["conjunto", "modelo", "estrategia", "semente"], P.CFG["etapa1"]["folga_principal"], "por_modelo_leitura"
novo = {c: pd.read_csv(P.SAIDA / f"etapa1_{c}.csv.gz").sort_values(CH).reset_index(drop=True) for c in P.CFG["etapa1"]["condicoes"]}
ant = {c: pd.read_csv(I.SAIDA / f"desenvolvimento_{c}.csv.gz").sort_values(CH).reset_index(drop=True) for c in novo}
r = {"natureza": "exploratório, 100 voos de desenvolvimento já vistos"}

# 1. O que mudou em relação aos arquivos do PR #84
rep = {}
for c in novo:
    a, b = novo[c], ant[c]
    assert (a[CH] == b[CH]).all().all()
    num = [k for k in b if k.startswith(("chegada", "distancia", "desloc", "menor", "sobra_ao_entrar")) and k in a]
    rep[c] = {"missao_continua_identica": bool(all((a[f"{k}_{f}"] == b[f"{k}_{f}"]).all() for k in fe.METRICAS for f in P.rr.FOLGAS) and np.nanmax(np.abs(a[num] - b[num]).to_numpy()) < 1e-2),
              "erro_vetor_dif_media_abs": float((a["erro_vetor"] - b["erro_vetor"]).abs().mean()), "erro_vetor_dif_max": float((a["erro_vetor"] - b["erro_vetor"]).abs().max())}
    if c == "C4":
        rep[c]["parada_original_identica"] = bool(all((a[f"sep_original_{k}_{f}"] == b[f"sep_{k}_{f}"]).all() for k in fe.METRICAS for f in P.rr.FOLGAS))
r["reproducao_pr84"] = rep

# 2. Contínua × parada separada, com o pareamento corrigido por partes
x, lin = novo["C4"], []
for (m, e), g in list(x.groupby(["modelo", "estrategia"])) + [(("todos", "todas"), x)]:
    for k in fe.METRICAS:
        for v in P.SEP:
            s, t = g[f"sep_{v}_{k}_{F}"].astype(bool), g[f"{k}_{F}"].astype(bool)
            lin.append({"modelo": m, "estrategia": e, "metrica": k, "versao": v, "voos": len(g), "discordantes": int((s != t).sum()), "pct_discordante": 100 * (s != t).mean(),
                        "separada_menos_continua_pontos": 100 * (s.mean() - t.mean())})
d = pd.DataFrame(lin)
P.gravar(d, "etapa1_modalidades.csv")
r["discordancia_total_pct"] = {k: d[(d["modelo"] == "todos") & (d["metrica"] == k)].set_index("versao")["pct_discordante"].round(2).to_dict() for k in fe.METRICAS}

# 3. Comparações do PR #84, com erro do vetor e missão sobre o mesmo registro
pares = {"A - convencional": (("A", L), ("convencional", "-")), "B - A": (("B", L), ("A", L)), "D - B": (("D", L), ("B", L)), "D - convencional": (("D", L), ("convencional", "-")), "D corrigido - D comum": (("D", L), ("D", "comum"))}
lin = []
for c in novo:
    for n, (a, b) in pares.items():
        for nome, df in (("pr84", ant[c]), ("pareado", novo[c])):
            for cj, y in V.comparar(df, a, b, c).items():
                lin.append({"condicao": c, "comparacao": n, "conjunto": cj, "dados": nome, "erro": y["erro"]["media"], "erro_lo": y["erro"]["ic95"][0], "erro_hi": y["erro"]["ic95"][1],
                            "permanencia": 100 * y["permanencia"]["media"], "perm_lo": 100 * y["permanencia"]["ic95"][0], "perm_hi": 100 * y["permanencia"]["ic95"][1]})
P.gravar(pd.DataFrame(lin), "etapa1_comparacoes.csv")
r["parcela_da_interface"] = {n: {c: {cj: [y["parcela_interface"], *y["ic95"]] for cj, y in V.decidir(pd.concat(dd.values()))["G5_parcela_da_interface"][c]["por_conjunto"].items()} for c in ("C1", "C4")}
                             for n, dd in (("pr84", ant), ("pareado", novo))}

# 4. Quatro métricas e energia restante
lin = []
for c in novo:
    for (cj, m, e), g in novo[c].groupby(["conjunto", "modelo", "estrategia"]):
        o = {"condicao": c, "conjunto": cj, "modelo": m, "estrategia": e, "erro_vetor": g["erro_vetor"].mean(), **{k: 100 * g[f"{k}_{F}"].mean() for k in fe.METRICAS}}
        o |= {k: 100 * g[k].mean() for k in g if k.startswith("permaneceu_reserva")}
        for n, k in (("entrada", f"sobra_ao_entrar_s_{F}"), ("parada", "sobra_ao_parar_s"), ("fim", "sobra_ao_fim_s")):
            v = g[k].dropna()
            o |= {f"sobra_{n}_{q}": (np.percentile(v, p) if len(v) else np.nan) for q, p in (("p5", 5), ("mediana", 50), ("p95", 95))}
        lin.append(o)
t = pd.DataFrame(lin)
P.gravar(t, "etapa1_metricas.csv")
T = P.DIST / P.MISSAO["velocidade_cruzeiro_m_s"]
ok = np.concatenate([g.loc[g[f"permaneceu_{F}"].astype(bool), "chegada_s"] for g in novo.values()])
r["reserva"] = {"energia_total_s": F * T, "permanencias": len(ok), "com_reserva": int(sum(g[f"permaneceu_reserva_{F}"].sum() for g in novo.values())), "chegada_minima_s": float(ok.min()), "chegada_mediana_s": float(np.median(ok)),
                "folga_minima": {"mais_rapida": float((ok.min() + 60) / T), "mediana": float((np.median(ok) + 60) / T), "p95": float((np.percentile(ok, 95) + 60) / T)}}
(P.SAIDA / "etapa1_resumo.json").write_text(json.dumps(r, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
if __name__ == "__main__":
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
    print(json.dumps(r, indent=1, ensure_ascii=False))
    print(d[d["metrica"] != "parou"].round(1).to_string(index=False))
    print(pd.DataFrame(pd.read_csv(P.SAIDA / "etapa1_comparacoes.csv")).query("condicao=='C4'").round(2).to_string(index=False))
    print(t[t["estrategia"] != "por_modelo"].drop(columns=[k for k in t if "consumo" in k]).round(1).to_string(index=False))
