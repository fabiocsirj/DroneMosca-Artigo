"""Conferência INDEPENDENTE das métricas e das decisões da generalização da soma vetorial (config/generalizacao_soma.yaml).

Não importa nada de src/camada2: a grade, a verdade, as métricas, Holm, posição, bootstrap, AUC e as classes são reescritos aqui a partir dos
YAML e dos dados gravados. As métricas são recalculadas das estimativas na grade (estimativas_grade.npz) e comparadas com as gravadas em precisão
completa (fiacoes.json.gz). As decisões são recalculadas com outro gerador de números aleatórios; as classes precisam coincidir.

  python scripts/generalizacao_soma_conferencia.py [--pasta resultados/generalizacao_soma]
"""
import argparse
import gzip
import json
import math
import statistics
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats
import yaml

RAIZ = Path(__file__).resolve().parents[1]
CFG = yaml.safe_load((RAIZ / "config/generalizacao_soma.yaml").read_text(encoding="utf-8"))
AV = yaml.safe_load((RAIZ / "config/interface_fiacao.yaml").read_text(encoding="utf-8"))["avaliacao_estacionaria"]
MISSAO = yaml.safe_load((RAIZ / "config/erro_distancia.yaml").read_text(encoding="utf-8"))["missao"]
VP, CRUZ = MISSAO["velocidade_plena_m_s"], MISSAO.get("velocidade_cruzeiro_m_s", 12.0)
FASES = {"hemibrain": "fases_hemibrain", "malecns": "fases_malecns", "flywire": "fases_v783"}
FAM = CFG["G"]["familias"]
B = 4000                                                              # reamostragens da conferência (outro gerador; classes devem coincidir)


def sinal(cj: str) -> float:
    return float(json.loads((RAIZ / "data/processed" / FASES[cj] / "fases_fb_metadados.json").read_text())["sinal_lateral_pb_direita"])


def grade() -> list:
    """(rumo, direção no corpo, rapidez m/s, parte) na mesma ordem da avaliação: cruzeiro, geral (rapidez, θ, rumo), repouso."""
    c, g = AV["cruzeiro"], AV["geral"]
    rumos_c = [c["inicio_graus"] + k * c["passo_rumo_graus"] for k in range(int(round(360 / c["passo_rumo_graus"])))]
    rumos_g = [g["inicio_graus"] + k * g["passo_rumo_graus"] for k in range(int(round(360 / g["passo_rumo_graus"])))]
    out = [(h, 0.0, CRUZ, "cruzeiro") for h in rumos_c]
    out += [(h, th, v, "geral") for v in g["rapidez_m_s"] for th in g["theta_graus"] for h in rumos_g]
    return out + [(h, 0.0, 0.0, "repouso") for h in rumos_c]


def metricas(est_re, est_im, sg: float) -> dict:
    """Laço explícito com math: erro em voo frontal (m/100 m de 2 km) e erro relativo médio em todas as direções até 12 m/s."""
    sc, nc, sgl, ngl = 0.0, 0, 0.0, 0
    for (h, th, v, parte), a, b in zip(grade(), est_re, est_im):
        ang = math.radians(h + sg * th)
        dx, dy = a - v * math.cos(ang), b - v * math.sin(ang)
        e = math.hypot(dx, dy)
        if parte == "cruzeiro":
            sc, nc = sc + e, nc + 1
        elif parte == "geral" and v < 12.5:
            sgl, ngl = sgl + e / v, ngl + 1
    return {"erro_cruzeiro": 100 * sc / nc / CRUZ, "erro_geral": 100 * sgl / ngl}


# ------------------------------------------------------------------------------------------------ decisões, reescritas
def classe(lo: float, hi: float, m: float) -> str:
    if lo > m:
        return "superior"
    if -m <= lo and hi <= m:
        return "equivalente"
    if lo >= -m:
        return "nao_inferior"
    return "inferior" if hi < -m else "inconclusiva"


def juntar(cs: list) -> str:
    if len(set(cs)) == 1:
        return cs[0]
    return "nao_inferior" if all(c in ("superior", "equivalente", "nao_inferior") for c in cs) else "inconclusiva"


def holm_passos(ps: dict) -> dict:
    nomes = sorted(ps, key=ps.get)
    aj, ac = {}, 0.0
    for k, n in enumerate(nomes):
        ac = max(ac, (len(nomes) - k) * ps[n])
        aj[n] = min(ac, 1.0)
    return aj


def ic_mediana_menos(x: np.ndarray, d: float, rng) -> tuple:
    r = scipy.stats.bootstrap((x,), np.median, n_resamples=B, method="percentile", random_state=rng, vectorized=True, axis=-1)
    return r.confidence_interval.low - d, r.confidence_interval.high - d


def estagio1(df: pd.DataFrame, m: str, cjs: list, rng) -> dict:
    cl = {}
    for cj in cjs:
        x = df[df["conjunto"] == cj]
        d = float(x.loc[x["familia"] == "medida", m].iloc[0])
        p = {f: (1 + int((x.loc[x["familia"] == f, m] <= d).sum())) / (1 + int((x["familia"] == f).sum())) for f in FAM}
        ph = holm_passos(p)
        for f in FAM:
            c = classe(*ic_mediana_menos(x.loc[x["familia"] == f, m].to_numpy(float), d, rng), CFG["margens"]["erro"])
            cl[(cj, f)] = "nao_inferior" if c == "superior" and ph[f] > CFG["alfa"] else c
    return {f: juntar([cl[(cj, f)] for cj in cjs]) for f in FAM}


def auc_mw(a, b) -> float:
    """AUC = P(a < b) pela estatística U de Mann–Whitney (scipy), outra conta."""
    u = scipy.stats.mannwhitneyu(b, a, alternative="two-sided").statistic
    return float(u / (len(a) * len(b)))


def p1(dp, nul, rng) -> str:
    g, a = [], []
    for _ in range(B):
        u, v = rng.choice(dp, len(dp)), rng.choice(nul, len(nul))
        g.append(np.median(v) - np.median(u))
        a.append(auc_mw(u, v))
    lo, hi = np.percentile(g, [2.5, 97.5])
    c = classe(lo, hi, CFG["margens"]["erro"])
    return "nao_inferior" if c == "superior" and np.percentile(a, 2.5) <= 0.95 else c


def p2(d, dp, rng) -> str:
    """mediana(D perturbado) − D (pré-registro): positivo favorece o D original. Errata do sinal: docs/generalizacao_soma_errata.md."""
    g = [np.median(rng.choice(dp, len(dp))) - d for _ in range(B)]
    return classe(*np.percentile(g, [2.5, 97.5]), CFG["margens"]["erro"])


def principais(d: pd.DataFrame, le: str) -> pd.DataFrame:
    rep = d["controle"].astype(str).eq("reproducao") if "controle" in d else False
    mec = d["mecanismo"].fillna(False).astype(bool) if "mecanismo" in d else False
    x = d[d["familia"].isin(["medida", *FAM]) & ~rep & ~mec & (d["leitura"] == le) & (d["celula"] == "propria") & (d["nivel"] == "D")]
    return x.fillna({m: 100.0 for m in CFG["metricas"]})


def conferir(pasta: Path) -> dict:
    out = {}
    infos = json.loads(gzip.decompress((pasta / "fiacoes.json.gz").read_bytes()))
    npz = np.load(pasta / "estimativas_grade.npz")
    dif, n = 0.0, 0
    for i in infos:
        for le, m in i.get("metricas_exatas", {}).items():
            e = npz[f"{i['conjunto']}|{i['familia']}|{i['semente']}|{le}"]
            r = metricas(e[0], e[1], sinal(i["conjunto"]))
            dif, n = max(dif, *(abs(r[k] - m[k]) for k in CFG["metricas"])), n + 1
    out["metricas"] = {"fiacoes_leituras_conferidas": n, "maior_diferenca": dif, "ok": n > 0 and dif <= 1e-9}
    dec = json.loads((pasta / "decisao_regime.json").read_text(encoding="utf-8"))["decisoes"]
    d = pd.read_csv(pasta / "regime.csv.gz", low_memory=False)
    rng = np.random.default_rng([CFG["semente_bootstrap"], 1])
    dif_cl = []
    for m in CFG["metricas"]:
        g = estagio1(principais(d, "L3"), m, ["flywire"], rng)
        dif_cl += [("G", m, f, g[f], dec["G"][m]["decisao"][f]) for f in FAM if g[f] != dec["G"][m]["decisao"][f]]
        for le in CFG["L"]["leituras_decidem"]:
            x = estagio1(principais(d, le), m, CFG["conjuntos"]["sensibilidade"], rng)
            dif_cl += [("L", le, m, f, x[f], dec["L"][le][m]["decisao"][f]) for f in FAM if x[f] != dec["L"][le][m]["decisao"][f]]
        x3 = d[(d["leitura"] == "L3") & (d["celula"] == "propria")].fillna({k: 100.0 for k in CFG["metricas"]})
        pr = CFG["P"]["principal"]
        rel = x3["relato"].fillna(False).astype(bool) if "relato" in x3 else False
        pt = x3[(x3["familia"] == "perturbada") & (x3["amplitude"] == pr["amplitude"]) & (x3["forma"] == pr["forma"]) & ~rel]
        nul = principais(d, "L3")
        c1, c2 = {f: [] for f in FAM}, []
        for cj in CFG["conjuntos"]["sensibilidade"]:
            dp = pt.loc[pt["conjunto"] == cj, m].to_numpy(float)
            y = nul[nul["conjunto"] == cj]
            for f in FAM:
                c1[f].append(p1(dp, y.loc[y["familia"] == f, m].to_numpy(float), rng))
            d0 = float(y.loc[y["familia"] == "medida", m].iloc[0])
            c2.append(p2(d0, dp, rng))
            g = dec["P"]["P2"][m]["por_conjunto"][cj]                  # classe e estimativa por conectoma, com o sinal lido do pré-registro
            if c2[-1] != g["classe"] or not math.isclose(statistics.median(dp.tolist()) - d0, g["ganho"], rel_tol=0, abs_tol=1e-9):
                dif_cl.append(("P2", m, cj, c2[-1], g["classe"], statistics.median(dp.tolist()) - d0, g["ganho"]))
        dif_cl += [("P1", m, f, juntar(c1[f]), dec["P"]["P1"][m]["decisao"][f]) for f in FAM if juntar(c1[f]) != dec["P"]["P1"][m]["decisao"][f]]
        if not CFG["P"]["P2_estabilidade"].lstrip().startswith("mediana(D perturbado) − D"):
            dif_cl.append(("P2", m, "o pré-registro mudou a definição do sinal"))
        if juntar(c2) != dec["P"]["P2"][m]["decisao"]:
            dif_cl.append(("P2", m, juntar(c2), dec["P"]["P2"][m]["decisao"]))
    out["decisoes_regime"] = {"divergencias": dif_cl, "ok": not dif_cl}
    if (pasta / "decisao_missoes.json").exists():
        out["decisoes_missoes"] = conferir_missoes(pasta, rng)
    return out


def conferir_missoes(pasta: Path, rng) -> dict:
    dm = json.loads((pasta / "decisao_missoes.json").read_text(encoding="utf-8"))
    df = pd.read_csv(pasta / "missoes.csv.gz", low_memory=False)
    f0 = CFG["G"]["missoes"]["folga_energia"]
    cols = {"erro": ("erro_vetor", 1.0), "permanencia": (f"permaneceu_{f0}", -1.0), "entrada": (f"entrou_{f0}", -1.0)}
    div = []
    for k, v in dm["decisoes"]["F"].items():
        fam, cond, m = k.split("|")
        col, s = cols[m]
        D = df[(df["modelo"] == "D") & (df["condicao"] == cond)].set_index("semente")[col].astype(float)
        g = df[(df["modelo"] == "nulo") & (df["familia"] == fam) & (df["condicao"] == cond)]
        x = g.pivot_table(index="semente_fiacao", columns="semente", values=col, aggfunc="first").astype(float)
        d = D.loc[x.columns].to_numpy()
        if len(x) > 1:
            X = x.to_numpy()
            bs = [s * (X[rng.integers(0, len(X), len(X))][:, idx].mean() - d[idx].mean()) for idx in (rng.integers(0, len(d), len(d)) for _ in range(B))]
            lo, hi = np.percentile(bs, [2.5, 97.5])
        elif m == "erro":
            dd = x.to_numpy()[0] - d
            lo, hi = np.percentile([dd[rng.integers(0, len(dd), len(dd))].mean() for _ in range(B)], [2.5, 97.5])
        else:                                                         # Bonett–Price, reescrito
            a, b = d.astype(bool), x.to_numpy()[0].astype(bool)
            nn = len(a)
            q1, q2 = ((a & ~b).sum() + 1) / (nn + 2), ((b & ~a).sum() + 1) / (nn + 2)
            z = scipy.stats.norm.ppf(0.975)
            e = z * math.sqrt((q1 + q2 - (q1 - q2) ** 2) / (nn + 2))
            lo, hi = (q1 - q2) - e, (q1 - q2) + e
        c = classe(lo, hi, CFG["margens"][m])
        if c != v["classe"]:
            div.append((k, c, v["classe"]))
    return {"divergencias": div, "ok": not div}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pasta", type=Path, default=RAIZ / CFG["saida"])
    a_ = ap.parse_args()
    r_ = conferir(a_.pasta)
    (a_.pasta / "conferencia_independente.json").write_text(json.dumps(r_, indent=1, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: v.get("ok") for k, v in r_.items()}, indent=1))
