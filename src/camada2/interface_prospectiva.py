"""Etapa 5: regras de decisão sobre a fiação (config/interface_fiacao.yaml -> etapa5). Protocolo congelado em docs/interface_fiacao_prerregistro.md.

A unidade de replicação é a FIAÇÃO. Voos sobre a mesma fiação medem melhor aquela fiação, mas não aumentam o número de fiações.
"""
import numpy as np
import pandas as pd
import scipy.stats

import filtragem_equivalente as fe
import interface_pareada as P

E5 = P.CFG["etapa5"]
CLASSES = ("superior", "equivalente", "nao_inferior", "inferior", "inconclusiva")


def classificar(ic: list, margem: float) -> str:
    """ic: IC de 95% do ganho de D (positivo = D melhor). Uma só classe, da afirmação mais forte para a mais fraca.
    superior: todo acima da margem · equivalente: todo dentro de ±margem · nao_inferior: todo acima de −margem · inferior: todo abaixo de −margem ·
    inconclusiva: o resto. `inconclusiva` não é prova de igualdade: igualdade exige `equivalente`."""
    lo, hi = ic
    if lo > margem:
        return "superior"
    if lo >= -margem and hi <= margem:
        return "equivalente"
    if lo >= -margem:
        return "nao_inferior"
    return "inferior" if hi < -margem else "inconclusiva"


def conjuncao(classes: list) -> str:
    """O que vale nos dois conectomas. superior e equivalente implicam não inferior."""
    s = set(classes)
    if len(s) == 1:
        return s.pop()
    return "nao_inferior" if s <= {"superior", "equivalente", "nao_inferior"} else "inconclusiva"


def holm(ps: dict) -> dict:
    out, m, ant = {}, len(ps), 0.0
    for i, (k, p) in enumerate(sorted(ps.items(), key=lambda x: x[1])):
        ant = max(ant, min(1.0, (m - i) * p))
        out[k] = ant
    return out


def posicao(d: float, nulos: np.ndarray) -> dict:
    """Fração de fiações nulas tão boas quanto D, com IC de Clopper–Pearson, e o valor-p por posição."""
    x, n = int((np.asarray(nulos) <= d).sum()), len(nulos)
    b = scipy.stats.beta
    return {"n": n, "nulos_ate_D": x, "fracao": x / n, "ic95_fracao": [float(b.ppf(0.025, x, n - x + 1)) if x else 0.0, float(b.ppf(0.975, x + 1, n - x)) if x < n else 1.0], "p": (1 + x) / (n + 1)}


def _rng():
    return np.random.default_rng(E5["semente_bootstrap"])


def ganho_fiacoes(d: float, nulos: np.ndarray, n_boot: int | None = None) -> dict:
    """mediana(nulos) − D, reamostrando fiações."""
    x = np.asarray(nulos, float)
    i = _rng().integers(0, len(x), (n_boot or E5["bootstrap"], len(x)))
    return {"ganho": float(np.median(x) - d), "ic95": [float(v) for v in np.quantile(np.median(x[i], axis=1) - d, [0.025, 0.975])]}


def ganho_cruzado(d: np.ndarray, nulos: np.ndarray, n_boot: int | None = None) -> dict:
    """média(nulos) − D. d [voos], nulos [fiações, voos], com os mesmos voos: reamostra fiações e voos separadamente. Erro alto = pior."""
    d, x, rng = np.asarray(d, float), np.asarray(nulos, float), _rng()
    if x.shape[1] != len(d):
        raise ValueError("os voos precisam ser os mesmos")
    m = np.empty(n_boot or E5["bootstrap"])
    for b in range(len(m)):
        f, v = rng.integers(0, len(x), len(x)), rng.integers(0, len(d), len(d))
        m[b] = x[f][:, v].mean() - d[v].mean()
    return {"ganho": float(x.mean() - d.mean()), "ic95": [float(v) for v in np.quantile(m, [0.025, 0.975])]}


def componentes(nulos: np.ndarray) -> dict:
    """Variância entre fiações e residual (fiação × voo) no desenho cruzado, por quadrados médios."""
    x = np.asarray(nulos, float)
    n, m = x.shape
    r = x - x.mean(1, keepdims=True) - x.mean(0, keepdims=True) + x.mean()
    qr, qf = (r ** 2).sum() / ((n - 1) * (m - 1)), m * ((x.mean(1) - x.mean()) ** 2).sum() / (n - 1)
    return {"dp_entre_fiacoes": float(np.sqrt(max(0.0, (qf - qr) / m))), "dp_residual": float(np.sqrt(qr))}


def estagio1(df: pd.DataFrame, familias: list | None = None, metrica: str = "erro_cruzeiro") -> dict:
    """df: linhas da comparação B, leitura principal, com `familia`, `conjunto` e a métrica. Nulo sem calibração já entra com 100."""
    familias, out = familias or E5["estagio1"]["familias"], {}
    for cj, x in df.groupby("conjunto"):
        d = float(x.loc[x["familia"] == "medida", metrica].iloc[0])
        r = {f: {"D": d, "mediana_nulos": float(x.loc[x["familia"] == f, metrica].median()), **posicao(d, x.loc[x["familia"] == f, metrica]), **ganho_fiacoes(d, x.loc[x["familia"] == f, metrica])} for f in familias}
        for f, p in holm({f: r[f]["p"] for f in familias}).items():
            r[f]["p_holm"] = p
            c = classificar(r[f]["ic95"], E5["margens"]["erro"])
            r[f]["classe"] = "nao_inferior" if c == "superior" and p > E5["alfa"] else c        # superioridade exige também a posição
        out[cj] = r
    return {"por_conjunto": out, "decisao": {f: conjuncao([out[cj][f]["classe"] for cj in out]) for f in familias}}


def familias_para_missoes(r: dict) -> list:
    return [f for f, c in r["decisao"].items() if c == "superior"]


def ganho_pareado(d: np.ndarray, x: np.ndarray, margem: float) -> dict:
    """Comparações de fiação única (pesos uniformes, leituras): x − d pareado por voo. Vale só para estas fiações, não para uma família."""
    r = fe.ic_media(np.asarray(x, float) - np.asarray(d, float))
    return {"ganho": r["media"], "ic95": r["ic95"], "classe": classificar(r["ic95"], margem)}
