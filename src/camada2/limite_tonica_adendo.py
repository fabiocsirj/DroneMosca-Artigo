"""Decisão do limite da fração tônica com a rede que não reproduziu o publicado tratada pelos dois extremos (config/limite_tonica_adendo.yaml).

  python src/camada2/limite_tonica_adendo.py
"""
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import yaml

import limite_tonica as T

ARQ, MODULO = T.RAIZ / "config" / "limite_tonica_adendo.yaml", Path(__file__)
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
EX = CFG["excecao"]


def linha(df: pd.DataFrame) -> pd.Series:
    return pd.concat([df[k] == v for k, v in EX.items()], axis=1).all(axis=1)


def conferir(df: pd.DataFrame, rep: pd.DataFrame) -> dict:
    """As conferências originais sem a exceção, e a prova de que ela é a única falha."""
    m = linha(rep)
    sem = T.conferir(df, rep[~m])
    return {**sem, "excecao_unica": int(m.sum()) == 1 and bool((rep.loc[m, [c for c in rep if c.startswith("dif_")]] > T.CFG["reproducao_rtol"]).any(axis=None)) and sem["publicado_reproduzido"]}


def cenario(df: pd.DataFrame, pub: pd.DataFrame, erro: float) -> pd.DataFrame:
    """Exceção: valor publicado no teto 1 e `erro` nos demais. As outras redes não mudam."""
    d, m, p = df.copy(), linha(df), pub[linha(pub)].iloc[0]
    for k in T.METRICAS:
        d.loc[m & (d["teto"] == T.T0), k] = p[k]
        d.loc[m & (d["teto"] > T.T0), k] = erro
    return d


def decidir(df: pd.DataFrame, pub: pd.DataFrame) -> dict:
    r = {n: T.analisar(cenario(df, pub, e)) for n, e in CFG["cenarios"].items()}
    a, b = r["melhor"], r["pior"]
    out = {}
    for k in a:
        if not k.startswith("flywire"):
            if json.dumps(a[k], default=float) != json.dumps(b[k], default=float):
                raise RuntimeError(f"a exceção alterou {k}")
            out[k] = a[k]
            continue
        t0, x, y = (T._classes(z[k]["tetos"][str(t)]) for z, t in ((a, T.T0), (a, T.T1), (b, T.T1)))
        cl = {f: x[f] if x[f] == y[f] else "inconclusiva_por_reproducao" for f in x}
        out[k] = {"classes_teto_1": t0, "classes_teto_6": cl, "mudaram": {f: [t0[f], cl[f]] for f in cl if t0[f] != cl[f]}, "cenarios": {"melhor": a[k], "pior": b[k]}}
    return out


def main() -> dict:
    T.conferir_heranca()
    for arq, sha in CFG["herda"].items():
        if T.X._sha(T.RAIZ / arq) != sha:
            raise RuntimeError(f"{arq} mudou")
    fs = [str(ARQ), str(MODULO)]
    if subprocess.run(["git", "ls-files", "--error-unmatch", *fs], cwd=T.RAIZ, capture_output=True).returncode or subprocess.run(["git", "diff", "--quiet", "HEAD", "--", *fs], cwd=T.RAIZ).returncode:
        raise PermissionError("adendo fora de commit")
    ini, df, pub = datetime.now(timezone.utc), pd.read_csv(T.SAIDA / "redes.csv.gz"), T.publicados()
    conf = conferir(df, T.reproduzir(df))
    if not all(conf.values()):
        raise RuntimeError(f"conferência falhou: {[k for k, v in conf.items() if not v]}")
    dec = decidir(df, pub)
    r = {"conferencias": conf, "grade_suficiente": json.loads((T.SAIDA / "decisao.json").read_text(encoding="utf-8"))["grade_suficiente"], "mudaram": {k: v["mudaram"] for k, v in dec.items()},
         "decisoes": dec, "metadados": T.rr._meta(ini) | {"config": CFG, "sha256": {f.name: T.X._sha(f) for f in (ARQ, MODULO)}}}
    T._json("decisao_adendo.json", r)
    simples = {k: v for k, v in dec.items() if not k.startswith("flywire")}
    fly = [T.tabela({k: v["cenarios"][n] for k, v in dec.items() if k.startswith("flywire")}).assign(cenario=n) for n in CFG["cenarios"]]
    T._csv(pd.concat([T.tabela(simples), *fly], ignore_index=True), "tabela_contrastes.csv")
    return r


if __name__ == "__main__":
    r_ = main()
    print(json.dumps({k: r_[k] for k in ("conferencias", "grade_suficiente", "mudaram")}, indent=1, ensure_ascii=False))
