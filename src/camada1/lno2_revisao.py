"""Separar FlyWire × hemibrain, ação A2 (EXPLORATÓRIO; config/separacao_flywire_hemibrain.yaml -> A2_lno2_revisao).

A assimetria do LNO2 no FlyWire (saídas para os PFNd de cada lado) vem da REVISÃO ou do INDIVÍDUO?
  (a) mesma mosca, versões v630 × v783 (correspondência do LNO2 por similaridade de parceiros);
  (b) déficit geral (todos os alvos, entradas e saídas) × déficit só nos PFNd;
  (c) status de revisão nas anotações (outlier_seg = problema de segmentação);
  (d) hemibrain: pre/post de cada LNO2 (segunda mosca);
  + referência: assimetria L/R de todos os tipos com 1 neurônio por lado no FlyWire v783.
Saídas: resultados/separacao_flywire_hemibrain/A2_lno2_revisao/{resumo.json, pares_lr_v783.csv}.
"""

import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[2]
CFG = yaml.safe_load((RAIZ / "config" / "separacao_flywire_hemibrain.yaml").read_text(encoding="utf-8"))["A2_lno2_revisao"]
PASTA = RAIZ / CFG["pasta"]
SAIDA = RAIZ / CFG["saida"]


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def conferir_checksums() -> dict:
    esperado = json.loads((PASTA / "CHECKSUMS.json").read_text(encoding="utf-8"))
    for nome, info in esperado.items():
        if _sha(PASTA / nome) != info["sha256"]:
            raise SystemExit(f"checksum diferente: {nome}")
    return esperado


def ler_conexoes(nome: str) -> pd.DataFrame:
    c = pd.read_parquet(PASTA / nome, columns=["Presynaptic_ID", "Postsynaptic_ID", "Connectivity"])
    return c.rename(columns={"Presynaptic_ID": "pre", "Postsynaptic_ID": "pos", "Connectivity": "n"})


def similares(ref: pd.DataFrame, rid: int, alvo: pd.DataFrame, lado: str, k: int = 3) -> list:
    """Neurônios de `alvo` mais parecidos com `rid` de `ref` pelo cosseno do vetor de saídas (lado='pre') ou de
    entradas (lado='pos'), sobre parceiros com o mesmo root_id nas duas versões."""
    outro = "pos" if lado == "pre" else "pre"
    v = ref[ref[lado] == rid].set_index(outro)["n"]
    s = alvo[alvo[outro].isin(v.index)]
    dot = (s["n"] * s[outro].map(v)).groupby(s[lado]).sum()
    norma = alvo[alvo[lado].isin(dot.index)].groupby(lado)["n"].apply(lambda x: np.sqrt((x ** 2).sum()))
    cos = (dot / (norma * np.sqrt((v ** 2).sum()))).sort_values(ascending=False).head(k)
    return [{"root_id": int(i), "cosseno": float(x)} for i, x in cos.items()]


def perfil(c: pd.DataFrame, rid: int, tipo: pd.Series, lado_de: pd.Series) -> dict:
    o = c[c["pre"] == rid]
    e = c[c["pos"] == rid]
    por_alvo = o.groupby([o["pos"].map(tipo).fillna("sem_tipo"), o["pos"].map(lado_de).fillna("?")])["n"].sum()
    return {"saidas": int(o["n"].sum()), "parceiros_saida": int(len(o)), "entradas": int(e["n"].sum()),
            "parceiros_entrada": int(len(e)),
            "saidas_por_tipo_lado": {f"{t}|{l}": int(n) for (t, l), n in por_alvo.sort_values(ascending=False).head(10).items()}}


def main() -> None:
    fontes = conferir_checksums()
    SAIDA.mkdir(parents=True, exist_ok=True)
    arq = CFG["arquivos"]
    an = pd.read_csv(PASTA / arq["anotacoes"], sep="\t", low_memory=False)
    an["tipo"] = an["cell_type"].fillna(an["hemibrain_type"])
    idx = an.set_index("root_id")
    tipo, lado_de = idx["tipo"], idx["side"]
    c7, c6 = ler_conexoes(arq["conexoes"]["v783"]), ler_conexoes(arq["conexoes"]["v630"])
    lno2 = {k: int(v) for k, v in CFG["lno2_v783"].items()}
    pfnd = set(idx.index[tipo.eq("PFNd")])
    out = {"gerado_em": datetime.now(timezone.utc).isoformat(), "fontes": fontes, "desenho": CFG,
           "commit_git": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=RAIZ).stdout.strip()}

    # (c) status de revisão
    out["status_anotacoes"] = {k: (None if pd.isna(idx.at[v, "status"]) else idx.at[v, "status"]) for k, v in lno2.items()}

    # (a) correspondência v783 -> v630 e comparação entre versões
    corr = {}
    for k, rid in lno2.items():
        s_out, s_in = similares(c7, rid, c6, "pre"), similares(c7, rid, c6, "pos")
        corr[k] = {"por_saidas": s_out, "por_entradas": s_in,
                   "v630": s_out[0]["root_id"] if s_out[0]["cosseno"] >= CFG["correspondencia_minimo_cosseno"]
                   and s_out[0]["root_id"] == s_in[0]["root_id"] else None}
    if corr["left"]["v630"] != lno2["left"]:
        raise SystemExit("validação da correspondência falhou: LNO2 esquerdo não recuperou a si mesmo")
    out["correspondencia_v630"] = corr
    versoes = {}
    for v, c, ids in (("v783", c7, lno2), ("v630", c6, {k: corr[k]["v630"] for k in lno2})):
        versoes[v] = {}
        for k, rid in ids.items():
            if rid is None:
                continue
            p = perfil(c, rid, tipo, lado_de)
            o = c[(c["pre"] == rid) & c["pos"].isin(pfnd)]       # PFNd pelo root_id da v783 (os inalterados)
            p.update({"root_id": rid, "para_PFNd": int(o["n"].sum()), "PFNd_alvos": int(len(o))})
            versoes[v][k] = p
        e, d = versoes[v].get("left"), versoes[v].get("right")
        if e and d:
            versoes[v]["razao_esq_dir"] = {m: e[m] / d[m] for m in ("saidas", "entradas", "para_PFNd")}
            fe, fd = e["para_PFNd"] / e["saidas"], d["para_PFNd"] / d["saidas"]
            versoes[v]["fracao_saidas_para_PFNd"] = {"left": fe, "right": fd}
    out["versoes"] = versoes

    # (d) hemibrain (segunda mosca)
    hb = pd.read_csv(PASTA / arq["hemibrain_meta"], low_memory=False)
    hb = hb[hb["type"] == "LNO2"][["bodyId", "instance", "side", "pre", "post", "pre_con2", "cropped"]]
    out["hemibrain_LNO2"] = hb.to_dict("records")

    # referência: assimetria L/R dos tipos com 1 neurônio por lado (v783)
    so = c7.groupby("pre")["n"].sum()
    se = c7.groupby("pos")["n"].sum()
    an["saidas"] = an["root_id"].map(so).fillna(0)
    an["entradas"] = an["root_id"].map(se).fillna(0)
    linhas = []
    for t, g in an[an["side"].isin(["left", "right"]) & an["tipo"].notna()].groupby("tipo"):
        if (g["side"] == "left").sum() != 1 or (g["side"] == "right").sum() != 1:
            continue
        l, r = g[g["side"] == "left"].iloc[0], g[g["side"] == "right"].iloc[0]
        if l["saidas"] + r["saidas"] < CFG["referencia_pares"]["saidas_min"]:
            continue
        linhas.append({"tipo": t, "saidas_esq": int(l["saidas"]), "saidas_dir": int(r["saidas"]),
                       "entradas_esq": int(l["entradas"]), "entradas_dir": int(r["entradas"]),
                       "log2_saidas": float(np.log2((l["saidas"] + 1) / (r["saidas"] + 1))),
                       "log2_entradas": float(np.log2((l["entradas"] + 1) / (r["entradas"] + 1))),
                       "status_esq": l["status"], "status_dir": r["status"]})
    pr = pd.DataFrame(linhas)
    pr["assimetria"] = pr["log2_saidas"].abs()
    pr["algum_outlier"] = pr[["status_esq", "status_dir"]].notna().any(axis=1)
    pr.sort_values("assimetria", ascending=False).to_csv(SAIDA / "pares_lr_v783.csv", index=False)
    x = float(pr.loc[pr["tipo"] == "LNO2", "assimetria"].iloc[0])
    out["referencia_pares_lr"] = {
        "n_pares": int(len(pr)), "assimetria_LNO2_log2": x,
        "quantis_assimetria": {str(q): float(pr["assimetria"].quantile(q)) for q in (0.5, 0.9, 0.95, 0.99)},
        "fracao_pares_menos_assimetricos_que_LNO2": float((pr["assimetria"] < x).mean()),
        "posicao_LNO2": int((pr["assimetria"] >= x).sum()),
        "fracao_com_outlier": {"assimetria>2": float(pr.loc[pr["assimetria"] > 2, "algum_outlier"].mean()),
                               "n_assimetria>2": int((pr["assimetria"] > 2).sum()),
                               "assimetria<=1": float(pr.loc[pr["assimetria"] <= 1, "algum_outlier"].mean())}}
    (SAIDA / "resumo.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(json.dumps({k: out[k] for k in ("status_anotacoes", "versoes", "hemibrain_LNO2", "referencia_pares_lr")},
                     indent=1, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
