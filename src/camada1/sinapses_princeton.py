"""Separar FlyWire × hemibrain, ação D1 (PROSPECTIVO; config/separacao_flywire_hemibrain.yaml -> D1_sinapses_princeton).

A subcontagem do FlyWire na PB/NO (A3) é do detector de sinapses (Buhmann) ou do método/amostra? Compara, na MESMA
reconstrução FAFB v783, as conexões com sinapses Buhmann e com as novas sinapses "Princeton" (Yu et al. 2025), ambas do
portal do Codex e sem limiar, contra o hemibrain v1.2. Métrica do A3: sinapses por neurônio PÓS, por par de tipos e
neurópilo; também a entrada total por neurônio pós. Calibração e regra de leitura fixadas no config ANTES de ler.

Uso (na raiz do projeto): python src/camada1/sinapses_princeton.py
Saída: resultados/separacao_flywire_hemibrain/D1_sinapses_princeton/{por_par_neuropilo.csv, entrada_total.csv, resumo.json}
"""

import hashlib
import json
import math
import platform
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[2]
ARQ_CFG = RAIZ / "config" / "separacao_flywire_hemibrain.yaml"
CFG = yaml.safe_load(ARQ_CFG.read_text(encoding="utf-8"))["D1_sinapses_princeton"]
BLOCO = 5_000_000


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def exigir_sha(p: Path, esperado: str) -> None:
    real = sha256(p)
    if real != esperado:
        raise SystemExit(f"{p}: sha256 {real} != pré-registrado {esperado} (o Codex sincroniza os arquivos; não rodar)")


def canonico(nome: str, regex: dict) -> str:
    """Neurópilo canônico (PB, NO, FB, EB) pelo regex do config; o resto vira 'outros'."""
    for k, r in regex.items():
        if re.match(r, str(nome)):
            return k
    return "outros"


def classificar(H: float, P: float, cfg: dict = CFG) -> dict:
    """Regra pré-registrada: f = 1 − log P / log H, só se H > 1,25."""
    if not (H > 1.25) or not np.isfinite(H) or not np.isfinite(P) or P <= 0:
        return {"f": None, "leitura": "sem discrepância a explicar" if np.isfinite(H) and H <= 1.25 else "indefinido"}
    f = 1.0 - math.log(P) / math.log(H)
    leitura = "o detector explica a maior parte" if f >= 0.5 else ("explica parte" if f >= 0.2 else "não explica")
    return {"f": f, "leitura": leitura}


def tipos_flywire() -> pd.Series:
    a = CFG["anotacoes"]
    p = RAIZ / a["caminho"]
    exigir_sha(p, a["sha256"])
    an = pd.read_csv(p, sep="\t", low_memory=False, usecols=["root_id", "cell_type", "hemibrain_type"])
    return an.set_index("root_id")["cell_type"].fillna(an.set_index("root_id")["hemibrain_type"])


def agregar(df: pd.DataFrame, tipos: pd.Series, col_pre: str, col_pos: str, col_reg: str, col_n: str,
            tipos_pos: set) -> pd.DataFrame:
    """Linhas (pré, pós, neurópilo bruto, contagem) -> soma por (tipo pré, tipo pós, neurópilo canônico), pós de interesse."""
    tpos = df[col_pos].map(tipos)
    m = tpos.isin(tipos_pos)
    d = pd.DataFrame({"tpre": df.loc[m, col_pre].map(tipos), "tpos": tpos[m],
                      "reg": df.loc[m, col_reg].map(lambda x: canonico(x, CFG["neuropilos"])), "n": df.loc[m, col_n]})
    return d.groupby(["tpre", "tpos", "reg"], dropna=False)["n"].sum()


LIDOS: dict = {}


def ler_codex(nome: str, tipos: pd.Series, tipos_pos: set) -> pd.Series:
    p = RAIZ / CFG["pasta"] / CFG["arquivos"][nome]["nome"]
    exigir_sha(p, CFG["arquivos"][nome]["sha256"])
    partes, linhas, sinapses = [], 0, 0
    for bloco in pd.read_csv(p, usecols=["pre_root_id", "post_root_id", "neuropil", "syn_count"], chunksize=BLOCO,
                             dtype={"pre_root_id": "int64", "post_root_id": "int64", "syn_count": "int64"}):
        linhas += len(bloco)
        sinapses += int(bloco["syn_count"].sum())
        partes.append(agregar(bloco, tipos, "pre_root_id", "post_root_id", "neuropil", "syn_count", tipos_pos))
    LIDOS[nome] = {"linhas": linhas, "sinapses_total": sinapses}
    return pd.concat(partes).groupby(level=[0, 1, 2]).sum()


def ler_zenodo(tipos: pd.Series, tipos_pos: set) -> pd.Series:
    d = pd.read_feather(RAIZ / CFG["zenodo_buhmann"], columns=["pre_pt_root_id", "post_pt_root_id", "neuropil", "syn_count"])
    return agregar(d, tipos, "pre_pt_root_id", "post_pt_root_id", "neuropil", "syn_count", tipos_pos)


def ler_hemibrain(tipos_pos: set) -> tuple[pd.Series, pd.Series]:
    hb = RAIZ / CFG["hemibrain_export"]
    th = pd.read_csv(hb / "traced-neurons.csv").set_index("bodyId")["type"]
    r = pd.read_csv(hb / "traced-roi-connections.csv")
    return agregar(r, th, "bodyId_pre", "bodyId_post", "roi", "weight", tipos_pos), th.value_counts()


def por_neuronio(soma: pd.Series, n_pos: pd.Series) -> pd.Series:
    tpos = soma.index.get_level_values("tpos")
    return soma / n_pos.reindex(tpos).to_numpy()


def proveniencia() -> dict:
    def git(*a):
        try:
            return subprocess.run(["git", *a], cwd=RAIZ, capture_output=True, text=True).stdout.strip()
        except OSError:
            return None
    return {"commit": git("rev-parse", "HEAD"), "git_sujo": bool(git("status", "--porcelain", "--", "src", "config")),
            "python": sys.version.split()[0], "pandas": pd.__version__, "numpy": np.__version__,
            "plataforma": platform.platform(), "config_sha256": sha256(ARQ_CFG),
            "data_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}


def main() -> None:
    saida = RAIZ / CFG["saida"]
    saida.mkdir(parents=True, exist_ok=True)
    pares = {"a3": [tuple(p) for p in CFG["pares_a3"]], "bussola": [tuple(p) for p in CFG["pares_bussola"]]}
    tipos_pos = {p[1] for ps in pares.values() for p in ps}
    tf = tipos_flywire()
    nf = tf.value_counts()
    fontes = {"zenodo": ler_zenodo(tf, tipos_pos), "buhmann": ler_codex("buhmann_sem_limiar", tf, tipos_pos),
              "princeton": ler_codex("princeton_sem_limiar", tf, tipos_pos)}
    hb, nh = ler_hemibrain(tipos_pos)
    pn = {k: por_neuronio(v, nf) for k, v in fontes.items()}
    pn["hemibrain"] = por_neuronio(hb, nh)
    regs = list(CFG["neuropilos"])
    linhas = []
    for familia, ps in pares.items():
        for pre, pos in ps:
            for reg in regs:
                v = {k: float(s.get((pre, pos, reg), 0.0)) for k, s in pn.items()}
                if max(v.values()) < CFG["minimo_sinapses_por_neuronio"]:
                    continue
                linhas.append({"familia": familia, "pre": pre, "pos": pos, "neuropilo": reg, **{f"{k}_por_neuronio_pos": x
                               for k, x in v.items()}, "n_pos_flywire": int(nf.get(pos, 0)),
                               "n_pos_hemibrain": int(nh.get(pos, 0))})
    df = pd.DataFrame(linhas)
    df.to_csv(saida / "por_par_neuropilo.csv", index=False)
    # entrada total por neurônio pós (todos os pré), por neurópilo
    tot = []
    for k, s in pn.items():
        t = s.groupby(level=["tpos", "reg"]).sum()
        tot += [{"fonte": k, "pos": a, "neuropilo": b, "entrada_por_neuronio_pos": float(x)} for (a, b), x in t.items()
                if b in regs]
    pd.DataFrame(tot).to_csv(saida / "entrada_total.csv", index=False)

    def mediana_razao(d, num, den):
        ok = d[(d[num] > 0) & (d[den] > 0)]
        return float((ok[num] / ok[den]).median()) if len(ok) else float("nan"), int(len(ok))

    cal = CFG["calibracao"]
    zb = df[(df["zenodo_por_neuronio_pos"] > 0)]
    c1 = float((zb["buhmann_por_neuronio_pos"] / zb["zenodo_por_neuronio_pos"] - 1).abs().median())
    a3 = df[df["familia"] == "a3"]
    c2 = {r: mediana_razao(a3[a3["neuropilo"] == r], "hemibrain_por_neuronio_pos", "buhmann_por_neuronio_pos")[0]
          for r in cal["a3_referencia"]}
    c2_ok = {r: abs(c2[r] / ref - 1) <= cal["tolerancia_a3"] for r, ref in cal["a3_referencia"].items()}
    calibracao = {"c1_dif_rel_mediana_codex_zenodo": c1, "c1_ok": c1 <= cal["dif_rel_mediana_max"],
                  "c2_hemibrain_sobre_buhmann": c2, "c2_ok": c2_ok, "passa": c1 <= cal["dif_rel_mediana_max"] and all(c2_ok.values())}
    resumo = {"natureza": "PROSPECTIVO (regra no config antes de ler)", "calibracao": calibracao}
    if calibracao["passa"]:
        leitura = {}
        for familia in pares:
            d = df[df["familia"] == familia]
            for r in regs:
                dr = d[d["neuropilo"] == r]
                ok = dr[(dr["buhmann_por_neuronio_pos"] > 0) & (dr["princeton_por_neuronio_pos"] > 0)]
                H, n = mediana_razao(ok, "hemibrain_por_neuronio_pos", "buhmann_por_neuronio_pos")
                P, _ = mediana_razao(ok, "hemibrain_por_neuronio_pos", "princeton_por_neuronio_pos")
                D, _ = mediana_razao(ok, "princeton_por_neuronio_pos", "buhmann_por_neuronio_pos")
                leitura[f"{familia}|{r}"] = {"n_par_neuropilo": n, "H_hemibrain_sobre_buhmann": H,
                                             "P_hemibrain_sobre_princeton": P, "D_princeton_sobre_buhmann": D,
                                             **(classificar(H, P) if r in ("PB", "NO") else {})}
        resumo["leitura"] = leitura
        maior = all(leitura.get(f"a3|{r}", {}).get("leitura") == "o detector explica a maior parte" for r in ("PB", "NO"))
        resumo["consequencia"] = ("propor FlyWire-Princeton + T2 pré-registrado (nova decisão do autor)" if maior else
                                  "decisão de 2026-10-25 continua; detector descartado ou só parcial como explicação")
    else:
        resumo["consequencia"] = "CALIBRAÇÃO FALHOU: leitura não feita; investigar fonte/limiar e relatar"
    resumo["lidos_cerebro_inteiro"] = LIDOS
    resumo["entradas_sha256"] = {k: v["sha256"] for k, v in CFG["arquivos"].items() if k.endswith("sem_limiar")}
    resumo["anotacoes_sha256"] = CFG["anotacoes"]["sha256"]
    resumo["proveniencia"] = proveniencia()
    resumo["config"] = CFG
    (saida / "resumo.json").write_text(json.dumps(resumo, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    print(json.dumps({k: resumo[k] for k in ("calibracao", "leitura", "consequencia") if k in resumo}, indent=1,
                     ensure_ascii=False, default=float))


if __name__ == "__main__":
    main()
