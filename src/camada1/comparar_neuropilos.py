"""Separar FlyWire × hemibrain, ação A3 (EXPLORATÓRIO, pós-hoc; config/separacao_flywire_hemibrain.yaml).

Sinapses por neurônio pós-sináptico, por par de tipos e neurópilo, no FlyWire v783 (tabela de sinapses, sem limiar)
e no hemibrain v1.2 (conexões por ROI). Razão hemibrain/FlyWire por neurópilo: uniforme -> escala; dependente do
neurópilo e repetida entre pares -> método de detecção.
Saída: resultados/separacao_flywire_hemibrain/A3_contagens_por_neuropilo/{por_par_neuropilo.csv, resumo.json}.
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
TODO = yaml.safe_load((RAIZ / "config" / "separacao_flywire_hemibrain.yaml").read_text(encoding="utf-8"))
CFG = TODO["A3_contagens_por_neuropilo"]
A2 = TODO["A2_lno2_revisao"]


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    saida = RAIZ / CFG["saida"]
    saida.mkdir(parents=True, exist_ok=True)
    anot = RAIZ / A2["pasta"] / A2["arquivos"]["anotacoes"]
    an = pd.read_csv(anot, sep="\t", low_memory=False)
    tf = an.set_index("root_id")["cell_type"].fillna(an.set_index("root_id")["hemibrain_type"])
    syn = RAIZ / CFG["sinapses_flywire"]
    s = pd.read_parquet(syn)
    s["tpre"], s["tpos"] = s["pre_pt_root_id"].map(tf), s["post_pt_root_id"].map(tf)
    s["reg"] = s["neuropil"].str.replace(r"_[LR]$", "", regex=True)
    hb = RAIZ / CFG["hemibrain_export"]
    th = pd.read_csv(hb / "traced-neurons.csv").set_index("bodyId")["type"]
    r = pd.read_csv(hb / "traced-roi-connections.csv")
    r["tpre"], r["tpos"] = r["bodyId_pre"].map(th), r["bodyId_post"].map(th)
    r["reg"] = r["roi"].str.replace(r"\(.*\)$", "", regex=True).str.replace(r"_[LR]$", "", regex=True)
    nf, nh = tf.value_counts(), th.value_counts()
    linhas = []
    for pre, pos in CFG["pares"]:
        f = s[(s["tpre"] == pre) & (s["tpos"] == pos)].groupby("reg").size() / nf.get(pos, np.nan)
        h = r[(r["tpre"] == pre) & (r["tpos"] == pos)].groupby("reg")["weight"].sum() / nh.get(pos, np.nan)
        d = pd.DataFrame({"flywire": f, "hemibrain": h}).fillna(0.0)
        d = d[(d["flywire"] >= CFG["minimo_sinapses_por_neuronio"]) | (d["hemibrain"] >= CFG["minimo_sinapses_por_neuronio"])]
        for reg, x in d.iterrows():
            linhas.append({"pre": pre, "pos": pos, "neuropilo": reg, "flywire_por_neuronio_pos": x["flywire"],
                           "hemibrain_por_neuronio_pos": x["hemibrain"],
                           "razao_hb_fw": x["hemibrain"] / x["flywire"] if x["flywire"] > 0 else np.inf,
                           "n_pos_flywire": int(nf.get(pos, 0)), "n_pos_hemibrain": int(nh.get(pos, 0))})
    df = pd.DataFrame(linhas)
    df.to_csv(saida / "por_par_neuropilo.csv", index=False)
    fin = df[np.isfinite(df["razao_hb_fw"])]
    por_reg = fin.groupby("neuropilo").apply(
        lambda g: {"n_pares": int(len(g)), "mediana_razao": float(g["razao_hb_fw"].median()),
                   "min": float(g["razao_hb_fw"].min()), "max": float(g["razao_hb_fw"].max()),
                   "razao_ponderada": float(g["hemibrain_por_neuronio_pos"].mul(g["n_pos_hemibrain"]).sum()
                                            / g["flywire_por_neuronio_pos"].mul(g["n_pos_flywire"]).sum())},
        include_groups=False).to_dict()
    out = {"gerado_em": datetime.now(timezone.utc).isoformat(), "exploratorio_pos_hoc": True, "desenho": CFG,
           "commit_git": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=RAIZ).stdout.strip(),
           "entradas_sha256": {"anotacoes": _sha(anot), "sinapses_flywire": _sha(syn),
                               "hemibrain_roi": _sha(hb / "traced-roi-connections.csv"),
                               "hemibrain_neuronios": _sha(hb / "traced-neurons.csv")},
           "por_neuropilo": por_reg}
    (saida / "resumo.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print(df.round(2).to_string(index=False))
    print(json.dumps(por_reg, indent=1, default=float))


if __name__ == "__main__":
    main()
