"""Replicação no HEMIBRAIN (config/hemibrain.yaml): extrai o subcircuito da etapa 3 no MESMO formato do FlyWire.

Entrada:  exportação compacta pública do hemibrain v1.2 (data/raw_local/hemibrain_v1.2/, MD5 conferido)
Saída:    data/processed/cx_hemibrain_lim5/{neuronios.csv, arestas.csv, entradas/<camada>/, metadados.json,
          compartimentos_pfn.json} e data/processed/fases_hemibrain/fases.csv (fases pela PB; hΔB depende de posições
          de sinapses do neuPrint e fica para fases_fb.csv).
Nenhum resultado de desempenho é calculado aqui (protocolo pré-registrado).

Uso (na raiz do projeto):  python src/camada1/extrair_hemibrain.py
"""

import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[2]
CFG = yaml.safe_load((RAIZ / "config" / "hemibrain.yaml").read_text(encoding="utf-8"))
CFG_EXT = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))
PROCESSED = RAIZ / "data" / "processed"


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def glomerulo(instancia: str):
    """'PFNd(PB04)_L5_C4' -> ('left', 5); 'EPGt(PB09)_R9' -> ('right', 9); sem rótulo -> (None, None)."""
    m = re.search(r"\)_([LR])(\d)", instancia)
    if not m:
        return None, None
    return ("left" if m.group(1) == "L" else "right"), int(m.group(2))


def angulo_pb(lado: str, i: int, e: dict) -> float:
    """Indexação EPG: posições 1..18 da esquerda para a direita (L9..L1, R1..R9), 45° por posição; lado direito
    deslocado (Lyu 2022 ED Fig. 5)."""
    k = 10 - i if lado == "left" else 9 + i
    return float((e["pb_passo_graus"] * k + (e["pb_deslocamento_lado_direito_graus"] if lado == "right" else 0.0)) % 360.0)


def main() -> None:
    e = CFG["extracao"]
    lim = CFG["circuito"]["limiar_sinapses"]
    pasta = RAIZ / e["pasta_export"]
    neur = pd.read_csv(pasta / "traced-neurons.csv")
    tot = pd.read_csv(pasta / "traced-total-connections.csv")
    roi = pd.read_csv(pasta / "traced-roi-connections.csv")
    tot = tot[tot["weight"] >= lim]
    entrada_total = tot.groupby("bodyId_post")["weight"].sum()
    nt = e["nt_por_tipo"]
    sinal = CFG_EXT["sinal_neurotransmissor"]
    cin = CFG_EXT.get("cinetica_neurotransmissor", {})

    def tabela(sel: pd.DataFrame) -> pd.DataFrame:
        lados = sel["instance"].map(glomerulo)
        lado_inst = sel["instance"].str.extract(r"_([LR])$")[0].map({"L": "left", "R": "right"})
        out = pd.DataFrame({"root_id": sel["bodyId"].to_numpy(), "tipo": sel["type"].to_numpy(),
                            "cell_type": sel["type"].to_numpy(), "hemibrain_type": sel["type"].to_numpy(),
                            "instancia": sel["instance"].to_numpy(),
                            "side": [l if l else s for (l, _), s in zip(lados, lado_inst)],
                            "top_nt": sel["type"].map(nt).to_numpy(), "fonte_nt": "tipo_flywire"})
        out["sinapses_entrada_total"] = out["root_id"].map(entrada_total).fillna(0).astype(int).to_numpy()
        return out

    def arestas(df: pd.DataFrame, tipo_pre: dict) -> pd.DataFrame:
        a = df.rename(columns={"bodyId_pre": "pre_pt_root_id", "bodyId_post": "post_pt_root_id", "weight": "syn_count"})
        a["nt_pre"] = a["pre_pt_root_id"].map(tipo_pre).map(nt)
        a["sinal"] = a["nt_pre"].map(sinal)
        a["peso"] = a["sinal"] * a["syn_count"]
        a["cinetica"] = a["nt_pre"].map(lambda x: cin.get(x, "rapida"))
        return a[["pre_pt_root_id", "post_pt_root_id", "syn_count", "nt_pre", "sinal", "peso", "cinetica"]]

    sel = neur[neur["type"].fillna("").str.match(e["tipos_selecao"])]
    N = tabela(sel)
    tipo_de = dict(zip(neur["bodyId"], neur["type"]))
    ids = set(N["root_id"])
    A = arestas(tot[tot["bodyId_pre"].isin(ids) & tot["bodyId_post"].isin(ids)], tipo_de)
    dest = PROCESSED / e["circuito_saida"]
    dest.mkdir(parents=True, exist_ok=True)
    N.to_csv(dest / "neuronios.csv", index=False)
    A.to_csv(dest / "arestas.csv", index=False)
    resumo_ent = {}
    for nome, padrao in e["camadas_entrada"].items():
        c = neur[neur["type"].fillna("").str.match(padrao)]
        nc = tabela(c)
        ac = arestas(tot[tot["bodyId_pre"].isin(set(nc["root_id"])) & tot["bodyId_post"].isin(ids)], tipo_de)
        pc = dest / "entradas" / nome
        pc.mkdir(parents=True, exist_ok=True)
        nc.to_csv(pc / "neuronios.csv", index=False)
        ac.to_csv(pc / "arestas.csv", index=False)
        resumo_ent[nome] = {"n_neuronios": int(len(nc)), "n_arestas": int(len(ac)), "n_sinapses": int(ac["syn_count"].sum())}

    # fases pela PB (rótulo do glomérulo) e Delta7 pelos alvos
    F = N[["root_id", "tipo", "side"]].copy()
    gl = N["instancia"].map(glomerulo)
    F["lado_pb"] = [l for l, _ in gl]
    F["fase"] = [angulo_pb(l, i, e) if l else np.nan for l, i in gl]
    F["metodo_fase"] = np.where(F["fase"].notna(), "pb_rotulo", None)
    d7 = F["tipo"] == "Delta7"
    F.loc[d7, ["fase", "lado_pb", "metodo_fase"]] = [np.nan, None, None]
    alvos = set(F.loc[F["tipo"].str.match(e["alvos_fase_delta7"]) & F["fase"].notna(), "root_id"])
    fase_de = dict(zip(F["root_id"], F["fase"]))
    ad = A[A["pre_pt_root_id"].isin(set(F.loc[d7, "root_id"])) & A["post_pt_root_id"].isin(alvos)]
    for rid, g in ad.groupby("pre_pt_root_id"):
        z = (g["syn_count"] * np.exp(1j * np.radians(g["post_pt_root_id"].map(fase_de)))).sum()
        F.loc[F["root_id"] == rid, ["fase", "metodo_fase"]] = [float(np.degrees(np.angle(z)) % 360), "conect"]
    F = F[F["tipo"] != "hDeltaB"]          # hΔB: fase pelo axônio no FB (fase_fb_hemibrain.py -> fases_fb.csv)
    df = PROCESSED / e["pasta_fases"]
    df.mkdir(parents=True, exist_ok=True)
    F.to_csv(df / "fases.csv", index=False)

    # frações do compartimento de ganho por par de tipos (conexões por ROI; só ROIs primárias)
    cc_ = CFG["compartimentos"]
    tp = ["PFNd", "PFNv", "hDeltaB"]
    r = roi[roi["bodyId_pre"].isin(ids) & roi["bodyId_post"].isin(ids)].copy()
    r["pre"], r["pos"] = r["bodyId_pre"].map(tipo_de), r["bodyId_post"].map(tipo_de)
    r = r[r["pre"].isin(tp) & r["pos"].isin(["PFNd", "PFNv"])]
    r["ganho"] = r["roi"].str.match(cc_["roi_ganho"])
    g = r.groupby(["pre", "pos"]).apply(lambda q: pd.Series({"fr": q.loc[q["ganho"], "weight"].sum() / q["weight"].sum(),
                                                               "n": int(q["weight"].sum())}), include_groups=False)
    fr = {f"{a}|{b}": float(v) for (a, b), v in g["fr"].items()}
    nn = {f"{a}|{b}": int(v) for (a, b), v in g["n"].items()}
    (dest / "compartimentos_pfn.json").write_text(json.dumps(
        {"fonte": "traced-roi-connections.csv (ROIs primárias)", "config": cc_, "fracao_ganho": fr, "n_sinapses": nn},
        indent=2, ensure_ascii=False), encoding="utf-8")

    meta = {"gerado_em": datetime.now(timezone.utc).isoformat(), "conjunto": CFG["dados"]["conjunto"],
            "exportacao": "v1.2 (compacta pública)", "limiar_sinapses": lim, "n_neuronios": int(len(N)),
            "por_tipo": N["tipo"].value_counts().to_dict(), "n_arestas": int(len(A)), "camadas_entrada": resumo_ent,
            "sha256": {f: sha256(pasta / f) for f in ["traced-neurons.csv", "traced-total-connections.csv",
                                                      "traced-roi-connections.csv"]},
            "preregistro_sha256": json.loads((RAIZ / "resultados" / "hemibrain" / "preregistro.json").read_text())["sha256"]}
    (dest / "metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: meta[k] for k in ["n_neuronios", "por_tipo", "n_arestas", "camadas_entrada"]}, indent=1))
    print("frações de ganho:", {k: round(v, 3) for k, v in fr.items()}, nn)
    print("fases PB por tipo (n com fase):", F.groupby("tipo")["fase"].apply(lambda s: int(s.notna().sum())).to_dict())


if __name__ == "__main__":
    main()
