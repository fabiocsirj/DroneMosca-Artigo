"""Replicação no MALE CNS (config/malecns.yaml): extrai o subcircuito da etapa 3 no MESMO formato do hemibrain.

Entrada:  exportação oficial do FlyEM, male CNS v0.9 (flat-connectome, minconf 0,5; data/raw_local/malecns_v0.9/,
          MD5 conferido com o config): anotações, pesos por par de corpos e sinapses (posições pré/pós + ROI primária).
Saída:    data/processed/cx_malecns_lim5/{neuronios.csv, arestas.csv, entradas/<camada>/, metadados.json,
          compartimentos_pfn.json}; data/processed/fases_malecns/fases.csv (fases pela PB; hΔB em fase_fb_malecns.py);
          data/raw_local/malecns_v0.9/sinapses_deslocamento.parquet (sinapses de/para PFNd, PFNv e hΔB; fora do git).
Mesmo código de rótulo/indexação da PB e de frações por compartimento do hemibrain (extrair_hemibrain.py).
Nenhum resultado de desempenho é calculado aqui (protocolo pré-registrado).

Uso (na raiz do projeto):  python src/camada1/extrair_malecns.py
"""

import base64
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.ipc as ipc
import pyarrow.parquet as pq
import yaml

from extrair_hemibrain import angulo_pb, glomerulo, sha256

RAIZ = Path(__file__).resolve().parents[2]
# config/<MALECNS_CONFIG>.yaml: padrão malecns (v0.9); a v1.0 usa MALECNS_CONFIG=malecns_v1 (config/malecns_v1.yaml)
CFG = yaml.safe_load((RAIZ / "config" / f"{os.environ.get('MALECNS_CONFIG', 'malecns')}.yaml").read_text(encoding="utf-8"))
CFG_EXT = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))
PROCESSED = RAIZ / "data" / "processed"
RAW = RAIZ / CFG["dados"]["destino_raw"]
SINAPSES = RAW / "sinapses_deslocamento.parquet"


def arquivo(chave: str) -> Path:
    """Caminho local do arquivo do config, com o MD5 conferido (gravado em CHECKSUMS.json)."""
    a = CFG["dados"]["arquivos"][chave]
    p = RAW / Path(a["objeto"]).name
    ck = RAW / "CHECKSUMS.json"
    reg = json.loads(ck.read_text()) if ck.exists() else {}
    if p.name not in reg or reg[p.name]["tamanho"] != p.stat().st_size:
        h = hashlib.md5()
        with open(p, "rb") as f:
            for b in iter(lambda: f.read(1 << 24), b""):
                h.update(b)
        md5 = base64.b64encode(h.digest()).decode()
        if md5 != a["md5"]:
            raise ValueError(f"{p.name}: md5 {md5} != {a['md5']} do config")
        reg[p.name] = {"md5_b64": md5, "sha256": sha256(p), "tamanho": p.stat().st_size,
                       "objeto": f"gs://{CFG['dados']['bucket']}/{a['objeto']}", "geracao": a["geracao"]}
        ck.write_text(json.dumps(reg, indent=2), encoding="utf-8")
    return p


def filtrar_sinapses(ids: set) -> pd.DataFrame:
    """Sinapses com pré OU pós em `ids` (PFNd, PFNv, hΔB), lidas lote a lote do arquivo Arrow (sem carregar tudo)."""
    if SINAPSES.exists():
        return pd.read_parquet(SINAPSES)
    alvo = pa.array(sorted(ids), type=pa.int64())
    partes = []
    with pa.memory_map(str(arquivo("sinapses"))) as f:
        r = ipc.open_file(f)
        for i in range(r.num_record_batches):
            b = r.get_batch(i)
            m = pc.or_(pc.is_in(b["body_pre"], value_set=alvo), pc.is_in(b["body_post"], value_set=alvo))
            b = b.filter(m)
            if b.num_rows:
                partes.append(pa.Table.from_batches([b]).cast(pa.schema(
                    [pa.field(n, pa.string() if n == "primary_post" else t) for n, t in
                     zip(b.schema.names, b.schema.types)])))
    t = pa.concat_tables(partes)
    pq.write_table(t, SINAPSES)
    return t.to_pandas()


def main() -> None:
    e = CFG["extracao"]
    lim = CFG["circuito"]["limiar_sinapses"]
    anot = pd.read_feather(arquivo("anotacoes"))
    neur = pd.DataFrame({"bodyId": anot["bodyId"].astype(np.int64), "type": anot["type"],
                         "instance": anot["instance"].fillna("").astype(str)})
    pesos = pd.read_feather(arquivo("pesos"))
    tot = pesos[pesos["weight"] >= lim].rename(columns={"body_pre": "bodyId_pre", "body_post": "bodyId_post"})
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
        pc_ = dest / "entradas" / nome
        pc_.mkdir(parents=True, exist_ok=True)
        nc.to_csv(pc_ / "neuronios.csv", index=False)
        ac.to_csv(pc_ / "arestas.csv", index=False)
        resumo_ent[nome] = {"n_neuronios": int(len(nc)), "n_arestas": int(len(ac)), "n_sinapses": int(ac["syn_count"].sum())}

    # fases pela PB (rótulo do glomérulo) e Delta7 pelos alvos — idêntico ao hemibrain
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
    F = F[F["tipo"] != "hDeltaB"]          # hΔB: fase pelo axônio no FB (fase_fb_malecns.py -> fases_fb.csv)
    df = PROCESSED / e["pasta_fases"]
    df.mkdir(parents=True, exist_ok=True)
    F.to_csv(df / "fases.csv", index=False)

    # frações do compartimento de ganho por par de tipos: ROI primária do sítio pós de cada sinapse (no hemibrain:
    # conexões por ROI primária, sem limiar) — mesma regra
    tp = ["PFNd", "PFNv", "hDeltaB"]
    ids_d = set(N.loc[N["tipo"].isin(tp), "root_id"])
    s = filtrar_sinapses(ids_d)
    r = s[s["body_pre"].isin(ids_d) & s["body_post"].isin(ids_d)].copy()
    r["pre"], r["pos"] = r["body_pre"].map(tipo_de), r["body_post"].map(tipo_de)
    r = r[r["pos"].isin(["PFNd", "PFNv"])]
    r["ganho"] = r["primary_post"].fillna("").str.match(CFG["compartimentos"]["roi_ganho"])
    g = r.groupby(["pre", "pos"])["ganho"].agg(["mean", "size"])
    fr = {f"{a}|{b}": float(v) for (a, b), v in g["mean"].items()}
    nn = {f"{a}|{b}": int(v) for (a, b), v in g["size"].items()}
    (dest / "compartimentos_pfn.json").write_text(json.dumps(
        {"fonte": f"syn-partners (ROI primária do sítio pós), {CFG['dados'].get('exportacao', 'male CNS v0.9 minconf 0,5')}", "config": CFG["compartimentos"],
         "fracao_ganho": fr, "n_sinapses": nn,
         "rois_primarias_vistas": r["primary_post"].fillna("<na>").value_counts().to_dict()},
        indent=2, ensure_ascii=False), encoding="utf-8")

    # conferência: as contagens por par da tabela de sinapses batem com a tabela de pesos (mesma exportação)?
    cont = s.groupby(["body_pre", "body_post"]).size()
    Ad = A[A["pre_pt_root_id"].isin(ids_d) & A["post_pt_root_id"].isin(ids_d)]
    dif = (Ad.set_index(["pre_pt_root_id", "post_pt_root_id"])["syn_count"]
           - cont.reindex(list(zip(Ad["pre_pt_root_id"], Ad["post_pt_root_id"]))).to_numpy()).abs()

    pre = json.loads((RAIZ / CFG["extracao"]["saida_resultados"] / "preregistro.json").read_text())
    meta = {"gerado_em": datetime.now(timezone.utc).isoformat(), "conjunto": CFG["dados"]["conjunto"],
            "exportacao": CFG["dados"].get("exportacao", "FlyEM flat-connectome v0.9, minconf 0,5"), "limiar_sinapses": lim, "n_neuronios": int(len(N)),
            "por_tipo": N["tipo"].value_counts().to_dict(), "n_arestas": int(len(A)), "camadas_entrada": resumo_ent,
            "arquivos": json.loads((RAW / "CHECKSUMS.json").read_text()),
            "sinapses_deslocamento": {"n": int(len(s)), "sha256": sha256(SINAPSES)},
            "conferencia_pesos_vs_sinapses": {"arestas_deslocamento": int(len(Ad)), "max_dif_abs": float(dif.max()),
                                              "n_diferentes": int((dif > 0).sum())},
            "preregistro_sha256": pre["sha256"]}
    (dest / "metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({k: meta[k] for k in ["n_neuronios", "por_tipo", "n_arestas", "camadas_entrada",
                                           "conferencia_pesos_vs_sinapses"]}, indent=1))
    print("frações de ganho:", {k: round(v, 3) for k, v in fr.items()}, nn)
    print("fases PB por tipo (n com fase):", F.groupby("tipo")["fase"].apply(lambda q: int(q.notna().sum())).to_dict())


if __name__ == "__main__":
    main()
