"""Replicação no hemibrain: fase dos hΔB pelo AXÔNIO no FB, com o MESMO método de fase_fb.py (config/fase_fb.yaml).

1) Baixa do neuPrint (hemibrain:v1.2.1; token em NEUPRINT_APPLICATION_CREDENTIALS, nunca gravado) as posições das
   sinapses PRÉ e PÓS no FB dos PFNd, PFNv e hΔB do circuito extraído, e guarda em data/raw_local/hemibrain_v1.2/
   (reaproveitado se já existir; checksum registrado).
2) Eixo lateral pelos sítios pré dos PFN, mapa fase_PB = a*s + c − lado*δ ajustado nos PFNd+PFNv, fase do hΔB pela
   mediana dos sítios pré (axônio); dendrito = ramo pós oposto. Sentido "direita" = sinal de δ (anatomia).
Saída: data/processed/fases_hemibrain/fases_fb.csv e fases_fb_metadados.json. Nenhum resultado de desempenho aqui.
"""

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import fase_fb as ff

RAIZ = Path(__file__).resolve().parents[2]
CFG = yaml.safe_load((RAIZ / "config" / "hemibrain.yaml").read_text(encoding="utf-8"))
E = CFG["extracao"]
PROC = RAIZ / "data" / "processed"
DESTINO = PROC / E["pasta_fases"]
RAW = RAIZ / "data" / "raw_local" / "hemibrain_v1.2" / "sinapses_fb_v1.2.1.parquet"
UM_POR_VOXEL = 0.008          # hemibrain: voxels de 8 nm


def baixar(ids: list) -> pd.DataFrame:
    from neuprint import Client, NeuronCriteria as NC, SynapseCriteria as SC, fetch_neurons, fetch_synapses
    c = Client("neuprint.janelia.org", CFG["dados"]["conjunto"])
    neur, _ = fetch_neurons(NC(bodyId=ids), client=c)
    faltam = sorted(set(ids) - set(neur["bodyId"]))
    partes = [fetch_synapses(NC(bodyId=ids), SC(rois=["FB"], type=t, primary_only=True), client=c).assign(lado=t)
              for t in ("pre", "post")]
    s = pd.concat(partes, ignore_index=True)
    s.to_parquet(RAW, index=False)
    (RAW.parent / "sinapses_fb_v1.2.1.json").write_text(json.dumps(
        {"gerado_em": datetime.now(timezone.utc).isoformat(), "conjunto": CFG["dados"]["conjunto"],
         "n_corpos_pedidos": len(ids), "corpos_ausentes_na_v1.2.1": faltam, "n_sinapses": int(len(s)),
         "sha256": hashlib.sha256(RAW.read_bytes()).hexdigest()}, indent=2), encoding="utf-8")
    return s


def main() -> None:
    cf = ff.CONFIG
    neur = pd.read_csv(PROC / E["circuito_saida"] / "neuronios.csv")
    alvo = neur[neur["tipo"].str.match(cf["tipos_mapa"]) | (neur["tipo"] == cf["tipo_leitura"])]
    ids = sorted(int(x) for x in alvo["root_id"])
    s = pd.read_parquet(RAW) if RAW.exists() else baixar(ids)
    info = json.loads((RAW.parent / "sinapses_fb_v1.2.1.json").read_text())
    print(f"sinapses no FB: {len(s)}; corpos ausentes na v1.2.1: {info['corpos_ausentes_na_v1.2.1']}")
    s[["x", "y", "z"]] = s[["x", "y", "z"]].to_numpy(dtype=float) * UM_POR_VOXEL

    def centroides(ids_, lado):
        out = {}
        for rid, g in s[(s["lado"] == lado) & s["bodyId"].isin(ids_)].groupby("bodyId"):
            if len(g) >= cf["min_sinapses_no_fb"]:
                out[rid] = g[["x", "y", "z"]].to_numpy()
        return out

    fases = pd.read_csv(DESTINO / "fases.csv")[["root_id", "fase", "lado_pb"]]
    ids_pfn = set(neur.loc[neur["tipo"].str.match(cf["tipos_curva"]), "root_id"])
    pre_pfn = centroides(ids_pfn, "pre")
    cent = np.array([np.median(p, axis=0) for p in pre_pfn.values()])
    ref = ff.eixo_linear(cent, cent.mean(axis=0))     # origem no meio dos PFN (o mapa tem intercepto)
    pre, posd = centroides(set(alvo["root_id"]), "pre"), centroides(set(alvo["root_id"]), "post")
    linhas = []
    for r in alvo.itertuples():
        sp = float(np.median(ff.coord(pre[r.root_id], ref))) if r.root_id in pre else np.nan
        sq = float(np.median(ff.coord(posd[r.root_id], ref))) if r.root_id in posd else np.nan
        if r.tipo == cf["tipo_leitura"] and r.root_id in posd and np.isfinite(sp):
            sq = ff.ramo_distante(ff.coord(posd[r.root_id], ref), sp)
        linhas.append({"root_id": r.root_id, "tipo": r.tipo, "side": r.side, "s_fb_pre_um": sp, "s_fb_pos_um": sq,
                       "n_pre_fb": len(pre.get(r.root_id, [])), "n_pos_fb": len(posd.get(r.root_id, []))})
    df = pd.DataFrame(linhas).merge(fases, on="root_id", how="left")
    m = df[df["tipo"].str.match(cf["tipos_mapa"]) & df["s_fb_pre_um"].notna() & df["fase"].notna()]
    lado = np.where(m["lado_pb"] == "right", 1.0, -1.0)
    mapa = ff.ajustar_mapa(m["s_fb_pre_um"].to_numpy(), m["fase"].to_numpy(), lado)
    por_tipo = {t: ff.ajustar_mapa(g["s_fb_pre_um"].to_numpy(), g["fase"].to_numpy(),
                                   np.where(g["lado_pb"] == "right", 1.0, -1.0)) for t, g in m.groupby("tipo")}
    a, c = mapa["inclinacao_graus_por_um"], mapa["intercepto_graus"]
    df["fase_fb_pre"] = ff.emb(a * df["s_fb_pre_um"] + c)
    df["fase_fb_pos"] = ff.emb(a * df["s_fb_pos_um"] + c)
    hb = df[df["tipo"] == cf["tipo_leitura"]]
    ax_den = pd.Series(ff.emb(hb["fase_fb_pre"] - hb["fase_fb_pos"]), index=hb.index)
    ad_m, ad_R = ff.media_circular(np.radians(ax_den.dropna()))
    ad_m = abs(np.degrees(ad_m))
    fh = np.sort(hb["fase_fb_pre"].dropna().to_numpy() % 360)
    buraco = float(np.max(np.diff(np.r_[fh, fh[0] + 360]))) if len(fh) else np.nan
    val = {"R_mapa_ok": mapa["R"] >= cf["r_min_mapa"],
           "delta_ok": abs(abs(mapa["delta_graus"]) - cf["delta_esperado_graus"]) <= cf["delta_tolerancia_graus"],
           "axonio_dendrito_ok": abs(ad_m - cf["axonio_dendrito_esperado_graus"]) <= cf["axonio_dendrito_tolerancia_graus"]}
    sinal = float(np.sign(mapa["delta_graus"]))
    print(f"Mapa PFNd+PFNv: {a:.2f}°/µm, delta {mapa['delta_graus']:+.1f}° (PB direita), R={mapa['R']:.3f}, n={mapa['n']}")
    for t, mp in por_tipo.items():
        print(f"   {t}: delta {mp['delta_graus']:+.1f}°, R={mp['R']:.3f}, n={mp['n']}")
    print(f"hΔB axônio − dendrito: {ad_m:.0f}° (R={ad_R:.2f}); hΔB com fase {hb['fase_fb_pre'].notna().sum()}/{len(hb)}; "
          f"maior buraco {buraco:.0f}°; sentido direita (sinal de δ) = {sinal:+.0f}")
    print(f"Validação: {val}")
    df.to_csv(DESTINO / "fases_fb.csv", index=False)
    (DESTINO / "fases_fb_metadados.json").write_text(json.dumps(
        {"gerado_em": datetime.now(timezone.utc).isoformat(), "metodo": "fase_fb.py (mesmo config)", "config": cf,
         "geometria_fb": {k: (np.round(v, 4).tolist() if isinstance(v, np.ndarray) else v) for k, v in ref.items()},
         "mapa": mapa, "mapa_por_tipo": por_tipo, "hdeltaB_axonio_menos_dendrito": {"media_abs_graus": ad_m, "R": ad_R},
         "maior_buraco_hdeltaB_graus": buraco, "sinal_lateral_pb_direita": sinal, "validacao": val,
         "sinapses": info}, indent=2, ensure_ascii=False, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
