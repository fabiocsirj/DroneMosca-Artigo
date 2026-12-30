"""Replicação no male CNS: fase dos hΔB pelo AXÔNIO no FB, com o MESMO método de fase_fb.py (config/fase_fb.yaml) e
o mesmo cálculo de fase_fb_hemibrain.py (copiado para não alterar o script que gerou as fases do hemibrain).

Sítios no FB vêm de data/raw_local/malecns_v0.9/sinapses_deslocamento.parquet (extrair_malecns.py):
  PRÉ = (x_pre, y_pre, z_pre) das sinapses em que o neurônio é o pré, um por T-bar (sem repetir por parceiro, como o
        fetch_synapses do neuPrint usado no hemibrain); PÓS = (x_post, ...) das sinapses em que é o pós;
  "no FB" = ROI primária do sítio pós casa com fases.roi_fb do config/malecns.yaml.
Saída: data/processed/fases_malecns/fases_fb.csv e fases_fb_metadados.json. Nenhum resultado de desempenho aqui.
"""

import json
import os
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import fase_fb as ff
from extrair_hemibrain import sha256

RAIZ = Path(__file__).resolve().parents[2]
# config/<MALECNS_CONFIG>.yaml: padrão malecns (v0.9); a v1.0 usa MALECNS_CONFIG=malecns_v1 (config/malecns_v1.yaml)
CFG = yaml.safe_load((RAIZ / "config" / f"{os.environ.get('MALECNS_CONFIG', 'malecns')}.yaml").read_text(encoding="utf-8"))
E = CFG["extracao"]
PROC = RAIZ / "data" / "processed"
DESTINO = PROC / E["pasta_fases"]
SINAPSES = RAIZ / CFG["dados"]["destino_raw"] / "sinapses_deslocamento.parquet"


def sitios_fb(s: pd.DataFrame, ids: set) -> pd.DataFrame:
    fb = s["primary_post"].fillna("").str.match(CFG["fases"]["roi_fb"])
    pre = (s.loc[fb & s["body_pre"].isin(ids), ["body_pre", "x_pre", "y_pre", "z_pre"]]
           .drop_duplicates().set_axis(["bodyId", "x", "y", "z"], axis=1).assign(lado="pre"))
    pos = (s.loc[fb & s["body_post"].isin(ids), ["body_post", "x_post", "y_post", "z_post"]]
           .set_axis(["bodyId", "x", "y", "z"], axis=1).assign(lado="post"))
    return pd.concat([pre, pos], ignore_index=True)


def main() -> None:
    cf = ff.CONFIG
    neur = pd.read_csv(PROC / E["circuito_saida"] / "neuronios.csv")
    alvo = neur[neur["tipo"].str.match(cf["tipos_mapa"]) | (neur["tipo"] == cf["tipo_leitura"])]
    s = sitios_fb(pd.read_parquet(SINAPSES), set(alvo["root_id"]))
    info = {"fonte": str(SINAPSES.relative_to(RAIZ)), "sha256": sha256(SINAPSES), "n_sitios_fb": int(len(s)),
            "n_pre": int((s["lado"] == "pre").sum()), "n_pos": int((s["lado"] == "post").sum()),
            "corpos_sem_sitio_no_fb": sorted(int(x) for x in set(alvo["root_id"]) - set(s["bodyId"]))}
    print(f"sítios no FB: {len(s)}; corpos sem sítio: {info['corpos_sem_sitio_no_fb']}")
    s[["x", "y", "z"]] = s[["x", "y", "z"]].to_numpy(dtype=float) * CFG["dados"]["um_por_voxel"]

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
