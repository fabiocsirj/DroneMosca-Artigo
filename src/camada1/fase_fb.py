"""Etapa 3: fase no corpo em leque (FB) a partir das POSIÇÕES das sinapses (tabela do FlyWire).

1) Curva do leque: círculo ajustado aos centróides dos sítios PRÉ no FB dos PFN (todas as colunas).
2) Posição de cada neurônio: mediana do arco (µm) dos seus sítios pré (axônio) e pós (dendrito) no FB.
3) Mapa ajustado nos PFNd/PFNv:  fase_PB = a*s + c - lado*delta  (fase_PB da 2.1; lado = ±1).
   Validação: |delta| ≈ 45° (Lyu 2022) e sinais opostos por construção; R do ajuste.
4) Fase do hΔB = a*s_axonio + c; validação: axônio − dendrito ≈ 180°.
O SINAL de delta para a PB direita fixa, pela anatomia, o sentido "direita" no referencial do mundo
usado pela etapa 3 (deslocamento alocêntrico = H + sinal * ângulo do deslocamento no corpo).

Gera data/processed/fases_v783/fases_fb.csv e fases_fb_metadados.json;
figura em resultados/figuras/fase_anatomica/fase_fb.png/pdf.
Uso (na raiz do projeto):  python src/camada1/fase_fb.py
"""

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((RAIZ / "config" / "fase_fb.yaml").read_text(encoding="utf-8"))
VERSAO = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))["versao_flywire"]
PROC = RAIZ / "data" / "processed"
DESTINO = PROC / f"fases_v{VERSAO}"
FIG = RAIZ / "resultados" / "figuras" / "fase_anatomica"
NM_POR_UM = 1000.0


def emb(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def media_circular(ang_rad, pesos=None):
    z = np.average(np.exp(1j * ang_rad), weights=pesos)
    return float(np.angle(z)), float(np.abs(z))


def ajustar_curva(pontos: np.ndarray, centro_eb: np.ndarray) -> dict:
    c = pontos.mean(axis=0)
    _, vecs = np.linalg.eigh(np.cov((pontos - c).T))
    a1 = vecs[:, 2] if vecs[0, 2] > 0 else -vecs[:, 2]   # eixo maior para x+ (direita da mosca)
    a2 = vecs[:, 1]
    uv = np.c_[(pontos - c) @ a1, (pontos - c) @ a2]
    D, E, F = np.linalg.lstsq(np.c_[uv, np.ones(len(uv))], -(uv ** 2).sum(axis=1), rcond=None)[0]
    cc = np.array([-D / 2, -E / 2])
    raio = float(np.sqrt(cc @ cc - F))
    ref = {"centro": c, "a1": a1, "a2": a2, "centro_circulo": cc, "raio_um": raio, "sentido": 1.0,
           "residuo_mediano_um": float(np.median(np.abs(np.hypot(*(uv - cc).T) - raio)))}
    q = (centro_eb - c) @ np.c_[a1, a2] - cc
    ref["phi0"] = float(np.arctan2(q[1], q[0]))
    if arco(c + 10 * a1, ref) < arco(c, ref):
        ref["sentido"] = -1.0
    return ref


def eixo_linear(pontos: np.ndarray, centro_eb: np.ndarray) -> dict:
    c = pontos.mean(axis=0)
    _, vecs = np.linalg.eigh(np.cov((pontos - c).T))
    a1 = vecs[:, 2] if vecs[0, 2] > 0 else -vecs[:, 2]   # eixo lateral para x+ (direita da mosca)
    return {"tipo": "linear", "centro": c, "a1": a1, "zero": float((centro_eb - c) @ a1)}


def coord(pontos, ref) -> np.ndarray:
    if ref.get("tipo") == "linear":
        return (np.atleast_2d(pontos) - ref["centro"]) @ ref["a1"] - ref["zero"]
    return arco(pontos, ref)


def arco(pontos, ref) -> np.ndarray:
    q = (np.atleast_2d(pontos) - ref["centro"]) @ np.c_[ref["a1"], ref["a2"]] - ref["centro_circulo"]
    phi = np.arctan2(q[:, 1], q[:, 0])
    return ref["sentido"] * ref["raio_um"] * ((phi - ref["phi0"] + np.pi) % (2 * np.pi) - np.pi)


def ramo_distante(s_pos: np.ndarray, s_ref: float, iters: int = 20) -> float:
    """Mediana do ramo (2 grupos ao longo do arco, k-médias 1D) mais distante de s_ref. O hΔB recebe
    sinapses nos DOIS ramos (axônio e dendrito); o dendrito é o ramo oposto ao axônio."""
    c = np.array([s_pos.min(), s_pos.max()], dtype=float)
    for _ in range(iters):
        g = np.abs(s_pos[:, None] - c[None, :]).argmin(axis=1)
        c = np.array([s_pos[g == k].mean() if (g == k).any() else c[k] for k in range(2)])
    k = int(np.argmax(np.abs(c - s_ref)))
    return float(np.median(s_pos[g == k]))


def ajustar_mapa(s, fase_pb, lado) -> dict:
    """fase_pb = a*s + c - lado*delta: varre a e delta; c = média circular dos resíduos."""
    A = np.linspace(*CONFIG["inclinacao_busca_graus_por_um"], CONFIG["inclinacao_passos"])
    Dl = np.linspace(*CONFIG["delta_busca_graus"], CONFIG["delta_passos"])
    th = np.radians(fase_pb)
    melhor = None
    for d in Dl:
        res = th[None, :] - np.radians(A)[:, None] * s[None, :] + lado[None, :] * np.radians(d)
        R = np.abs(np.exp(1j * res).mean(axis=1))
        k = int(np.argmax(R))
        if melhor is None or R[k] > melhor[0]:
            melhor = (R[k], A[k], d)
    R, a, d = melhor
    c, _ = media_circular(th - np.radians(a) * s + lado * np.radians(d))
    return {"inclinacao_graus_por_um": float(a), "intercepto_graus": float(np.degrees(c)), "delta_graus": float(d),
            "R": float(R), "n": int(len(s))}


def main() -> None:
    sin = pd.read_parquet(PROC / f"sinapses_v{VERSAO}" / CONFIG["sinapses"])
    sin = sin[sin["neuropil"] == CONFIG["neuropilo"]]
    neur = pd.read_csv(PROC / f"cx_v{VERSAO}_lim1" / "neuronios.csv")
    fases = pd.read_csv(DESTINO / "fases.csv")[["root_id", "fase", "lado_pb"]]
    meta_fases = json.loads((DESTINO / "metadados.json").read_text(encoding="utf-8"))
    centro_eb = np.array(meta_fases["referencial_eb"]["centro"])
    pos = lambda df, lado: df[[f"{lado}_pt_position_{e}" for e in "xyz"]].to_numpy() / NM_POR_UM

    def centroides(ids, lado):
        out = {}
        col = f"{lado}_pt_root_id"
        for rid, g in sin[sin[col].isin(ids)].groupby(col):
            if len(g) >= CONFIG["min_sinapses_no_fb"]:
                out[rid] = pos(g, lado)
        return out

    ids_curva = set(neur.loc[neur["tipo"].str.match(CONFIG["tipos_curva"]), "root_id"])
    pre_curva = centroides(ids_curva, "pre")
    cent = np.array([np.median(p, axis=0) for p in pre_curva.values()])
    if CONFIG["coordenada"] == "linear":
        ref = eixo_linear(cent, centro_eb)
        print(f"Eixo lateral do FB a partir de {len(pre_curva)} PFN: {np.round(ref['a1'], 2)}")
    else:
        ref = ajustar_curva(cent, centro_eb)
        print(f"Curva do FB: raio {ref['raio_um']:.1f} µm, resíduo {ref['residuo_mediano_um']:.1f} µm, n={len(pre_curva)} PFN")

    linhas = []
    alvo = neur[neur["tipo"].str.match(CONFIG["tipos_mapa"]) | (neur["tipo"] == CONFIG["tipo_leitura"])]
    pre = centroides(set(alvo["root_id"]), "pre")
    posd = centroides(set(alvo["root_id"]), "post")
    for r in alvo.itertuples():
        sp = float(np.median(coord(pre[r.root_id], ref))) if r.root_id in pre else np.nan
        sq = float(np.median(coord(posd[r.root_id], ref))) if r.root_id in posd else np.nan
        if r.tipo == CONFIG["tipo_leitura"] and r.root_id in posd and np.isfinite(sp):
            sq = ramo_distante(coord(posd[r.root_id], ref), sp)   # dendrito = ramo pós oposto ao axônio
        linhas.append({"root_id": r.root_id, "tipo": r.tipo, "side": r.side, "s_fb_pre_um": sp, "s_fb_pos_um": sq,
                       "n_pre_fb": len(pre.get(r.root_id, [])), "n_pos_fb": len(posd.get(r.root_id, []))})
    df = pd.DataFrame(linhas).merge(fases, on="root_id", how="left")

    m = df[df["tipo"].str.match(CONFIG["tipos_mapa"]) & df["s_fb_pre_um"].notna() & df["fase"].notna()]
    lado = np.where(m["lado_pb"] == "right", 1.0, -1.0)
    mapa = ajustar_mapa(m["s_fb_pre_um"].to_numpy(), m["fase"].to_numpy(), lado)
    por_tipo = {t: ajustar_mapa(g["s_fb_pre_um"].to_numpy(), g["fase"].to_numpy(), np.where(g["lado_pb"] == "right", 1.0, -1.0))
                for t, g in m.groupby("tipo")}
    a, c = mapa["inclinacao_graus_por_um"], mapa["intercepto_graus"]
    df["fase_fb_pre"] = emb(a * df["s_fb_pre_um"] + c)
    df["fase_fb_pos"] = emb(a * df["s_fb_pos_um"] + c)
    hb = df[df["tipo"] == CONFIG["tipo_leitura"]]
    ax_den = pd.Series(emb(hb["fase_fb_pre"] - hb["fase_fb_pos"]), index=hb.index)
    ad_m, ad_R = media_circular(np.radians(ax_den.dropna()))
    ad_m = abs(np.degrees(ad_m))

    val = {"R_mapa_ok": mapa["R"] >= CONFIG["r_min_mapa"],
           "delta_ok": abs(abs(mapa["delta_graus"]) - CONFIG["delta_esperado_graus"]) <= CONFIG["delta_tolerancia_graus"],
           "axonio_dendrito_ok": abs(ad_m - CONFIG["axonio_dendrito_esperado_graus"]) <= CONFIG["axonio_dendrito_tolerancia_graus"]}
    sinal = float(np.sign(mapa["delta_graus"]))   # sinal do deslocamento da PB DIREITA no mapa
    print(f"Mapa PFNd+PFNv: {a:.2f}°/µm, delta {mapa['delta_graus']:+.1f}° (PB direita), R={mapa['R']:.3f}, n={mapa['n']}")
    for t, mp in por_tipo.items():
        print(f"   {t}: delta {mp['delta_graus']:+.1f}°, R={mp['R']:.3f}, n={mp['n']}")
    print(f"hΔB axônio − dendrito: |média| {ad_m:.0f}° (R={ad_R:.2f}, n={ax_den.notna().sum()}); "
          f"hΔB com fase: {hb['fase_fb_pre'].notna().sum()}/{len(hb)}")
    print(f"Validação: {val}")

    df.to_csv(DESTINO / "fases_fb.csv", index=False)
    meta = {"gerado_em": datetime.now(timezone.utc).isoformat(), "config": CONFIG,
            "geometria_fb": {k: (np.round(v, 4).tolist() if isinstance(v, np.ndarray) else v) for k, v in ref.items()},
            "mapa": mapa, "mapa_por_tipo": por_tipo,
            "hdeltaB_axonio_menos_dendrito": {"media_abs_graus": ad_m, "R": ad_R},
            "sinal_lateral_pb_direita": sinal, "validacao": val,
            "entradas": {"sinapses": hashlib.sha256((PROC / f"sinapses_v{VERSAO}" / CONFIG["sinapses"]).read_bytes()).hexdigest(),
                         "fases.csv": hashlib.sha256((DESTINO / "fases.csv").read_bytes()).hexdigest()}}
    (DESTINO / "fases_fb_metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    FIG.mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
    for (t, l), g in m.groupby(["tipo", "lado_pb"]):
        axs[0].scatter(g["s_fb_pre_um"], g["fase"], s=14, label=f"{t} PB {l}",
                       marker="o" if t == "PFNd" else "^", color="#2a78d6" if l == "left" else "#eb6834")
    xs = np.linspace(m["s_fb_pre_um"].min(), m["s_fb_pre_um"].max(), 200)
    for l, cor in ((-1, "#2a78d6"), (1, "#eb6834")):
        y = emb(a * xs + c - l * mapa["delta_graus"])
        y[np.abs(np.diff(y, prepend=y[0])) > 180] = np.nan
        axs[0].plot(xs, y, color=cor, lw=1)
    axs[0].set(xlabel=f"posição no FB ({CONFIG['coordenada']}), sítios pré (µm)", ylabel="fase pela PB (°)",
               title=f"PFN: fase PB × posição no FB (delta {mapa['delta_graus']:+.0f}°, R {mapa['R']:.2f})")
    axs[0].legend(frameon=False, fontsize=7)
    axs[1].hist(ax_den.dropna(), bins=np.arange(-180, 181, 20), color="#52514e")
    axs[1].set(xlabel="fase do axônio − fase do dendrito (°)", ylabel="hΔB", title="hΔB: axônio × dendrito no FB")
    fig.tight_layout()
    for fmt in ("png", "pdf"):
        fig.savefig(FIG / f"fase_fb.{fmt}", dpi=200, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
