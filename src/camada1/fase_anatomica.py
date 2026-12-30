"""Camada 2, sub-etapa 2.1: fase anatômica dos neurônios do anel da bússola.

A fase é o ângulo preferido de cada neurônio (onde ele "vê" o pico de direção). É derivada da
MORFOLOGIA (esqueletos FlyWire v783 dentro das malhas JFRC2 da EB e da PB), exceto no Delta7,
que vem da conectividade. Serve só para posicionar entradas e ler o pico; não entra nos pesos.

Gera:
  data/processed/fases_v783/fases.csv         — fase por neurônio, método e qualidade
  data/processed/fases_v783/metadados.json    — configuração, checksums, ajustes e validação
  resultados/figuras/fase_anatomica/validacao_fase.png/pdf

Validação (ver config/fase_anatomica.yaml): mapa PB→EB dos EPG e deslocamento dos PEN.

Pré-requisitos: extrair_complexo_central.py e baixar_morfologia.py.
Uso (na raiz do projeto):  python src/camada1/fase_anatomica.py
"""

import hashlib
import json
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from visualizar_3d import DIR_ESQUELETOS, ZIP_NEUROPILOS, ler_esqueleto, ler_neuropilo
from visualizar_complexo_central import CONFIG as CONFIG_VIS, TINTA_2, salvar

RAIZ = Path(__file__).resolve().parents[2]
PROCESSED = RAIZ / "data" / "processed"
FIGURAS = RAIZ / "resultados" / "figuras" / "fase_anatomica"
CONFIG = yaml.safe_load((RAIZ / "config" / "fase_anatomica.yaml").read_text(encoding="utf-8"))
VERSAO = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))["versao_flywire"]
DESTINO = PROCESSED / f"fases_v{VERSAO}"
COR_LADO = {"left": CONFIG_VIS["cor_modulo"]["Bússola"], "right": "#eb6834"}


def sha256(caminho: Path) -> str:
    return hashlib.sha256(caminho.read_bytes()).hexdigest()


def media_circular(angulos_rad: np.ndarray, pesos=None) -> tuple[float, float]:
    """Devolve (ângulo médio em rad, comprimento resultante R em 0..1)."""
    z = np.average(np.exp(1j * angulos_rad), weights=pesos)
    return float(np.angle(z)), float(np.abs(z))


def embrulhar_graus(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


# ---------------------------------------------------------------- geometria das malhas
def dentro_da_malha(pontos: np.ndarray, vert: np.ndarray, faces: np.ndarray) -> np.ndarray:
    """Paridade de cruzamentos de um raio (Möller–Trumbore vetorizado)."""
    d = np.asarray(CONFIG["direcao_raio"], dtype=float)
    d /= np.linalg.norm(d)
    v0, v1, v2 = vert[faces[:, 0]], vert[faces[:, 1]], vert[faces[:, 2]]
    e1, e2 = v1 - v0, v2 - v0
    h = np.cross(d, e2)
    a = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(a) > 1e-12
    v0, e1, e2, h, a = v0[ok], e1[ok], e2[ok], h[ok], a[ok]
    f = 1.0 / a
    dentro = np.zeros(len(pontos), dtype=bool)
    for ini in range(0, len(pontos), CONFIG["pontos_por_bloco"]):
        p = pontos[ini:ini + CONFIG["pontos_por_bloco"]]
        s = p[:, None, :] - v0[None, :, :]
        u = f * np.einsum("pfk,fk->pf", s, h)
        q = np.cross(s, e1[None, :, :])
        v = f * np.einsum("k,pfk->pf", d, q)
        t = f * np.einsum("fk,pfk->pf", e2, q)
        cruza = (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)
        dentro[ini:ini + len(p)] = cruza.sum(axis=1) % 2 == 1
    return dentro


def referencial_eb(vert: np.ndarray) -> dict:
    """Centro e eixos do plano da EB: e1 ~ lado direito da mosca (x+), e2 ~ dorsal (y−)."""
    c = vert.mean(axis=0)
    _, vecs = np.linalg.eigh(np.cov((vert - c).T))
    n = vecs[:, 0]  # menor variação = normal ao anel
    e1 = np.array([1.0, 0.0, 0.0]) - n * n[0]
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    if e2[1] > 0:  # y cresce para ventral; queremos e2 apontando para dorsal
        e2 = -e2
    return {"centro": c, "normal": n, "e1": e1, "e2": e2}


def referencial_pb(vert: np.ndarray, centro_eb: np.ndarray) -> dict:
    """Círculo ajustado à PB no plano dos dois maiores eixos; a posição é medida em arco."""
    c = vert.mean(axis=0)
    _, vecs = np.linalg.eigh(np.cov((vert - c).T))
    a1 = vecs[:, 2] if vecs[0, 2] > 0 else -vecs[:, 2]  # eixo maior, orientado para x+
    a2 = vecs[:, 1]
    uv = np.c_[(vert - c) @ a1, (vert - c) @ a2]
    D, E, F = np.linalg.lstsq(np.c_[uv, np.ones(len(uv))], -(uv ** 2).sum(axis=1), rcond=None)[0]
    uc, wc = -D / 2, -E / 2
    raio = float(np.sqrt(uc ** 2 + wc ** 2 - F))
    ref = {"centro": c, "a1": a1, "a2": a2, "centro_circulo": np.array([uc, wc]), "raio_um": raio,
           "residuo_mediano_um": float(np.median(np.abs(np.hypot(uv[:, 0] - uc, uv[:, 1] - wc) - raio)))}
    ref["phi0"] = 0.0
    ref["sentido"] = 1.0
    ref["phi0"] = float(np.arctan2(*(((centro_eb - c) @ np.c_[a1, a2]) - ref["centro_circulo"])[::-1]))
    if arco_pb(c + 10 * a1, ref) < 0:  # garante + para a direita da mosca
        ref["sentido"] = -1.0
    return ref


def arco_pb(pontos: np.ndarray, ref: dict) -> np.ndarray:
    """Posição em arco (µm) ao longo da PB: 0 na linha média, + para a direita da mosca."""
    q = (np.atleast_2d(pontos) - ref["centro"]) @ np.c_[ref["a1"], ref["a2"]] - ref["centro_circulo"]
    phi = np.arctan2(q[:, 1], q[:, 0])
    return ref["sentido"] * ref["raio_um"] * ((phi - ref["phi0"] + np.pi) % (2 * np.pi) - np.pi)


# ---------------------------------------------------------------- medidas por neurônio
def nos_nos_neuropilos(root_id, malhas) -> dict:
    """Nós do esqueleto dentro de cada malha (chave -> array de pontos em µm)."""
    vert, _ = ler_esqueleto(root_id)
    out = {}
    for chave, (mv, mf) in malhas.items():
        lo, hi = mv.min(axis=0), mv.max(axis=0)
        cand = vert[np.all((vert >= lo) & (vert <= hi), axis=1)]
        out[chave] = cand[dentro_da_malha(cand, mv, mf)] if len(cand) else cand
    return out


def centro_do_anel_epg(nos: dict, ids_epg, ref_eb: dict) -> tuple[np.ndarray, dict]:
    """Círculo (mínimos quadrados) ajustado aos centróides dos ramos dos EPG na EB, no plano da EB."""
    cent = np.array([nos[i]["eb"].mean(axis=0) for i in ids_epg
                     if len(nos[i]["eb"]) >= CONFIG["min_nos_no_neuropilo"]])
    uv = np.c_[(cent - ref_eb["centro"]) @ ref_eb["e1"], (cent - ref_eb["centro"]) @ ref_eb["e2"]]
    D, E, F = np.linalg.lstsq(np.c_[uv, np.ones(len(uv))], -(uv ** 2).sum(axis=1), rcond=None)[0]
    uc, wc = -D / 2, -E / 2
    raio = float(np.sqrt(uc ** 2 + wc ** 2 - F))
    novo = ref_eb["centro"] + uc * ref_eb["e1"] + wc * ref_eb["e2"]
    info = {"deslocamento_do_centro_da_malha_um": [float(uc), float(wc)], "raio_um": raio, "n_epg": int(len(cent)),
            "residuo_radial_mediano_um": float(np.median(np.abs(np.hypot(uv[:, 0] - uc, uv[:, 1] - wc) - raio)))}
    return novo, info


def medir_neuronio(root_id, nos: dict, ref_eb, ref_pb) -> dict:
    out = {"root_id": root_id}
    for chave, pts in nos.items():
        out[f"n_nos_{chave}"] = len(pts)
        valido = len(pts) >= CONFIG["min_nos_no_neuropilo"]
        if chave == "eb":
            rel = pts - ref_eb["centro"]
            ang = np.arctan2(rel @ ref_eb["e2"], rel @ ref_eb["e1"])
            m, r = media_circular(ang) if valido else (np.nan, np.nan)
            out.update(fase_eb=np.degrees(m), r_eb=r)
        else:
            s = arco_pb(pts, ref_pb) if len(pts) else np.array([])
            out["pos_pb_um"] = float(np.median(s)) if valido else np.nan
            out["espalhamento_pb_um"] = float(np.subtract(*np.percentile(s, [75, 25]))) if valido else np.nan
    return out


def ajustar_mapa(s: np.ndarray, teta_graus: np.ndarray) -> dict:
    """Ajuste circular-linear teta = a*s + b: varre a, maximiza o R dos resíduos."""
    lo, hi = CONFIG["inclinacao_busca_graus_por_um"]
    incl = np.linspace(lo, hi, CONFIG["inclinacao_passos"])
    teta = np.radians(teta_graus)
    R = np.abs(np.exp(1j * (teta[None, :] - np.radians(incl)[:, None] * s[None, :])).mean(axis=1))
    k = int(np.argmax(R))
    a = incl[k]
    b, r = media_circular(teta - np.radians(a) * s)
    return {"inclinacao_graus_por_um": float(a), "intercepto_graus": float(np.degrees(b)), "R": float(r),
            "cobertura_graus": float(abs(a) * (s.max() - s.min())), "n": int(len(s))}


def main() -> None:
    pasta = PROCESSED / f"cx_v{VERSAO}_lim{CONFIG['limiar_neuronios']}"
    neur = pd.read_csv(pasta / "neuronios.csv")
    neur = neur[neur["tipo"].str.match(CONFIG["padrao_tipos"])].reset_index(drop=True)
    faltam = set(neur["tipo"]) - set(CONFIG["fonte_fase"])
    if faltam:
        raise ValueError(f"tipos sem fonte_fase definida: {sorted(faltam)}")

    z = zipfile.ZipFile(ZIP_NEUROPILOS)
    malhas = {"eb": ler_neuropilo(z, CONFIG["neuropilo_anel"]), "pb": ler_neuropilo(z, CONFIG["neuropilo_barra"])}
    ref_eb = referencial_eb(malhas["eb"][0])

    print(f"Medindo {len(neur)} neurônios do anel (esqueletos em {DIR_ESQUELETOS}) ...")
    nos = {i: nos_nos_neuropilos(i, malhas) for i in neur["root_id"]}
    info_centro = {"metodo": CONFIG["centro_anel"]}
    if CONFIG["centro_anel"] == "epg":
        ids_epg = neur.loc[neur["tipo"].isin(["EPG", "EPGt"]), "root_id"]
        ref_eb["centro"], extra = centro_do_anel_epg(nos, ids_epg, ref_eb)
        info_centro.update(extra)
        print(f"Centro do anel ajustado aos EPG: deslocado {np.hypot(*extra['deslocamento_do_centro_da_malha_um']):.1f} µm "
              f"do centro da malha; raio {extra['raio_um']:.1f} µm; resíduo {extra['residuo_radial_mediano_um']:.1f} µm")
    elif CONFIG["centro_anel"] != "malha":
        raise ValueError(f"centro_anel desconhecido: {CONFIG['centro_anel']}")
    ref_pb = referencial_pb(malhas["pb"][0], ref_eb["centro"])
    med = pd.DataFrame([medir_neuronio(i, nos[i], ref_eb, ref_pb) for i in neur["root_id"]])
    df = neur[["root_id", "tipo", "side"]].merge(med, on="root_id")
    df["lado_pb"] = np.where(df["pos_pb_um"] < 0, "left", np.where(df["pos_pb_um"] > 0, "right", None))

    # 1) Mapa PB -> EB ajustado nos EPG, por lado da PB
    epg = df[df["tipo"].isin(["EPG", "EPGt"]) & df["fase_eb"].notna() & df["pos_pb_um"].notna()]
    mapas = {lado: ajustar_mapa(g["pos_pb_um"].to_numpy(), g["fase_eb"].to_numpy())
             for lado, g in epg.groupby("lado_pb")}
    for lado, m in mapas.items():
        a = np.sort(epg.loc[epg["lado_pb"] == lado, "fase_eb"].to_numpy() % 360)
        m["maior_buraco_eb_graus"] = float(np.diff(np.r_[a, a[0] + 360]).max())
        m["cobertura_eb_graus"] = 360.0 - m["maior_buraco_eb_graus"]
        m["aprovado"] = bool(m["R"] >= CONFIG["r_min_mapa_epg"] and m["maior_buraco_eb_graus"] < CONFIG["buraco_max_graus"])
        print(f"Mapa PB→EB (EPG, PB {lado}): {m['inclinacao_graus_por_um']:.2f}°/µm, R={m['R']:.3f}, "
              f"cobertura na EB {m['cobertura_eb_graus']:.0f}° (maior buraco {m['maior_buraco_eb_graus']:.0f}°), "
              f"n={m['n']} -> {'OK' if m['aprovado'] else 'REPROVADO'}")

    def fase_pb(linha):
        m = mapas.get(linha["lado_pb"])
        if m is None or np.isnan(linha["pos_pb_um"]):
            return np.nan
        return float(embrulhar_graus(m["inclinacao_graus_por_um"] * linha["pos_pb_um"] + m["intercepto_graus"]))
    df["fase_pb"] = df.apply(fase_pb, axis=1)

    # 2) Fase canônica por tipo (eb / pb), depois conectividade (Delta7)
    df["metodo_fase"] = df["tipo"].map(CONFIG["fonte_fase"])
    df["fase"] = np.where(df["metodo_fase"] == "eb", df["fase_eb"],
                          np.where(df["metodo_fase"] == "pb", df["fase_pb"], np.nan))
    arestas = pd.read_csv(pasta / "arestas.csv", usecols=["pre_pt_root_id", "post_pt_root_id", "syn_count"])
    fase_parc = df.loc[df["tipo"].str.match(CONFIG["parceiros_conectividade"]) & df["fase"].notna()].set_index("root_id")["fase"]
    df["fase_conect"], df["r_conect"] = np.nan, np.nan
    for i in df.index[df["metodo_fase"] == "conectividade"]:
        sai = arestas[(arestas["pre_pt_root_id"] == df.at[i, "root_id"]) & arestas["post_pt_root_id"].isin(fase_parc.index)]
        if len(sai):
            m, r = media_circular(np.radians(sai["post_pt_root_id"].map(fase_parc).to_numpy()), sai["syn_count"].to_numpy())
            df.at[i, "fase_conect"], df.at[i, "r_conect"] = np.degrees(m), r
    df.loc[df["metodo_fase"] == "conectividade", "fase"] = df["fase_conect"]

    # 3) Validação 2: deslocamento EB − PB dos PEN, por tipo e lado da PB
    pen = df[df["tipo"].str.match("^PEN") & df["fase_eb"].notna() & df["fase_pb"].notna()].copy()
    pen["desloc"] = embrulhar_graus(pen["fase_eb"] - pen["fase_pb"])
    desloc = {}
    for (tipo, lado), g in pen.groupby(["tipo", "lado_pb"]):
        m, r = media_circular(np.radians(g["desloc"].to_numpy()))
        desloc[f"{tipo}|{lado}"] = {"media_graus": float(np.degrees(m)), "R": r, "n": int(len(g))}
        print(f"Deslocamento EB−PB {tipo}, PB {lado}: {np.degrees(m):+.0f}° (R={r:.2f}, n={len(g)})")
    sinais = {lado: np.sign(np.mean([v["media_graus"] for k, v in desloc.items() if k.endswith(lado)]))
              for lado in ("left", "right")}
    pen_ok = bool(sinais["left"] * sinais["right"] < 0)
    # Tipos com fase por conectividade (Delta7) cobrem a PB inteira: a mediana da posição não define lado.
    geo = df[df["lado_pb"].notna() & (df["metodo_fase"] != "conectividade")]
    concord_side = float((geo["lado_pb"] == geo["side"]).mean())
    print(f"PEN com deslocamentos de sinais opostos nos dois lados: {'sim' if pen_ok else 'NÃO'}")
    print(f"Concordância lado da PB (geometria) x coluna side, sem Delta7: {concord_side:.0%} (n={len(geo)})")
    fe = df.loc[df["tipo"].isin(["EPG", "EPGt"]), "fase_eb"].dropna().to_numpy() % 360
    cont_setor, _ = np.histogram(fe, bins=np.arange(0, 361, 45))
    print(f"EPG por setor de 45° da EB: {cont_setor.tolist()}")
    sem_fase = df[df["fase"].isna()]
    print(f"Neurônios sem fase: {len(sem_fase)} {sem_fase['tipo'].value_counts().to_dict()}")

    # Saídas
    DESTINO.mkdir(parents=True, exist_ok=True)
    df.to_csv(DESTINO / "fases.csv", index=False)
    meta = {
        "gerado_em": datetime.now(timezone.utc).isoformat(),
        "config": CONFIG,
        "referencial_eb": {k: np.round(v, 4).tolist() for k, v in ref_eb.items()},
        "centro_anel": info_centro,
        "referencial_pb": {k: (np.round(v, 4).tolist() if isinstance(v, np.ndarray) else v) for k, v in ref_pb.items()},
        "mapa_pb_eb_epg": mapas,
        "deslocamento_pen": desloc,
        "validacao": {"mapa_epg_aprovado": all(m["aprovado"] for m in mapas.values()),
                      "pen_sinais_opostos": pen_ok, "concordancia_lado_pb_side": concord_side},
        "n_sem_fase": int(len(sem_fase)),
        "epg_por_setor_45_graus": cont_setor.tolist(),
        "entradas": {"neuronios.csv": sha256(pasta / "neuronios.csv"), "arestas.csv": sha256(pasta / "arestas.csv"),
                     "CHECKSUMS_morfologia.json": sha256(RAIZ / "data" / "raw" / "CHECKSUMS_morfologia.json")},
    }
    (DESTINO / "metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    figura(df, mapas, pen)
    print(f"Fases em {DESTINO}; figura em {FIGURAS}")


def figura(df, mapas, pen) -> None:
    FIGURAS.mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
    epg = df[df["tipo"].isin(["EPG", "EPGt"])]
    ax = axs[0]
    for lado, g in epg.groupby("lado_pb"):
        ax.scatter(g["pos_pb_um"], g["fase_eb"], s=18, color=COR_LADO[lado], label=f"PB {lado}")
        m = mapas[lado]
        x = np.linspace(g["pos_pb_um"].min(), g["pos_pb_um"].max(), 200)
        y = embrulhar_graus(m["inclinacao_graus_por_um"] * x + m["intercepto_graus"])
        y[np.abs(np.diff(y, prepend=y[0])) > 180] = np.nan
        ax.plot(x, y, color=COR_LADO[lado], lw=1, alpha=0.7)
    ax.set(xlabel="posição em arco ao longo da PB (µm; 0 = linha média)", ylabel="ângulo na EB (°)",
           title="EPG: mapa PB → EB (ajuste circular-linear)", ylim=(-185, 185))
    ax.legend(frameon=False)

    ax = axs[1]
    ax.scatter(df["fase_pb"], df["fase_eb"], s=8, color=TINTA_2, alpha=0.25, label="todos com PB e EB")
    for lado, g in pen.groupby("lado_pb"):
        ax.scatter(g["fase_pb"], g["fase_eb"], s=18, color=COR_LADO[lado], label=f"PEN, PB {lado}")
    ax.plot([-180, 180], [-180, 180], color=TINTA_2, lw=0.8, ls="--")
    ax.set(xlabel="fase pela PB (°)", ylabel="ângulo na EB (°)", title="Fase pela PB × ângulo na EB",
           xlim=(-185, 185), ylim=(-185, 185))
    ax.legend(frameon=False, fontsize=8)

    ax = axs[2]
    bins = np.arange(-180, 181, 15)
    for lado, g in pen.groupby("lado_pb"):
        ax.hist(g["desloc"], bins=bins, color=COR_LADO[lado], alpha=0.6, label=f"PB {lado}")
    ax.axvline(0, color=TINTA_2, lw=0.8, ls="--")
    ax.set(xlabel="ângulo na EB − fase pela PB (°)", ylabel="neurônios", title="PEN: deslocamento EB − PB")
    ax.legend(frameon=False)
    fig.suptitle(f"Fase anatômica do anel da bússola (FlyWire v{VERSAO}; esqueletos nas malhas JFRC2)")
    fig.tight_layout()
    salvar(fig, FIGURAS, "validacao_fase")


if __name__ == "__main__":
    main()
