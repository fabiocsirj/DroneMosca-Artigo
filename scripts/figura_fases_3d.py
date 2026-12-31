"""Figura do artigo 1: posição 3D dos PFN e hΔB do Hemibrain, a fase de cada um e os pesos idealizados da rede B (eq. 1).

Medido: esqueletos, malhas, sinapses e fases. Regra de engenharia: o peso w0 dos painéis c e d. Só ilustração, sem simulação.
Requer scripts/baixar_morfologia_hemibrain.py. Grava artigo/figuras/figura2_fases_3d.png e .json (parâmetros e SHA-256).

  python scripts/figura_fases_3d.py
"""
import hashlib
import json
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import yaml
from scipy.spatial import cKDTree

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
MORF = RAIZ / "data/raw_local/hemibrain_v1.2/morfologia"
SIN = RAIZ / "data/raw_local/hemibrain_v1.2/sinapses_fb_v1.2.1.parquet"
FASES = RAIZ / "data/processed/fases_hemibrain/fases_fb.csv"
SAIDA = RAIZ / "artigo/figuras/figura2_fases_3d.png"
UM = 0.008                                                       # voxel de 8 nm em µm (esqueletos e sinapses)
P = {"elevacao": -22, "azimute": -80, "dist_ponte_um": 2.0, "margem_um": 4.0, "passo_malha": 6, "saidas_por_hdb": 150, "dpi": 300}   # só estética e recorte
TINTA, SEC, CINZA, LARANJA = "#191919", "#666666", "#c2c2c2", "#f47230"
# desvio (lateral, vertical) em µm do rótulo de cada glomérulo no painel a
DESVIO = {45: (-13, -5), 90: (-14, 0), 135: (-14, 7), 180: (-9, 12), 225: (-1, 15), 270: (6, 15), 315: (7, 16), 0: (11, 8),
          112.5: (16, -9), 157.5: (-11, 8), 202.5: (-9, 13), 247.5: (-7, 14), 292.5: (9, 14), 337.5: (15, 9), 22.5: (18, 4), 67.5: (17, -7)}
AZUIS = LinearSegmentedColormap.from_list("azuis", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "text.color": TINTA, "axes.labelcolor": SEC,
                     "xtick.color": SEC, "ytick.color": SEC, "axes.edgecolor": CINZA})


def girar(x):
    """Visto de trás e um pouco de baixo: esquerda do animal à esquerda, dorsal para cima (rotação própria, sem espelhar)."""
    return np.asarray(x, float) * [-1.0, 1.0, -1.0]


def cor_fase(graus, L=0.70, C=0.125):
    """Escala cíclica de luminosidade constante (OKLCH)."""
    h = np.radians(np.asarray(graus, float) + 25)
    a, b = C * np.cos(h), C * np.sin(h)
    l, m, s = (L + .3963377774 * a + .2158037573 * b) ** 3, (L - .1055613458 * a - .0638541728 * b) ** 3, (L - .0894841775 * a - 1.291485548 * b) ** 3
    rgb = np.stack([4.0767416621 * l - 3.3077115913 * m + .2309699292 * s, -1.2684380046 * l + 2.6097574011 * m - .3413193965 * s,
                    -.0041960863 * l - .7034186147 * m + 1.707614701 * s], -1).clip(0, 1)
    return np.where(rgb <= .0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - .055)


def malha(nome):
    v, f = [], []
    for ln in (MORF / f"{nome}.obj").open():
        if ln.startswith("v "):
            v.append([float(x) for x in ln.split()[1:4]])
        elif ln.startswith("f "):
            f.append([int(x.split("/")[0]) - 1 for x in ln.split()[1:4]])
    return np.array(v) / 1000, np.array(f)                       # malhas em nm


def reduzir(v, f, passo):
    """Agrupa vértices em cubos de `passo` µm: contorno mais leve para desenhar."""
    _, idx = np.unique(np.floor(v / passo).astype(int), axis=0, return_inverse=True)
    idx = idx.ravel()
    c = np.stack([np.bincount(idx, v[:, k]) for k in range(3)], 1) / np.bincount(idx)[:, None]
    g = idx[f]
    g = g[(g[:, 0] != g[:, 1]) & (g[:, 1] != g[:, 2]) & (g[:, 0] != g[:, 2])]
    return c, np.unique(np.sort(g, 1), axis=0)


def esqueleto(i):
    s = np.loadtxt(MORF / f"{i}.swc", comments="#")
    x, pai = s[:, 2:5] * UM, s[:, 6].astype(int)
    pos = {int(n): k for k, n in enumerate(s[:, 0])}
    k = np.flatnonzero(pai > 0)
    return x, np.stack([x[[pos[p] for p in pai[k]]], x[k]], 1)


def cena(ax, malhas, titulo):
    ax.computed_zorder = False
    for v, f in malhas.values():
        ax.add_collection3d(Poly3DCollection(girar(v)[f], facecolor="#898781", edgecolor="none", alpha=0.03, zorder=0))
    ax.set_axis_off()
    ax.view_init(P["elevacao"], P["azimute"])
    t = girar(np.vstack([v for v, _ in malhas.values()]))
    lo, hi = t.min(0), t.max(0)
    ax.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(lo[2], hi[2]))
    ax.set_box_aspect(hi - lo, zoom=1.3)
    ax.set_title(titulo, loc="left", fontsize=9.3, weight="bold", y=0.98)


def linhas(ax, seg, cor, lw=0.3, alpha=0.5):
    ax.add_collection3d(Line3DCollection(girar(seg), colors=[cor], lw=lw, alpha=alpha, zorder=2))


def ponto(ax, x, cor, s=16, **k):
    ax.scatter(*girar(x), s=s, color=[cor], edgecolor="white", lw=0.5, depthshade=False, zorder=10, **k)


def rotulo(ax, x, txt, desvio=(0, 0, 0), **k):
    ax.text(*(girar(x) + desvio), txt, ha="center", va="center", zorder=20,
            path_effects=[pe.withStroke(linewidth=1.6, foreground="white")], **{"fontsize": 8, **k})


def main():
    d = pd.read_csv(FASES)
    meta = json.loads(FASES.with_name("fases_fb_metadados.json").read_text())
    cp = yaml.safe_load((RAIZ / "config/etapa3.yaml").read_text())["controle_positivo"]
    sinal, kappa = meta["sinal_lateral_pb_direita"], 1 / np.radians(cp["largura_graus"]) ** 2
    cheias = {r: malha(r) for r in ("PB", "FB")}
    malhas = {r: reduzir(*m, P["passo_malha"]) for r, m in cheias.items()}
    ponte = cKDTree(cheias["PB"][0])
    s = pd.read_parquet(SIN)
    axonio = {i: np.median(g[["x", "y", "z"]].to_numpy(float), 0) * UM for i, g in s[s["lado"] == "pre"].groupby("bodyId")}
    esq = {i: esqueleto(i) for i in d["root_id"]}
    # desenha só o trecho na caixa da ponte + leque (corta as fibras até os corpos celulares); as medidas usam o traçado inteiro
    todas = np.vstack([m[0] for m in cheias.values()])
    lo, hi = todas.min(0) - P["margem_um"], todas.max(0) + P["margem_um"]
    esq = {i: (x, g[((g >= lo) & (g <= hi)).all((1, 2))]) for i, (x, g) in esq.items()}
    pfn, hdb = d[d["tipo"].str.startswith("PFN")].copy(), d[d["tipo"] == "hDeltaB"].copy()
    # ponto do PFN = mediana do traçado junto à ponte; ponto do hΔB = mediana dos sítios de saída no corpo em leque
    loc = {i: np.median(esq[i][0][ponte.query(esq[i][0])[0] < P["dist_ponte_um"]], 0) for i in pfn["root_id"]}
    loc |= {i: axonio[i] for i in hdb["root_id"]}
    pfn["alvo"] = [r.fase + sinal * cp["deslocamento_graus"][r.tipo][r.side] for r in pfn.itertuples()]
    dif = (hdb["fase_fb_pre"].to_numpy()[None] - pfn["alvo"].to_numpy()[:, None] + 180) % 360 - 180
    ex = int(np.argmin(np.where(pfn["tipo"] == "PFNd", np.abs(dif).min(1), np.inf)))   # exemplo: PFNd com um hΔB mais perto do alvo
    e, de = pfn.iloc[ex], dif[ex]
    peso = np.exp(kappa * (np.cos(np.radians(de)) - 1))

    fig = plt.figure(figsize=(6.3, 5.8))
    A = [fig.add_axes(r, projection="3d") for r in ([0, .495, .5, .47], [.5, .495, .5, .47], [0, .005, .5, .47])]
    cena(A[0], malhas, "(a) Fases dos PFN na ponte")
    for r in pfn.itertuples():
        linhas(A[0], esq[r.root_id][1], cor_fase(r.fase), alpha=0.35)
        ponto(A[0], loc[r.root_id], cor_fase(r.fase), 12)
    for f, g in pfn.groupby("fase"):
        rotulo(A[0], np.mean([loc[i] for i in g["root_id"]], 0), f"{f:g}°".replace(".", ","), (DESVIO[f][0], 0, DESVIO[f][1]))
    cena(A[1], malhas, "(b) Fases das saídas dos hΔB")
    rng = np.random.default_rng(0)
    for r in hdb.itertuples():
        linhas(A[1], esq[r.root_id][1], CINZA, 0.25, 0.35)
        g = s.loc[(s["lado"] == "pre") & (s["bodyId"] == r.root_id), ["x", "y", "z"]].to_numpy(float) * UM
        g = girar(g[rng.permutation(len(g))[:P["saidas_por_hdb"]]])
        A[1].scatter(*g.T, s=0.8, color=[cor_fase(r.fase_fb_pre)], lw=0, alpha=0.6, depthshade=False, zorder=5)
    for r in hdb.itertuples():
        ponto(A[1], loc[r.root_id], cor_fase(r.fase_fb_pre), 24)
    o = hdb.sort_values("s_fb_pre_um")
    pts = np.array([loc[i] for i in o["root_id"]])
    for f in (-180, -135, -90, -45, 0, 45, 90, 135):                   # régua de fase: inverte o mapa medido fase = a*s + c
        cand = [(f + 360 * k - meta["mapa"]["intercepto_graus"]) / meta["mapa"]["inclinacao_graus_por_um"] for k in (-1, 0, 1)]
        q = min(cand, key=abs)
        rotulo(A[1], [np.interp(q, o["s_fb_pre_um"], pts[:, k]) for k in range(3)], f"{f % 360}°", (-8 * np.sign(q) if abs(q) > 12 else 0, 0, 19 if f == -135 else 14))
    cena(A[2], malhas, "(c) Pesos de um PFNd direito")
    for k in np.argsort(peso):
        i = hdb["root_id"].iloc[k]
        linhas(A[2], esq[i][1], CINZA, 0.25, 0.25)
        ponto(A[2], loc[i], AZUIS(peso[k]), 14 + 50 * peso[k])
    linhas(A[2], esq[e.root_id][1], LARANJA, 0.6, 0.9)
    ponto(A[2], loc[e.root_id], LARANJA, 30)
    def graus(valor):
        return f"{valor:g}°".replace(".", ",").replace("-", "−")

    fig.text(.024, .401, f"Fase {graus(e.fase)}\nDeslocamento {graus(e.alvo - e.fase)}",
             va="top", linespacing=1.35, color="#923a13")
    A[2].text2D(.045, .39, f"Alvo {graus(e.alvo % 360)}", transform=A[2].transAxes,
                color="#0e3d7e", weight="bold", ha="left", va="center",
                path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
    for ax in A:
        rotulo(ax, cheias["PB"][0].mean(0), "ponte", (0, 0, 32), color=SEC, fontsize=8.5)
        rotulo(ax, cheias["FB"][0].mean(0), "corpo em leque", (47, 0, -50), color=SEC, fontsize=8.5)
    for ax in (A[0], A[2]):
        rotulo(ax, cheias["FB"][0].mean(0), "nódulos", (-37, 0, -50), color=SEC, fontsize=8.5)

    b = fig.add_axes([.59, .085, .37, .29])
    x = np.linspace(-180, 180, 721)
    b.plot(x, np.exp(kappa * (np.cos(np.radians(x)) - 1)), color=CINZA, lw=1.5, zorder=1)
    b.scatter(de, peso, s=10 + 40 * peso, c=AZUIS(peso), edgecolor="white", lw=0.5, zorder=3)
    b.set(xlim=(-185, 185), ylim=(-.05, 1.08), xticks=range(-180, 181, 90), yticks=[0, .5, 1], xlabel="Fase do hΔB menos o alvo", ylabel="Peso relativo")
    b.set_xticklabels([f"{t}°".replace("-", "−") for t in range(-180, 181, 90)])
    b.set_yticklabels(["0", "0,5", "1"])
    b.spines[["top", "right"]].set_visible(False)
    b.set_title("(d) Peso em função da fase", loc="left", fontsize=9.3, weight="bold", pad=10)
    r = fig.add_axes([.497, .65, .09, .098], projection="polar")
    t = np.linspace(0, 360, 181)
    r.bar(np.radians(t[:-1] + 1), 1, width=np.radians(2.2), bottom=1.6, color=cor_fase(t[:-1] + 1), lw=0)
    r.set(yticks=[], xticks=np.radians([0, 90, 180, 270]), ylim=(0, 2.6))
    r.set_xticklabels(["0°", "90°", "180°", "270°"], fontsize=8)
    r.tick_params(pad=-4)
    r.grid(False)
    r.spines["polar"].set_visible(False)
    r.text(0, 0, "fase", ha="center", va="center", fontsize=8.5)
    fig.savefig(SAIDA, dpi=P["dpi"], facecolor="white")
    sha = lambda q: hashlib.sha256(q.read_bytes()).hexdigest()   # noqa: E731
    SAIDA.with_suffix(".json").write_text(json.dumps(
        {"parametros": P, "sinal_lateral": sinal, "controle_positivo": cp, "n_pfn": len(pfn), "n_hdb": len(hdb),
         "exemplo": {"root_id": int(e.root_id), "tipo": e.tipo, "lado": e.side, "fase": float(e.fase), "alvo": float(e.alvo % 360)},
         "distancia_graus": np.round(de, 2).tolist(), "peso_w0": np.round(peso, 4).tolist(),
         "sha256": {str(q.relative_to(RAIZ)): sha(q) for q in (FASES, SIN, MORF / "manifesto.json")}}, indent=2, ensure_ascii=False), encoding="utf-8")
    print(e.tipo, e.side, "fase", e.fase, "alvo", e.alvo % 360, "menor distância", round(np.abs(de).min(), 1), "faces", {k: len(m[1]) for k, m in malhas.items()})


if __name__ == "__main__":
    main()
