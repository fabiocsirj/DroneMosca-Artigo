"""Figuras 2 e 3 do artigo, desenhadas a partir dos dados arquivados. Não simula nem recalcula decisões.

  python scripts/figuras_artigo.py
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
AQUI = RAIZ / "artigo/figuras"
FINAL = RAIZ / "resultados/interface_fiacao/final"
EXPL = RAIZ / "resultados/interface_fiacao/etapa2_leituras.csv"
AZUL, LARANJA = "#257de0", "#f47230"                           # controle, conectividade medida
TINTA, SEC, GRADE, EIXO = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
NOME = {"hemibrain": "Hemibrain", "malecns": "Male CNS"}
SORTEADAS = {"pesos_embaralhados": "embaralhamento global", "religado_graus": "religação por graus",
             "embaralhado_blocos": "embaralhamento em blocos", "religado_blocos": "religação em blocos"}
UNICAS = {"uniforme_global": "uniforme global", "uniforme_blocos": "uniforme por par de tipos"}
FAM = {**SORTEADAS, **UNICAS}
DIRECOES = {"frente": "frente", "obliquo": "oblíqua\nà frente", "lateral": "lateral", "obliquo_tras": "oblíqua\npara trás", "tras": "para trás"}
PCT = "erro (% da distância)"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": TINTA, "axes.labelcolor": SEC, "xtick.color": SEC,
                     "ytick.color": SEC, "axes.edgecolor": EIXO, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRADE, "grid.linewidth": 0.8, "axes.axisbelow": True, "axes.titlesize": 10, "axes.titlelocation": "left",
                     "figure.dpi": 160, "legend.frameon": False})
L_D = Line2D([], [], color=LARANJA, lw=2, label="conectividade medida (D)")
L_REDE = Line2D([], [], color=AZUL, marker="o", ls="", ms=5, label="uma rede de controle")
L_MED = Line2D([], [], color=TINTA, lw=2, label="mediana da família")


def salvar(f, nome, topo=0.94):
    f.tight_layout(rect=(0, 0, 1, topo))
    f.savefig(AQUI / nome)
    plt.close(f)


def faixa(ax, v, i):
    v = np.asarray(v, float)
    if len(v) == 1:
        ax.scatter(v, [i], s=34, color=AZUL, lw=0, zorder=2)
        return
    j = np.random.default_rng(0).uniform(-0.24, 0.24, len(v))
    ax.scatter(v, i + j, s=14, color=AZUL, alpha=0.4, lw=0, zorder=2)
    ax.plot([np.median(v)] * 2, [i - 0.36, i + 0.36], color=TINTA, lw=2, zorder=3)


def linhas(ax, nomes):
    ax.set_yticks(range(len(nomes)), nomes)
    ax.set_ylim(len(nomes) - 0.4, -0.6)
    ax.grid(axis="y", visible=False)


def regime():
    d = pd.read_csv(FINAL / "regime.csv.gz")
    d = d[d["comparacao"] == "B"]                                # "B" aqui é a comparação com recalibração, não o modelo B
    e = pd.read_csv(EXPL)
    e = e[(e["leitura"] == "L3") & (e["nivel"] == "B") & (e["tipo"] == "interface_fixa")].set_index("conjunto")
    f, ax = plt.subplots(2, 2, figsize=(9.5, 6.6), sharey=True, sharex="col")
    for i, cj in enumerate(NOME):
        for j, (m, t) in enumerate((("erro_cruzeiro", "voo frontal"), ("erro_geral", "grade multidirecional"))):
            a, x = ax[i, j], d[d["conjunto"] == cj]
            for k, fam in enumerate(FAM):
                faixa(a, x[x["familia"] == fam][m], k)
            a.scatter([e.loc[cj, m]], [len(FAM)], marker="D", s=36, color=TINTA, zorder=3)
            a.axvline(float(x[x["familia"] == "medida"][m].iloc[0]), color=LARANJA, lw=2, zorder=1)
            a.set_xscale("log")
            q = [2, 5, 10, 20, 50, 100] if j == 0 else [5, 10, 20, 50, 100, 200]
            a.set_xticks(q, [str(z) for z in q])
            a.minorticks_off()
            a.set_title(f"{NOME[cj]} · {t}")
            linhas(a, [*FAM.values(), "pesos idealizados (B)"])
            if i:
                a.set_xlabel(f"{PCT}, escala log")
    f.legend(handles=[L_D, L_REDE, L_MED, Line2D([], [], color=TINTA, marker="D", ls="", ms=5, label="pesos idealizados (B)")], loc="upper center", ncol=4)
    salvar(f, "figura2_regime.png", 0.95)


def direcoes():
    d = pd.read_csv(FINAL / "regime.csv.gz")
    d = d[d["comparacao"] == "B"]
    f, ax = plt.subplots(1, 2, figsize=(9.5, 3.7), sharey=True)
    for a, cj in zip(ax, NOME):
        x = d[d["conjunto"] == cj]
        for i, k in enumerate(DIRECOES):
            v = x.loc[x["familia"].isin(list(SORTEADAS)), f"erro_{k}"].fillna(100)
            a.plot([i, i], np.percentile(v, [5, 95]), color=AZUL, lw=6, alpha=0.35, solid_capstyle="butt")
            a.scatter([i], [v.median()], s=46, color=AZUL, zorder=3)
            y = float(x.loc[x["familia"] == "medida", f"erro_{k}"].iloc[0])
            a.scatter([i], [y], s=52, color=LARANJA, zorder=4, clip_on=False)
            a.annotate(f"{y:.1f}".replace(".", ","), (i, y), xytext=(9, 1 if k == "frente" else -3), textcoords="offset points", color=TINTA, fontsize=8)
        a.axhline(100, color=SEC, lw=1, ls=(0, (4, 3)), zorder=1)
        a.set_xticks(range(len(DIRECOES)), list(DIRECOES.values()))
        a.set_xlim(-0.5, len(DIRECOES) - 0.2)
        a.set_ylim(0, 300)
        a.set_title(NOME[cj])
        a.grid(axis="x", visible=False)
    ax[0].set_ylabel(PCT)
    f.legend(handles=[Line2D([], [], color=LARANJA, marker="o", ls="", ms=7, label="conectividade medida (D)"),
                      Line2D([], [], color=AZUL, marker="o", ls="", ms=6, label="mediana dos 800 controles"),
                      Line2D([], [], color=AZUL, lw=6, alpha=0.35, label="percentis 5 a 95"),
                      Line2D([], [], color=SEC, lw=1, ls=(0, (4, 3)), label="saída sempre nula")], loc="upper center", ncol=4)
    salvar(f, "figura3_direcoes.png", 0.92)


if __name__ == "__main__":
    regime()
    direcoes()
