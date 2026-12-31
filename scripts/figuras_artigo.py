"""Redesenha as Figuras 3 a 5 do artigo a partir dos dados arquivados.

Executar com python scripts/figuras_artigo.py. Não repete simulações.
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RAIZ = Path(__file__).resolve().parents[1]
SAIDA = RAIZ / "artigo/figuras"
DADOS = RAIZ / "resultados/interface_fiacao"
FINAL = DADOS / "final"
AZUL, LARANJA, TINTA = "#266DB5", "#C45818", "#172A3A"
NOME = {"hemibrain": "Hemibrain", "malecns": "Male CNS"}
FAMILIAS = {
    "pesos_embaralhados": "Embaralhamento global",
    "religado_graus": "Religação por graus",
    "embaralhado_blocos": "Embaralhamento em blocos",
    "religado_blocos": "Religação em blocos",
}
UNIFORMES = {"uniforme_global": "Uniforme global", "uniforme_blocos": "Uniforme por par de tipos"}
METRICAS = {"erro_cruzeiro": "Cruzeiro frontal", "erro_geral": "Grade multidirecional"}
DIRECOES = {"frente": "Frente", "obliquo": "Oblíqua\nà frente", "lateral": "Lateral",
            "obliquo_tras": "Oblíqua\npara trás", "tras": "Para trás"}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "text.color": TINTA, "axes.labelcolor": TINTA,
    "xtick.color": TINTA, "ytick.color": TINTA, "axes.edgecolor": "#A6B4C2",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#DDE4EA", "grid.linewidth": .65, "axes.axisbelow": True,
    "axes.titlesize": 9.5, "axes.titleweight": "bold", "figure.dpi": 350,
    "legend.frameon": False, "legend.columnspacing": 1.25, "legend.handletextpad": .5,
})


def salvar(fig, nome):
    fig.savefig(SAIDA / nome, bbox_inches="tight", pad_inches=.04)
    plt.close(fig)


@plt.rc_context({
    "text.color": "#191919", "axes.labelcolor": "#666666", "xtick.color": "#666666", "ytick.color": "#666666",
    "axes.edgecolor": "#c2c2c2", "grid.color": "#e7e7e7", "grid.linewidth": .8,
    "axes.titlesize": 10, "axes.titlelocation": "left", "axes.titleweight": "normal",
    "figure.dpi": 160, "legend.columnspacing": 2, "legend.handletextpad": .8,
})
def regime(d):
    """Preserva a apresentação original da Figura 3 sem alterar os outros gráficos."""
    azul, laranja, tinta = "#257de0", "#f47230", "#191919"
    ref = pd.read_csv(DADOS / "etapa2_leituras.csv")
    b = ref.query("leitura == 'L3' and nivel == 'B' and tipo == 'interface_fixa'").set_index("conjunto")
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.6), sharey=True, sharex="col")
    modelos = {**FAMILIAS, **UNIFORMES}
    for i, (cj, nome) in enumerate(NOME.items()):
        x = d[d.conjunto == cj]
        for j, (metrica, titulo) in enumerate(METRICAS.items()):
            ax = axes[i, j]
            for k, familia in enumerate(modelos):
                v = x.loc[x.familia == familia, metrica].to_numpy()
                if familia in UNIFORMES:
                    ax.scatter(v.item(), k, s=34, color=azul, lw=0, zorder=2)
                else:
                    assert len(v) == 200 and np.all(v > 0)
                    y = k + np.random.default_rng(0).uniform(-.24, .24, len(v))
                    ax.scatter(v, y, s=14, color=azul, alpha=.4, lw=0, zorder=2)
                    ax.plot([np.median(v)] * 2, [k - .36, k + .36], color=tinta, lw=2, zorder=3)
            ax.scatter(b.loc[cj, metrica], len(modelos), marker="D", s=36, color=tinta, zorder=3)
            ax.axvline(x.loc[x.familia == "medida", metrica].item(), color=laranja, lw=2, zorder=1)
            ax.set_xscale("log")
            ticks = [2, 5, 10, 20, 50, 100] if j == 0 else [5, 10, 20, 50, 100, 200]
            ax.set_xticks(ticks, ticks)
            ax.minorticks_off()
            ax.set_yticks(range(7), [v.lower() for v in modelos.values()] + ["pesos idealizados (B)"])
            ax.set_ylim(6.6, -.6)
            ax.grid(axis="y", visible=False)
            rotulo = "voo frontal" if j == 0 else titulo.lower()
            ax.set_title(f"{nome} · {rotulo}")
            if i:
                ax.set_xlabel("erro (% da distância), escala log")
    fig.legend(handles=[
        Line2D([], [], color=laranja, lw=2, label="conectividade medida (D)"),
        Line2D([], [], color=azul, marker="o", ls="", ms=5, label="uma rede de controle"),
        Line2D([], [], color=tinta, lw=2, label="mediana da família"),
        Line2D([], [], color=tinta, marker="D", ls="", ms=5, label="pesos idealizados (B)"),
    ], loc="upper center", ncol=4)
    fig.tight_layout(rect=(0, 0, 1, .95))
    fig.savefig(SAIDA / "figura3_regime.png")
    plt.close(fig)


def direcoes(d):
    fig, axes = plt.subplots(1, 2, figsize=(6.75, 2.95), sharey=True)
    fig.subplots_adjust(left=.09, right=.99, top=.73, bottom=.14, wspace=.09)
    for ax, (cj, nome) in zip(axes, NOME.items()):
        x = d[d.conjunto == cj]
        for i, k in enumerate(DIRECOES):
            v = x.loc[x.familia.isin(FAMILIAS), f"erro_{k}"]
            assert len(v) == 800 and v.notna().all()
            ax.vlines(i, *np.percentile(v, [5, 95]), color=AZUL, lw=5, alpha=.3)
            ax.scatter(i, v.median(), s=22, color=AZUL, zorder=3)
            y = x.loc[x.familia == "medida", f"erro_{k}"].item()
            ax.scatter(i, y, s=25, color=LARANJA, zorder=4, clip_on=False)
            ax.annotate(f"{y:.1f}".replace(".", ","), (i, y), xytext=(5, 4 if k == "frente" else 0),
                        va="center", textcoords="offset points", fontsize=8.5)
        ax.axhline(100, color=TINTA, lw=1, ls="--")
        ax.set_xticks(range(5), list(DIRECOES.values()), fontsize=8.5)
        ax.set(xlim=(-.45, 4.8), ylim=(0, 300), title=nome)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("Erro (% da distância)")
    fig.legend(handles=[
        Line2D([], [], color=LARANJA, marker="o", ls="", ms=6, label="Rede D"),
        Line2D([], [], color=AZUL, marker="o", ls="", ms=5, label="Mediana dos controles"),
        Line2D([], [], color=AZUL, lw=5, alpha=.3, label="Percentis 5 a 95"),
        Line2D([], [], color=TINTA, lw=1, ls="--", label="Saída nula"),
    ], loc="upper center", ncol=4, handlelength=1.5)
    salvar(fig, "figura4_direcoes.png")


def decodificadores():
    """Cada ganho corresponde a uma família de 200 redes em um conectoma."""
    t = pd.read_csv(FINAL / "tabela1_decodificadores.csv")
    leituras = {"L3": ("Leitura anatômica", AZUL, "o"), "linear_otimo": ("Decodificador livre", LARANJA, "D")}
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.85), sharey=True)
    fig.subplots_adjust(left=.13, right=.985, top=.73, bottom=.2, wspace=.12)
    for ax, (metrica, titulo) in zip(axes, METRICAS.items()):
        for i, ruido in enumerate([0, .01, .05]):
            for j, (dec, (_, cor, marca)) in enumerate(leituras.items()):
                g = t[(t.metrica == metrica) & (t.ruido_rel == ruido) & (t.decodificador == dec)
                      & t.familia.isin(FAMILIAS) & t.conjunto.isin(NOME)]
                assert g.n.eq(200).all() and len(g) == 8 and g.ganho.gt(0).all()
                v = g.pivot(index="familia", columns="conjunto", values="ganho").values.ravel()
                y = i + (j - .5) * .35
                lo, hi = v.min(), v.max()
                ax.plot([lo, hi], [y, y], color=cor, lw=2, marker=marca, ms=4.5)
                direita = hi < (30 if metrica == "erro_cruzeiro" else 80)
                texto = f"{lo:.1f}–{hi:.1f}".replace(".", ",")
                ax.annotate(texto, (hi if direita else lo, y), xytext=(6 if direita else -6, 0),
                            textcoords="offset points", va="center", ha="left" if direita else "right",
                            fontsize=8.5)
        ax.set_xscale("log")
        ticks = [0.3, 1, 3, 10, 30, 100, 300] if metrica == "erro_cruzeiro" else [2, 5, 10, 20, 50, 100, 200, 400]
        ax.set_xticks(ticks, [str(v).replace(".", ",") for v in ticks])
        ax.set_xlim(ticks[0] / 1.15, ticks[-1] * 1.15)
        ax.minorticks_off()
        ax.set_yticks([0, 1, 2], ["0%", "1%", "5%"])
        ax.set(ylim=(2.5, -.5), title=titulo)
        ax.grid(axis="y", visible=False)
        for y in (.5, 1.5):
            ax.axhline(y, lw=.7, color="#BECBD5")
    axes[0].set_ylabel("Ruído nas taxas")
    fig.legend(handles=[Line2D([], [], color=c, marker=m, ms=5, label=l) for l, c, m in leituras.values()],
               loc="upper center", ncol=2)
    fig.supxlabel("Ganho de D (p.p.) em escala logarítmica", fontsize=9, y=-.01)
    salvar(fig, "figura5_decodificadores.png")


if __name__ == "__main__":
    dados = pd.read_csv(FINAL / "regime.csv.gz")
    # B no campo comparacao identifica a recalibração de cada rede.
    principal = dados.query("comparacao == 'B' and leitura == 'L3'")
    regime(principal)
    direcoes(principal)
    decodificadores()
