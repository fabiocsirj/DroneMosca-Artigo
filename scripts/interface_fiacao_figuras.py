"""Figuras de docs/interface_fiacao_resultados.md, a partir dos CSV de resultados/interface_fiacao/."""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

P = Path(__file__).resolve().parents[1] / "resultados" / "interface_fiacao"
AZUL, LARANJA, AGUA = "#257de0", "#f47230", "#00b894"             # mesma paleta validada de interface_soma_figuras.py, fundo branco
TINTA, SEC, GRADE, EIXO = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
NOME = {"hemibrain": "Hemibrain", "malecns": "Male CNS v0.9"}
FAM = {"pesos_embaralhados": "pesos embaralhados", "religado_graus": "religado por graus (= E/I)", "embaralhado_blocos": "embaralhado em blocos", "religado_blocos": "religado em blocos",
       "uniforme_global": "uniforme global", "uniforme_blocos": "uniforme em blocos"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": TINTA, "axes.labelcolor": SEC, "xtick.color": SEC, "ytick.color": SEC,
                     "axes.edgecolor": EIXO, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRADE, "grid.linewidth": 0.8,
                     "axes.axisbelow": True, "axes.titlesize": 10, "axes.titlelocation": "left", "figure.dpi": 160, "legend.frameon": False})


def nulos():
    """Cada ponto é uma fiação recalibrada; L3 em cruzeiro."""
    d = pd.read_csv(P / "etapa3_nulos.csv.gz")
    d = d[(d["comparacao"] == "B") & (d["leitura"] == "L3")]
    f, ax = plt.subplots(1, 2, figsize=(9, 3.4), sharex=True, sharey=True)
    for a, cj in zip(ax, NOME):
        x = d[d["conjunto"] == cj]
        for i, k in enumerate(FAM):
            v = x[x["familia"] == k]["erro_cruzeiro"].to_numpy()
            j = np.random.default_rng(0).uniform(-0.22, 0.22, len(v)) if len(v) > 1 else np.zeros(1)
            a.scatter(v, i + j, s=20, color=AZUL, alpha=0.55 if len(v) > 1 else 1, lw=0)
            if len(v) > 1:
                a.plot([np.median(v)] * 2, [i - 0.32, i + 0.32], color=TINTA, lw=2)
        a.axvline(float(x[x["familia"] == "medida"]["erro_cruzeiro"].iloc[0]), color=LARANJA, lw=2)
        a.set_xscale("log")
        a.set_xticks([2, 5, 10, 20, 50, 100], ["2", "5", "10", "20", "50", "100"])
        a.minorticks_off()
        a.set_title(NOME[cj])
        a.set_xlabel("erro em voo frontal, leitura L3 (m/100 m, escala log)")
        a.grid(axis="y", visible=False)
    ax[0].set_yticks(range(len(FAM)), list(FAM.values()))
    ax[0].invert_yaxis()
    f.legend(handles=[Line2D([], [], color=LARANJA, lw=2, label="fiação medida (D)"), Line2D([], [], color=AZUL, marker="o", ls="", ms=5, label="uma fiação nula, recalibrada"),
                      Line2D([], [], color=TINTA, lw=2, label="mediana da família")], loc="upper center", ncol=3)
    f.tight_layout(rect=(0, 0, 1, 0.92))
    f.savefig(P / "fig_nulos.png")


def decodificador():
    """O que sobra da vantagem de D com decodificadores mais livres e com ruído."""
    d = pd.read_csv(P / "etapa3_decodificador.csv.gz")
    nomes = {"L3": "L3: fase anatômica", "L3_fase_funcional": "L3 com fase funcional", "linear_otimo": "linear ótimo, por neurônio"}
    f, ax = plt.subplots(2, 3, figsize=(9, 5), sharex=True, sharey=True)
    for i, cj in enumerate(NOME):
        for j, k in enumerate(nomes):
            a, x = ax[i, j], d[(d["conjunto"] == cj) & (d["decodificador"] == k)]
            q = x[x["semente"] >= 0].groupby("ruido_rel")["erro_cruzeiro"].quantile([0.05, 0.5, 0.95]).unstack()
            m = x[x["familia"] == "medida"].sort_values("ruido_rel")
            a.fill_between(range(len(q)), q[0.05], q[0.95], color=AZUL, alpha=0.15, lw=0)
            a.plot(range(len(q)), q[0.5], color=AZUL, lw=2, marker="o", ms=6.5, mec="white", mew=1.5, label="200 nulos: mediana e faixa de 5 a 95%")
            a.plot(range(len(m)), m["erro_cruzeiro"], color=LARANJA, lw=2, marker="o", ms=6.5, mec="white", mew=1.5, label="fiação medida (D)")
            a.set_yscale("log")
            a.set_yticks([0.3, 1, 3, 10, 30, 100], ["0,3", "1", "3", "10", "30", "100"])
            a.minorticks_off()
            a.set_xticks(range(len(q)), ["0", "1%", "5%"])
            a.set_title(f"{nomes[k]}\n{NOME[cj]}")
        ax[i, 0].set_ylabel("erro em voo frontal (m/100 m)")
    for a in ax[1]:
        a.set_xlabel("ruído nas taxas (% da maior taxa)")
    f.legend(*ax[0, 0].get_legend_handles_labels(), loc="upper center", ncol=2)
    f.tight_layout(rect=(0, 0, 1, 0.94))
    f.savefig(P / "fig_decodificador.png")


def leituras():
    d = pd.read_csv(P / "etapa2_leituras.csv")
    d = d[d["tipo"] == "melhor"]
    nomes = {"L0": "L0 · 1 par.", "L1": "L1 · 4", "L1c": "L1c · 6", "L2": "L2 · 8, só PFN", "L3": "L3 · 12"}
    f, ax = plt.subplots(2, 2, figsize=(9, 5), sharey="row", sharex=True)
    for i, (m, rot) in enumerate((("erro_cruzeiro", "voo frontal a 12 m/s"), ("erro_geral", "todas as direções, até 12 m/s"))):
        for j, cj in enumerate(NOME):
            a = ax[i, j]
            for k, (nv, cor) in enumerate((("A", AZUL), ("B", AGUA), ("D", LARANJA))):
                y = [float(d[(d["conjunto"] == cj) & (d["nivel"] == nv) & (d["leitura"] == le)][m].iloc[0]) for le in nomes]
                x = np.arange(len(nomes)) + (k - 1) * 0.27
                a.bar(x, y, width=0.24, color=cor, label=nv)
                for u, v in zip(x, y):
                    a.text(u, v + 1.5, f"{v:.0f}" if v >= 9.95 else f"{v:.1f}".replace(".", ","), ha="center", fontsize=7, color=TINTA)
            a.set_title(f"{NOME[cj]} · {rot}")
            a.set_xticks(range(len(nomes)), list(nomes.values()))
            a.grid(axis="x", visible=False)
        ax[i, 0].set_ylabel("erro (m/100 m)")
    f.legend(*ax[0, 0].get_legend_handles_labels(), loc="upper center", ncol=3)
    f.tight_layout(rect=(0, 0, 1, 0.94))
    f.savefig(P / "fig_leituras.png")


def generalizacao():
    d = pd.read_csv(P / "etapa4_mapa.csv")
    f, ax = plt.subplots(2, 3, figsize=(9, 5), sharex=True, sharey=True)
    for i, cj in enumerate(NOME):
        for j, v in enumerate((3, 6, 12)):
            a = ax[i, j]
            for le, cor, n in (("L0", AZUL, "D, um ganho (L0)"), ("L3", LARANJA, "D, leitura calibrada (L3)")):
                x = d[(d["conjunto"] == cj) & (d["nivel"] == "D") & (d["leitura"] == le) & np.isclose(d["rapidez_m_s"], v)].copy()
                x["theta"] = (x["theta"] + 180) % 360 - 180
                x = x.sort_values("theta")
                x = pd.concat([x, x.iloc[:1].assign(theta=180)])
                a.plot(x["theta"], x["erro"], color=cor, lw=2, marker="o", ms=5, mec="white", mew=1, label=n)
            a.set_title(f"{NOME[cj]} · {v} m/s")
            a.set_xticks([-180, -90, 0, 90, 180], ["trás", "−90°", "frente", "90°", "trás"])
        ax[i, 0].set_ylabel("erro vetorial (m/100 m)")
    f.legend(*ax[0, 0].get_legend_handles_labels(), loc="upper center", ncol=2)
    f.tight_layout(rect=(0, 0, 1, 0.94))
    f.savefig(P / "fig_generalizacao.png")


if __name__ == "__main__":
    for g, arq in ((nulos, "etapa3_nulos.csv.gz"), (decodificador, "etapa3_decodificador.csv.gz"), (leituras, "etapa2_leituras.csv"), (generalizacao, "etapa4_mapa.csv")):
        if (P / arq).exists():
            g()
