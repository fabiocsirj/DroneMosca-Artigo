"""Figuras de docs/interface_fiacao_final.md, a partir de resultados/interface_fiacao/final/. Só desenha o que já está nas tabelas e nas decisões."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from interface_fiacao_figuras import AGUA, AZUL, FAM, LARANJA, NOME, SEC, TINTA, Line2D, plt  # noqa: E402  (mesma paleta e estilo)

UNICAS = ("uniforme_global", "uniforme_blocos")
CURTO = {"frente": "frente", "obliquo": "oblíquo\nà frente", "lateral": "lateral", "obliquo_tras": "oblíquo\npara trás", "tras": "para trás"}


def _faixa(ax, v, i, lado=0.0):
    """Uma fiação por ponto e a mediana da família."""
    v = np.asarray(v, float)
    j = np.random.default_rng(0).uniform(-0.24, 0.24, len(v)) if len(v) > 1 else np.zeros(1)
    ax.scatter(v, i + j + lado, s=14 if len(v) > 1 else 34, color=AZUL, alpha=0.4 if len(v) > 1 else 1, lw=0, zorder=2)
    if len(v) > 1:
        ax.plot([np.median(v)] * 2, [i - 0.36, i + 0.36], color=TINTA, lw=2, zorder=3)


def _eixo_familias(ax, fams):
    ax.set_yticks(range(len(fams)), [FAM[f] for f in fams])
    ax.set_ylim(len(fams) - 0.4, -0.6)
    ax.grid(axis="y", visible=False)


LEG = [Line2D([], [], color=LARANJA, lw=2, label="fiação medida (D)"), Line2D([], [], color=AZUL, marker="o", ls="", ms=5, label="uma fiação nula, recalibrada"), Line2D([], [], color=TINTA, lw=2, label="mediana da família")]


def regime(p):
    d = pd.read_csv(p / "regime.csv.gz")
    d = d[d["comparacao"] == "B"]
    f, ax = plt.subplots(2, 2, figsize=(9.5, 6.2), sharey=True, sharex="col")
    for i, cj in enumerate(NOME):
        for j, (m, t) in enumerate((("erro_cruzeiro", "voo frontal"), ("erro_geral", "todas as direções, até 12 m/s"))):
            a, x = ax[i, j], d[d["conjunto"] == cj]
            for k, fam in enumerate(FAM):
                _faixa(a, x[x["familia"] == fam][m], k)
            a.axvline(float(x[x["familia"] == "medida"][m].iloc[0]), color=LARANJA, lw=2)
            a.set_xscale("log")
            q = [2, 5, 10, 20, 50, 100] if j == 0 else [10, 20, 50, 100, 200]
            a.set_xticks(q, [str(z) for z in q])
            a.minorticks_off()
            a.set_title(f"{NOME[cj]} · {t}")
            _eixo_familias(a, list(FAM))
            if i:
                a.set_xlabel("erro (m/100 m, escala log)")
    f.legend(handles=LEG, loc="upper center", ncol=3)
    f.tight_layout(rect=(0, 0, 1, 0.95))
    f.savefig(p / "fig_regime.png")


def direcoes(p):
    """Faixa de 5 a 95% e mediana de todas as fiações nulas, por direção do deslocamento no corpo."""
    d = pd.read_csv(p / "regime.csv.gz")
    d = d[d["comparacao"] == "B"]
    f, ax = plt.subplots(1, 2, figsize=(9.5, 3.6), sharey=True)
    for a, cj in zip(ax, NOME):
        x = d[d["conjunto"] == cj]
        for i, k in enumerate(CURTO):
            v = x.loc[~x["familia"].isin(["medida", *UNICAS]), f"erro_{k}"].fillna(100)
            a.plot([i, i], np.percentile(v, [5, 95]), color=AZUL, lw=6, alpha=0.35, solid_capstyle="round")
            a.scatter([i], [v.median()], s=46, color=AZUL, zorder=3)
            y = float(x.loc[x["familia"] == "medida", f"erro_{k}"].iloc[0])
            a.scatter([i], [y], s=52, color=LARANJA, zorder=4, clip_on=False)
            a.annotate(f"{y:.0f}", (i, y), xytext=(9, -3), textcoords="offset points", color=TINTA, fontsize=8)
        a.set_xticks(range(len(CURTO)), list(CURTO.values()))
        a.set_xlim(-0.5, len(CURTO) - 0.3)
        a.set_ylim(0)
        a.set_title(NOME[cj])
        a.grid(axis="x", visible=False)
    ax[0].set_ylabel("erro (m/100 m)")
    f.legend(handles=[Line2D([], [], color=LARANJA, marker="o", ls="", ms=7, label="fiação medida (D)"), Line2D([], [], color=AZUL, marker="o", ls="", ms=6, label="mediana dos nulos"),
                      Line2D([], [], color=AZUL, lw=6, alpha=0.35, label="5 a 95% dos nulos")], loc="upper center", ncol=3)
    f.tight_layout(rect=(0, 0, 1, 0.92))
    f.savefig(p / "fig_direcoes.png")


def missoes(p):
    """Cada ponto é a média de uma fiação nos mesmos voos."""
    nu, v = pd.read_csv(p / "fiacoes.csv.gz"), pd.read_csv(p / "missoes.csv.gz", keep_default_na=False, na_values=["", "nan"])
    ids, fams = set(nu["semente"]), [k for k in FAM if k in set(nu["familia"])]
    v = v[v["semente"].isin(ids)]
    f, ax = plt.subplots(2, 2, figsize=(9.5, 1.6 + 0.75 * len(fams)), sharey=True, sharex="col")
    for i, cj in enumerate(NOME):
        for j, (m, e, t) in enumerate((("erro_vetor", 1, "erro do vetor (m/100 m)"), ("permaneceu_1.3", 100, "permanência por 60 s (% dos voos)"))):
            a, x = ax[i, j], nu[(nu["conjunto"] == cj) & (nu["condicao"] == "C4")]
            for k, fam in enumerate(fams):
                _faixa(a, e * x[x["familia"] == fam].groupby("semente_fiacao")[m].mean(), k)
            q = v[v["condicao"] == "C4"]
            for mod, est, c in (("D", "por_modelo_leitura", LARANJA), ("convencional", "-", AGUA)):
                a.axvline(e * q[(q["modelo"] == mod) & (q["estrategia"] == est) & q["conjunto"].isin([cj, "-"])][m].mean(), color=c, lw=2)
            a.set_title(NOME[cj])
            _eixo_familias(a, fams)
            if i:
                a.set_xlabel(t)
    ax[0, 0].set_xlim(0)                                                  # depois de desenhar as duas linhas, que dividem o eixo
    ax[0, 1].set_xlim(-3)
    f.legend(handles=[LEG[0], Line2D([], [], color=AGUA, lw=2, label="navegação convencional"), *LEG[1:]], loc="upper center", ncol=4)
    f.tight_layout(rect=(0, 0, 1, 0.94))
    f.savefig(p / "fig_missoes_nulos.png")


def comparacoes(p):
    """Diferenças pareadas e IC de 95% entre modelos no estágio 2, com a margem."""
    t = pd.read_csv(p / "tabela2_comparacoes.csv")
    g = [("G1_A_convencional", "G1 · A − convencional"), ("G2_B_A", "G2 · B − A"), ("G3_D_B", "G3 · D − B"), ("D_convencional", "relato · D − convencional")]
    f, ax = plt.subplots(1, 3, figsize=(10, 4.4), sharey=True)
    for a, (m, e, u, mg) in zip(ax, (("erro", 1, "erro do vetor (m/100 m)", 1), ("entrada", 100, "entrada em R (pontos)", 5), ("permanencia", 100, "permanência (pontos)", 5))):
        y, rot = 0, []
        a.axvspan(-mg, mg, color="#efefef", lw=0, zorder=0)
        a.axvline(0, color=SEC, lw=1)
        for k, nome in g:
            for c in ("C1", "C4"):
                for cj, cor, o in (("hemibrain", AZUL, -0.15), ("malecns", LARANJA, 0.15)):
                    r = t[(t["pergunta"] == k) & (t["condicao"] == c) & (t["conjunto"] == cj) & (t["metrica"] == m)].iloc[0]
                    a.plot([e * r["lo"], e * r["hi"]], [y + o] * 2, color=cor, lw=2)
                    a.scatter([e * r["diferenca"]], [y + o], s=30, color=cor, zorder=3)
                rot.append(f"{nome} · {c}")
                y += 1
        a.set_yticks(range(y), rot)
        a.set_ylim(y - 0.4, -0.6)
        a.grid(axis="y", visible=False)
        a.set_xlabel(u)
    f.legend(handles=[Line2D([], [], color=AZUL, marker="o", lw=2, label="Hemibrain"), Line2D([], [], color=LARANJA, marker="o", lw=2, label="Male CNS v0.9"), Line2D([], [], color="#dddddd", lw=8, label="dentro da margem")], loc="upper center", ncol=3)
    f.tight_layout(rect=(0, 0, 1, 0.94))
    f.savefig(p / "fig_comparacoes.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pasta", type=Path, default=Path(__file__).resolve().parents[1] / "resultados" / "interface_fiacao" / "final")
    p_ = ap.parse_args().pasta
    for arq, fs in (("regime.csv.gz", (regime, direcoes)), ("tabela2_comparacoes.csv", (comparacoes,)), ("fiacoes.csv.gz", (missoes,))):
        if (p_ / arq).exists():
            for g_ in fs:
                g_(p_)
                plt.close("all")
