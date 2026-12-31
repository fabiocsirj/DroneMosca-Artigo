"""Figura e tabelas de docs/calibracao_direcional_resultados.md, a partir de resultados/calibracao_direcional/. Não calcula decisões: só desenha e formata.

    python scripts/calibracao_direcional_relatorio.py            # grava fig_objetivos.png e imprime as tabelas em Markdown
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from interface_fiacao_figuras import AZUL, FAM, LARANJA, NOME, TINTA, Line2D, plt  # noqa: E402  (mesma paleta e estilo)

SAIDA = Path(__file__).resolve().parents[1] / "resultados" / "calibracao_direcional"
OBJ = {"missao": "missão (original)", "equilibrado": "equilibrado", "relativo": "relativo"}
MET = {"erro_geral": "multidirecional", "erro_cruzeiro": "cruzeiro frontal"}
UNI = [k for k in FAM if k.startswith("uniforme")]
FAM4 = [k for k in FAM if k not in UNI]


def n(x, c=1, sinal=False):
    s = f"{x:+.{c}f}" if sinal else f"{x:.{c}f}"
    return s.replace(".", ",").replace("-", "−")


def par(f):
    return " e ".join(f(cj) for cj in NOME)


def figura():
    d = pd.read_csv(SAIDA / "redes.csv.gz")
    f, ax = plt.subplots(2, 2, figsize=(10, 8.2), sharey=True, sharex=True)
    linhas = [(o, k) for o in OBJ for k in FAM]
    y = [i + 0.9 * (i // len(FAM)) for i in range(len(linhas))]
    for i, cj in enumerate(NOME):
        for j, m in enumerate(MET):
            a = ax[i, j]
            for (o, k), yy in zip(linhas, y):
                x = d[(d["objetivo"] == o) & (d["conjunto"] == cj)]
                v = x.loc[x["familia"] == k, m]
                a.plot(np.percentile(v, [5, 95]), [yy, yy], color=AZUL, lw=7, alpha=0.35, solid_capstyle="round")
                a.scatter([v.median()], [yy], s=44, color=AZUL, zorder=3)
                a.scatter([float(x.loc[x["familia"] == "medida", m].iloc[0])], [yy], s=44, color=LARANJA, zorder=4)
            a.axvline(100, color=TINTA, lw=1, ls=":")
            a.set_yticks(y, [FAM[k].replace("\n", " ") for _, k in linhas])
            a.set_ylim(y[-1] + 0.7, -1.3)
            a.set_xlim(0, 220)
            a.grid(axis="y", visible=False)
            a.set_title(f"{NOME[cj]} · {MET[m]}")
            for g, t in enumerate(OBJ.values()):
                a.text(218, y[g * len(FAM)] - 0.55, t, ha="right", va="bottom", fontsize=8.5, color=TINTA, fontweight="bold")
            if i:
                a.set_xlabel("erro (m/100 m)")
    f.legend(handles=[Line2D([], [], color=LARANJA, marker="o", ls="", ms=7, label="fiação medida (D)"), Line2D([], [], color=AZUL, marker="o", ls="", ms=7, label="mediana de 200 controles (uniforme: uma rede)"),
                      Line2D([], [], color=AZUL, lw=7, alpha=0.35, label="5 a 95% dos controles"), Line2D([], [], color=TINTA, lw=1, ls=":", label="erro de quem lê velocidade zero")],
             loc="upper center", ncol=4)
    f.tight_layout(rect=(0, 0, 1, 0.95))
    f.savefig(SAIDA / "fig_objetivos.png")


def tabelas():
    t, d = (pd.read_csv(SAIDA / f"tabela_{z}.csv") for z in ("contrastes", "direcoes"))
    c = t.set_index(["objetivo", "metrica", "conjunto", "familia"]).sort_index()
    for m, nome in MET.items():
        print(f"\n### {nome}\n\n| Objetivo | Controles | Erro de D | Mediana dos controles | Ganho de D, p.p. [IC95%] | k de 200 | p de Holm |\n|---|---|---:|---:|---:|---:|---:|")
        for o in OBJ:
            for k in FAM4:
                def g(f):
                    return par(lambda cj: f(c.loc[(o, m, cj, k)]))
                print(f"| {OBJ[o]} | {FAM[k]} | {g(lambda r: n(r.erro_D))} | {g(lambda r: n(r.mediana_controles))} | "
                      f"{g(lambda r: f'{n(r.ganho_pp)} [{n(r.ic95_inf)}; {n(r.ic95_sup)}]')} | {g(lambda r: str(int(r.k)))} | {g(lambda r: n(r.p_holm, 3))} |")
        print(f"\nMudança do ganho, {nome}\n\n| Objetivo | Controles | Mudança do ganho, p.p. [IC95%] | Mudança na mediana dos controles | Mudança em D | Parcela do ganho original [IC95%] | Classe |\n|---|---|---:|---:|---:|---:|---|")
        for o in list(OBJ)[1:]:
            for k in FAM4:
                def g(f):
                    return par(lambda cj: f(c.loc[(o, m, cj, k)]))
                print(f"| {OBJ[o]} | {FAM[k]} | {g(lambda r: f'{n(r.mudanca_pp, 1, True)} [{n(r.mudanca_inf, 1, True)}; {n(r.mudanca_sup, 1, True)}]')} | "
                      f"{g(lambda r: n(r.mudanca_mediana_controles, 1, True))} | {g(lambda r: n(r.mudanca_D, 1, True))} | "
                      f"{g(lambda r: f'{n(100 * r.fracao_mantida, 0)}% [{n(100 * r.fracao_inf, 0)}; {n(100 * r.fracao_sup, 0)}]')} | {g(lambda r: r.classe_mudanca)} |")
    e = d.set_index(["objetivo", "conjunto", "familia"]).sort_index()
    print("\n### Uniformes\n\n| Objetivo | Rede | Multidirecional | Vantagem de D | Frontal | Vantagem de D |\n|---|---|---:|---:|---:|---:|")
    for o in OBJ:
        for u in UNI:
            v = {m: (par(lambda cj: n(e.loc[(o, cj, u), m])), par(lambda cj: n(e.loc[(o, cj, u), m] - e.loc[(o, cj, "medida"), m]))) for m in MET}
            print(f"| {OBJ[o]} | {FAM[u]} | {' | '.join(z for m in MET for z in v[m])} |")
    dirs = {"frente": "Frente", "obliquo": "Oblíqua à frente", "lateral": "Lateral", "obliquo_tras": "Oblíqua para trás", "tras": "Para trás"}
    print("\n### Direções (D; faixa das medianas das quatro famílias nos dois animais)\n\n| Direção | " + " | ".join(f"D, {o} | Controles, {o}" for o in OBJ) + " |\n|---|" + "---:|" * 6)
    for z, nome in dirs.items():
        q = {o: [e.loc[(o, cj, k), f"erro_{z}"] for cj in NOME for k in FAM4] for o in OBJ}
        print(f"| {nome} | " + " | ".join(f"{par(lambda cj: n(e.loc[(o, cj, 'medida'), f'erro_{z}']))} | {n(min(q[o]), 0)} a {n(max(q[o]), 0)}" for o in OBJ) + " |")
    r = pd.read_csv(SAIDA / "redes.csv.gz")

    def ate_d(o, z, cj):      # controles sorteados com erro até o de D, de 800
        x = r[(r["objetivo"] == o) & (r["conjunto"] == cj)]
        return str(int((x.loc[x["semente"] >= 0, z] <= x.loc[x["familia"] == "medida", z].iloc[0]).sum()))
    print("\n### Controles com erro até o de D, de 800 por animal (descritivo)\n\n| Direção | " + " | ".join(OBJ.values()) + " |\n|---|" + "---:|" * 3)
    for z, nome in dirs.items():
        print(f"| {nome} | " + " | ".join(par(lambda cj: ate_d(o, f"erro_{z}", cj)) for o in OBJ) + " |")
    print("\n### Sensibilidades (faixa dos ganhos nas quatro famílias)\n\n| Variante | D multidirecional | Ganho | D frontal | Ganho | Maior k |\n|---|---:|---:|---:|---:|---:|")
    for o in t["objetivo"].drop_duplicates():
        if o not in OBJ:
            x = t[t["objetivo"] == o].groupby(["metrica", "conjunto"]).agg(D=("erro_D", "first"), a=("ganho_pp", "min"), b=("ganho_pp", "max"))
            print(f"| `{o}` | " + " | ".join(f"{par(lambda cj: n(x.loc[(m, cj), 'D']))} | {par(lambda cj: n(x.loc[(m, cj), 'a'], 0) + ' a ' + n(x.loc[(m, cj), 'b'], 0))}" for m in MET)
                  + f" | {t.loc[t['objetivo'] == o, 'k'].max()} |")


if __name__ == "__main__":
    figura()
    tabelas()
