"""Figura do controle angular (config/controle_fase.yaml): erro de cada rede por família, com D como linha de referência.

  python scripts/controle_fase_figuras.py
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "camada2"))
import controle_fase as C  # noqa: E402

ORDEM = ["angular", "w15", "w30_deslocada", "w60", "referencia"]
ROTULO = {"angular": "Angular\n30°", "w15": "15°", "w30_deslocada": "30°\ndeslocada", "w60": "60°", "referencia": "Referência\nsem faixa"}
METRICA = {"erro_cruzeiro": "Voo frontal", "erro_geral": "Grade multidirecional"}
NOME = {"hemibrain": "Hemibrain v1.2", "malecns": "Male CNS v0.9"}
SERIE, TEXTO, TEXTO2 = "#257de0", "#191919", "#666666"


def main() -> Path:
    df = pd.read_csv(C.SAIDA / "redes.csv.gz")
    df = df[df["comparacao"] == C.AV["comparacao"]]
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.2), constrained_layout=True)
    rng = np.random.default_rng(0)                                        # só o espalhamento horizontal dos pontos
    for i, m in enumerate(C.AV["metricas"]):
        for j, cj in enumerate(C.CJS):
            a, x = ax[i, j], df[df["conjunto"] == cj]
            d = float(x.loc[x["familia"] == "medida", m].iloc[0])
            fams = [f for f in ORDEM if f in set(x["familia"])]
            for k, f in enumerate(fams):
                y = x.loc[x["familia"] == f, m].to_numpy(float)
                a.scatter(k + rng.uniform(-0.18, 0.18, len(y)), y, s=9, color=SERIE, alpha=0.35, linewidths=0)
                q = np.quantile(y, [0.25, 0.5, 0.75])
                a.plot([k - 0.28, k + 0.28], [q[1]] * 2, color=TEXTO, lw=2)
                a.plot([k, k], [q[0], q[2]], color=TEXTO, lw=1.2)
            a.axhline(d, color=TEXTO, lw=1.2, ls="--")
            a.annotate(f"D = {d:.1f}", (-0.45, d), xytext=(0, 4), textcoords="offset points", ha="left", va="bottom", color=TEXTO, fontsize=9)
            a.set_xticks(range(len(fams)), [ROTULO[f] for f in fams], fontsize=9)
            a.set_title(f"{NOME[cj]} · {METRICA[m]}", fontsize=10, color=TEXTO, loc="left")
            a.set_ylabel("Erro (% da distância)" if j == 0 else "", color=TEXTO2)
            a.grid(axis="y", color="#e6e6e6", lw=0.6)
            a.set_axisbelow(True)
            for s in ("top", "right"):
                a.spines[s].set_visible(False)
            a.tick_params(colors=TEXTO2)
    fig.suptitle("Contagens permutadas dentro de estratos do bloco PFN → hΔB (200 redes por família; traço = mediana e quartis)", fontsize=10, color=TEXTO)
    out = C.SAIDA / "fig_controle_fase.png"
    fig.savefig(out, dpi=200)
    return out


if __name__ == "__main__":
    print(main())
