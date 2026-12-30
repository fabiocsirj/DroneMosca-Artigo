"""Refaz, a partir das contagens de sinapses, uma amostra da avaliação principal e compara com os resultados arquivados.

Para cada conectoma: a rede medida D e a primeira rede de cada família de controle (semente 17101), com a calibração completa.
Leva cerca de um minuto. Não grava nada em resultados/.

  python scripts/verificar_amostra.py --processos 4
"""
import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

RAIZ = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(RAIZ / "src/camada2"), str(RAIZ / "src/camada1")]
import interface_nulos as N  # noqa: E402

SEMENTE, TOLERANCIA = 17101, 1e-4                                  # tolerância em % da distância
FAMILIAS = ["pesos_embaralhados", "religado_graus", "embaralhado_blocos", "religado_blocos"]


def refazer(t: tuple) -> dict:
    cj, familia, semente = t
    cfg = N.h.config_conjunto(cj)
    circ = N.circuito_de(cj, N.fiacao(cj, familia, None if semente < 0 else semente))
    x = N.escolher(N.candidatos(circ, N.h.parametros_nivel(cj, "D", cfg), cfg, ["L3"]), "L3")
    m = N.avaliar(circ, cfg, x["parametros"], x["alvo"], "L3", x["coef"])
    return {"conjunto": cj, "familia": familia, "semente": semente, "erro_cruzeiro": m["erro_cruzeiro"], "erro_geral": m["erro_geral"]}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--processos", type=int, default=4)
    n, t0 = ap.parse_args().processos, time.perf_counter()
    ts = [(c, f, s) for c in ("hemibrain", "malecns") for f, s in [("medida", -1), *((f, SEMENTE) for f in FAMILIAS)]]
    with ProcessPoolExecutor(n) as ex:
        novo = pd.DataFrame(ex.map(refazer, ts))
    d = pd.read_csv(RAIZ / "resultados/interface_fiacao/final/regime.csv.gz")
    d = d[(d["comparacao"] == "B") & (d["leitura"] == "L3")].assign(semente=lambda x: x["semente"].fillna(-1).astype(int))
    j = novo.merge(d[["conjunto", "familia", "semente", "erro_cruzeiro", "erro_geral"]], on=["conjunto", "familia", "semente"], suffixes=("_refeito", "_arquivado"))
    dif = max((j[f"{m}_refeito"] - j[f"{m}_arquivado"]).abs().max() for m in ("erro_cruzeiro", "erro_geral"))
    print(j.round(4).to_string(index=False))
    ok = len(j) == len(ts) and dif < TOLERANCIA
    print(f"{len(j)} de {len(ts)} redes comparadas; maior diferença {dif:.2g} (tolerância {TOLERANCIA:g}); {time.perf_counter() - t0:.0f} s: {'CONFERE' if ok else 'NAO CONFERE'}")
    sys.exit(not ok)


if __name__ == "__main__":
    main()
