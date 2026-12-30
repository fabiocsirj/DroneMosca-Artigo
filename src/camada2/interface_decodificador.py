"""Diagnóstico pós-hoc: o que cada fiação oferece a decodificadores diferentes, com e sem ruído (config/interface_fiacao.yaml -> decodificador_livre).

  python src/camada2/interface_decodificador.py --processos 2
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import h2_substrato as h
import interface_comparacao as K
import interface_leitura as Le
import interface_nulos as N
import interface_pareada as P
import interface_soma as I

D = P.CFG["decodificador_livre"]


def fases_funcionais(hdb: np.ndarray, H: np.ndarray) -> np.ndarray:
    """Fase [rad] do primeiro harmônico de cada hΔB em função do rumo [graus], por regressão (as amostras não são regulares)."""
    x = np.stack([np.ones(len(H)), np.cos(H * I.GRAU), np.sin(H * I.GRAU)])
    b = np.linalg.lstsq(x.T, hdb.T, rcond=None)[0]
    return np.arctan2(b[2], b[1])


def otimo_linear(F: np.ndarray, v: np.ndarray, peso: np.ndarray, dp: np.ndarray, lam: float) -> np.ndarray:
    """coef [2, atributos] que minimiza o erro quadrático ponderado ESPERADO quando cada atributo recebe ruído independente de desvio dp."""
    X = F * np.sqrt(peso)
    G = X @ X.T + np.diag(peso.sum() * dp ** 2)
    G += lam * np.trace(G) / len(G) * np.eye(len(G))
    return np.linalg.solve(G, X @ (np.stack([v.real, v.imag]) * np.sqrt(peso)).T).T


def avaliar(circ, cfg: dict, x: dict) -> list:
    sg, g, (aj, _) = cfg["sigma_lateral"], N.grades(), N._dados()
    rede = Le.RedeLida(circ, x["parametros"], cfg, x["alvo"])
    ra, rg = N.estados(rede, aj)["r"], N.estados(rede, g)["r"]
    ih, v, w = rede.idx_h, I.verdade(aj["H"], aj["th"], aj["v"], sg), K.pesos(aj)
    m = np.exp(1j * fases_funcionais(ra[ih][:, aj["cruzeiro"]], aj["H"][aj["cruzeiro"]])) / len(ih)

    def funcional(r):
        z = m @ r[ih]
        return np.concatenate([np.stack([z.real, z.imag]), N.atributos(rede, r)["pfn"]])

    def livre(r):
        return np.concatenate([r[ih], np.ones((1, r.shape[1]))])

    def l3(r):
        return N.montar("L3", N.atributos(rede, r))
    cf, out, c = N.ajustar("L3", funcional(ra), v, w), [], g["parte"] == "cruzeiro"
    sinal = np.abs(np.exp(-1j * g["H"][c] * I.GRAU) @ rg[ih][:, c].T).mean() * 2 / c.sum() / rg.max()      # modulação média dos hΔB com o rumo, em fração da maior taxa
    for q in D["ruidos_rel"]:
        dp = q * rg.max()
        cl = otimo_linear(livre(ra), v, w, np.r_[np.full(len(ih), dp), 0.0], D["lambda_minimo"])
        y, rng = {k: [] for k in D["decodificadores"]}, np.random.default_rng(P.sementes("ruido")[0])
        for _ in range(D["realizacoes_ruido"] if q else 1):
            r = np.maximum(rg + dp * rng.standard_normal(rg.shape), 0.0) if q else rg
            for k, f, co in (("L3", l3, np.array(x["coef"])), ("L3_fase_funcional", funcional, cf), ("linear_otimo", livre, cl)):
                e = co @ f(r)
                y[k].append(N.medir(e[0] + 1j * e[1], sg))
        out += [{"decodificador": k, "ruido_rel": q, "modulacao_hdb": sinal, **{a: float(np.mean([z[a] for z in u])) for a in ("erro_cruzeiro", "erro_geral", "repouso_m_s")}} for k, u in y.items()]
    return out


def _uma(f: dict) -> list:
    cj, fam, sem = f["conjunto"], f["familia"], f["semente"]
    if "L3" not in f["interfaces"]:
        return []
    ar = N.fiacao(cj, fam, None if sem < 0 else sem)
    if N.assinatura(ar) != f["sha256"]:
        raise RuntimeError("fiação diferente da calibrada")
    return [{"conjunto": cj, "familia": fam, "semente": sem, **y} for y in avaliar(N.circuito_de(cj, ar), h.config_conjunto(cj), f["interfaces"]["L3"])]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--processos", type=int, default=2)
    fs = json.loads((P.SAIDA / "etapa3_interfaces.json").read_text(encoding="utf-8"))["fiacoes"]
    with ProcessPoolExecutor(ap.parse_args().processos) as ex:
        P.gravar(pd.DataFrame([y for x in ex.map(_uma, fs, chunksize=4) for y in x]), "etapa3_decodificador.csv.gz")
