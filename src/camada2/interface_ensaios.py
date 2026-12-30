"""Etapa 4 (fora do voo frontal) e missões das leituras e dos nulos (config/interface_fiacao.yaml). Exploratório.

  python src/camada2/interface_ensaios.py generalizacao     --processos 4
  python src/camada2/interface_ensaios.py missoes_leituras  --processos 4
  python src/camada2/interface_ensaios.py missoes_nulos     --processos 4
"""
import argparse
import json
import resource
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
import pandas as pd

import filtragem_equivalente as fe
import h2_substrato as h
import interface_comparacao as K
import interface_leitura as Le
import interface_nulos as N
import interface_pareada as P
import interface_soma as I

CFG, SAIDA, CJS, E4, GRAU = P.CFG, P.SAIDA, P.CFG["conjuntos"], P.CFG["etapa4"], I.GRAU


# ------------------------------------------------------------------------------------------------ modelos prontos
@lru_cache(maxsize=None)
def _json(nome: str) -> dict:
    return json.loads((SAIDA / nome).read_text(encoding="utf-8"))


def interface(cj: str, nv: str, leitura: str) -> dict:
    return next(x for x in _json("etapa2_interfaces.json")["modelos"] if x["conjunto"] == cj and x["nivel"] == nv)["interfaces"][leitura]


def rede_de(circ, cfg: dict, x: dict) -> Le.RedeLida:
    return Le.RedeLida(circ, x["parametros"], cfg, x["alvo"], np.array(x["coef"]))


def modelo(cj: str, nv: str, leitura: str):
    if nv == "convencional":
        return fe.Convencional(1.0, fe.sinal_lateral())
    cfg, C = I.circuitos(cj)
    return fe.Circuito(rede_de(C[nv], cfg, interface(cj, nv, leitura)), 1.0)


# ------------------------------------------------------------------------------------------------ trajetórias de vários segmentos
def trajetoria(semente: int, tipo: str, dt: float = 0.1) -> dict:
    """Seis segmentos de 20 s depois de 5 s de acomodação. Rumo com giro limitado e velocidade no corpo com aceleração limitada."""
    e, rng = E4["trajetorias"], np.random.default_rng([semente, E4["trajetorias"]["tipos"].index(tipo)])
    n, a, m = e["segmentos"], int(round(5.0 / dt)), int(round(e["segmento_s"] / dt))
    H, th, v = np.full(n, rng.uniform(0, 360)), np.zeros(n), np.full(n, 9.0)
    if tipo in ("rapidez", "completo"):
        v = rng.uniform(3, I.CRUZEIRO, n)
    if tipo in ("rumo", "completo"):
        H = rng.uniform(0, 360, n)
    if tipo in ("corpo", "completo"):
        th = rng.uniform(0, 360, n)
    if tipo == "parada":
        v = np.where(np.arange(n) % 2 == 0, I.CRUZEIRO, 0.0)
    seg = np.r_[np.zeros(a, int), np.repeat(np.arange(n), m)]
    psi, u = np.empty(len(seg)), np.empty(len(seg), complex)
    x, y = H[0], v[0] * np.exp(1j * th[0] * GRAU)
    for k, i in enumerate(seg):
        d = (H[i] - x + 180) % 360 - 180
        x += np.clip(d, -e["giro_graus_s"] * dt, e["giro_graus_s"] * dt)
        z = v[i] * np.exp(1j * th[i] * GRAU) - y
        y += z * min(1.0, e["aceleracao_m_s2"] * dt / max(abs(z), 1e-12))
        psi[k], u[k] = x, y
    return {"psi": psi, "vf": u.real, "vd": u.imag, "inicio": a}


def metricas_trajetoria(est: np.ndarray, ref: np.ndarray, dt: float) -> dict:
    """est, ref: velocidade no mundo [m/s] depois da acomodação. O atraso é o que minimiza o erro quadrático; ângulo e magnitude são medidos já sem ele."""
    c, t = E4["atraso"], np.arange(len(ref)) * dt
    taus = np.arange(0.0, c["max_s"] + 1e-9, c["passo_s"])
    k0 = int(np.ceil(c["max_s"] / dt))

    def atrasada(x):
        return np.interp(t[k0:] - x, t, ref.real) + 1j * np.interp(t[k0:] - x, t, ref.imag)
    e2 = [np.mean(np.abs(est[k0:] - atrasada(x)) ** 2) for x in taus]
    j = int(np.argmin(e2))
    r, y = atrasada(taus[j]), est[k0:]
    m = np.abs(r) > 1.0
    parado = np.abs(ref) < 1e-6
    fim = parado & (np.convolve(parado, np.ones(int(5 / dt)), "full")[:len(ref)] >= int(5 / dt) - 0.5)      # parado há pelo menos 5 s
    return {"erro_vetor": 100 * abs((est - ref).sum()) / np.abs(ref).sum(), "erro_instantaneo_m_s": float(np.abs(est - ref).mean()),
            "atraso_s": float(taus[j]) if np.ptp(np.abs(np.diff(ref))) > 1e-9 else np.nan, "erro_sem_atraso_m_s": float(np.sqrt(e2[j])),
            "angulo_graus": float(np.abs(np.angle(y[m] * np.conj(r[m]))).mean() / GRAU), "magnitude": float(np.abs(y[m]).sum() / np.abs(r[m]).sum()),
            "leitura_parado_m_s": float(np.abs(est[fim]).mean()) if fim.any() else np.nan}


def _dinamica(t) -> list:
    cj, nv, le = t
    sg, dt, out = fe.sinal_lateral(), 0.1, []
    trs = [(tp, s, trajetoria(s, tp, dt)) for tp in E4["trajetorias"]["tipos"] for s in P.sementes("trajetorias")]
    psi, vf, vd = (np.stack([x[2][k] for x in trs], axis=1) for k in ("psi", "vf", "vd"))
    ref = (vf + 1j * sg * vd) * np.exp(1j * psi * GRAU)
    est = ref if nv == "convencional" else modelo(cj, nv, le).rede.correr(psi, vf / I.VP, vd / I.VP, dt, dt)["z"]
    a = trs[0][2]["inicio"]
    for j, (tp, s, _) in enumerate(trs):
        out.append({"conjunto": cj, "nivel": nv, "leitura": le, "tipo": tp, "semente": s, **metricas_trajetoria(est[a:, j], ref[a:, j], dt)})
    return out


# ------------------------------------------------------------------------------------------------ regime: mapa e ajustes parciais
def _regime(t) -> tuple:
    """Mapa por direção no corpo e rapidez, e o efeito de ajustar a leitura só com cruzeiro ou só com manobras (mesma tônica)."""
    cj, nv, le = t
    cfg, C = I.circuitos(cj)
    x, g, sg = interface(cj, nv, le), N.grades(), cfg["sigma_lateral"]
    rede = Le.RedeLida(C[nv], x["parametros"], cfg, x["alvo"])
    aj, _ = N._dados()
    F, v, w = N.montar(le, N.atributos(rede, N.estados(rede, aj)["r"])), I.verdade(aj["H"], aj["th"], aj["v"], sg), K.pesos(aj)
    G, res, mapa = N.montar(le, N.atributos(rede, N.estados(rede, g)["r"])), [], []
    vv = I.verdade(g["H"], g["th"], g["v"], sg)
    for a in E4["ajustes"]:
        m = {"misto": np.ones(len(v), bool), "so_cruzeiro": aj["cruzeiro"], "so_manobra": ~aj["cruzeiro"]}[a]
        y = N.ajustar(le, F[:, m], v[m], w[m]) @ G
        y = y[0] + 1j * y[1]
        res.append({"conjunto": cj, "nivel": nv, "leitura": le, "ajuste": a, **N.medir(y, sg)})
        if a == "misto":
            p = g["parte"] == "geral"
            d = pd.DataFrame({"theta": g["th"][p], "rapidez_m_s": np.round(g["v"][p] * I.VP, 6), "erro": 100 * np.abs(y - vv)[p] / np.abs(vv[p]),
                              "angulo": np.abs(np.angle(y * np.conj(vv)))[p] / GRAU, "magnitude": np.abs(y[p]) / np.abs(vv[p])})
            mapa.append(d.groupby(["theta", "rapidez_m_s"], as_index=False).mean().assign(conjunto=cj, nivel=nv, leitura=le))
    return res, pd.concat(mapa)


def generalizacao(processos: int) -> None:
    P.conferir_heranca()
    T = [(cj, nv, le) for le in E4["leituras"] for nv in "DBA" for cj in CJS]
    with ProcessPoolExecutor(processos) as ex:
        din = ex.map(_dinamica, T + [("-", "convencional", "-")])
        reg = list(ex.map(_regime, T))
        P.gravar(pd.DataFrame([y for x in din for y in x]), "etapa4_trajetorias.csv.gz")
    P.gravar(pd.DataFrame([y for x in reg for y in x[0]]), "etapa4_ajustes.csv")
    P.gravar(pd.concat([x[1] for x in reg]), "etapa4_mapa.csv")


# ------------------------------------------------------------------------------------------------ missões
def _missao(t) -> tuple:
    rot, ids, cond = t
    t0, cj = time.perf_counter(), rot["conjunto"]
    if rot.get("familia"):
        cfg = h.config_conjunto(cj)
        f = next(x for x in _json("etapa3_interfaces.json")["fiacoes"] if (x["conjunto"], x["familia"], x["semente"]) == (cj, rot["familia"], rot["semente_fiacao"]))
        ar = N.fiacao(cj, rot["familia"], None if rot["semente_fiacao"] < 0 else rot["semente_fiacao"])
        if N.assinatura(ar) != f["sha256"]:
            raise RuntimeError("fiação diferente da calibrada")
        m = fe.Circuito(rede_de(N.circuito_de(cj, ar), cfg, f["interfaces"][rot["leitura"]]), 1.0) if rot["leitura"] in f["interfaces"] else None
    else:
        m = modelo(cj, rot["modelo"], rot["leitura"])
    if m is None:                                                         # sem calibração: falha em todos os voos
        df, sha = pd.DataFrame({"semente": ids, "erro_vetor": N.NUL["erro_sem_calibracao"], **{f"{k}_{x}": False for k in fe.METRICAS for x in P.rr.FOLGAS}}), ""
    else:
        df, sha = P.avaliar(m, ids, cond)
    return df.assign(**rot, condicao=cond), {**rot, "condicao": cond, "voos": len(ids), "calibrou": m is not None, "sinais_sha256": sha, "duracao_s": time.perf_counter() - t0,
                                             "memoria_max_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}


def rodar(T: list, processos: int, nome: str) -> None:
    P.conferir_heranca()
    with ProcessPoolExecutor(processos) as ex:
        r = list(ex.map(_missao, T))
    P.gravar(pd.concat([x[0] for x in r], ignore_index=True), f"{nome}.csv.gz")
    P.gravar(pd.DataFrame([x[1] for x in r]), f"{nome}_info.csv")


def missoes_leituras(processos: int) -> None:
    """L1 e L2; L0 e L3 são `por_modelo` e `por_modelo_leitura`, já rodados na etapa 1 com o mesmo registro."""
    c, ids = CFG["etapa2"]["missoes"], P.sementes("desenvolvimento")
    ids = ids[:c["voos"]]
    rodar([({"conjunto": cj, "modelo": nv, "leitura": le}, ids[i:i + 50], cond) for cond in c["condicoes"] for le in ("L1", "L2") for nv in "DBA" for cj in CJS
           for i in range(0, len(ids), 50)], processos, "etapa2_missoes")


def missoes_nulos(processos: int) -> None:
    c = N.NUL["missoes"]
    ids, sems = P.sementes("desenvolvimento")[:c["voos"]], P.sementes("nulos_exploracao")[:c["realizacoes"]]
    fi = [(f, -1) for f in N.NUL["uniformes"]] + [(f, s) for s in sems for f in N.FAMILIAS]
    rodar([({"conjunto": cj, "familia": f, "semente_fiacao": s, "leitura": c["leitura"]}, ids, c["condicao"]) for f, s in fi for cj in CJS], processos, "etapa3_missoes")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["generalizacao", "missoes_leituras", "missoes_nulos"])
    ap.add_argument("--processos", type=int, default=4)
    a_ = ap.parse_args()
    {"generalizacao": generalizacao, "missoes_leituras": missoes_leituras, "missoes_nulos": missoes_nulos}[a_.acao](a_.processos)
