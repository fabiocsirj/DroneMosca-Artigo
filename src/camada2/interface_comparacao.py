"""Etapa 2: calibração das interfaces e ensaio de desenvolvimento (config/interface_soma.yaml -> etapa2).

  python src/camada2/interface_comparacao.py calibrar        --processos 4     # sementes de calibração
  python src/camada2/interface_comparacao.py desenvolvimento --processos 4     # sementes de controle; não decide nada
"""
import argparse
import json
import resource
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import filtragem_equivalente as fe
import h2_substrato as h
import interface_leitura as Le
import interface_missao as M
import interface_soma as I
import retorno_reto as rr

E2, SAIDA, CJS = I.CFG["etapa2"], I.SAIDA, I.CFG["conjuntos"]
DIST, PROC = I.CFG["distancia_m"], fe.CFG["calibracao"]["processo"]
ESTRATEGIAS = list(E2["estrategias"])


def sementes(parte: str) -> list:
    if parte == "final" and I.CFG["status"] != "congelado":
        raise PermissionError("sementes finais bloqueadas até o congelamento aprovado por Fabio")
    s = I.CFG["sementes"][parte]
    return list(range(s["inicio"], s["inicio"] + s["n"]))


# ------------------------------------------------------------------------------------------------ calibração
def amostras(ids: list) -> dict:
    """1 cruzeiro frontal e 4 manobras (a última parada) por semente. Só rumo, direção no corpo e rapidez; nenhum resultado."""
    H, th, v, cruz = [], [], [], []
    for s in ids:
        rng = np.random.default_rng([s, 7])
        n = E2["manobras_por_semente"]
        H += [*rng.uniform(0, 360, n + 1)]
        th += [0.0, *rng.uniform(0, 360, n)]
        v += [I.CRUZEIRO / I.VP, *rng.uniform(0, I.CRUZEIRO / I.VP, n - 1), 0.0]
        cruz += [True] + [False] * n
    return {"H": np.array(H), "th": np.array(th), "v": np.array(v), "cruzeiro": np.array(cruz)}


def custo_J(est: np.ndarray, a: dict, sg: float) -> dict:
    er, c = np.abs(est - I.verdade(a["H"], a["th"], a["v"], sg)), a["cruzeiro"]
    par = ~c & (a["v"] == 0)
    x = {"erro_cruzeiro_m_s": float(er[c].mean()), "erro_manobra_m_s": float(er[~c].mean()), "repouso_m_s": float(er[par].mean())}
    return {"J_m": E2["tempo_cruzeiro_s"] * x["erro_cruzeiro_m_s"] + E2["tempo_manobra_s"] * x["erro_manobra_m_s"], "erro_cruzeiro_m_por_100m": 100 * x["erro_cruzeiro_m_s"] / I.CRUZEIRO, **x}


def pesos(a: dict) -> np.ndarray:
    c = a["cruzeiro"]
    return np.where(c, E2["tempo_cruzeiro_s"] ** 2 / c.sum(), E2["tempo_manobra_s"] ** 2 / (~c).sum())


def _rede(cj: str, nv: str, q: dict, alvo: str, coef=None):
    cfg, C = I.circuitos(cj)
    return Le.RedeLida(C[nv], q, cfg, alvo, coef)


def ajustar_avaliar(rede, leitura: str, sg: float, bussola_parada: bool = False) -> tuple:
    """Ajusta a leitura na 1ª metade das sementes e mede J na 2ª."""
    ids = sementes("calibracao")
    aj, sel = amostras(ids[:len(ids) // 2]), amostras(ids[len(ids) // 2:])

    def attr(a):
        H, vf, vd = I.entradas_corpo(a["H"], a["th"], a["v"])
        return rede.atributos(rede.fixo(0 * H if bussola_parada else H, vf, vd)["r"])
    coef = Le.ajustar(leitura, attr(aj), I.verdade(aj["H"], aj["th"], aj["v"], sg), pesos(aj))
    y = coef @ attr(sel)
    return coef, custo_J(y[0] + 1j * y[1], sel, sg)


def _candidato(t) -> list:
    cj, nv, fr, al = t
    cfg, C = I.circuitos(cj)
    p = h.parametros_nivel(cj, nv, cfg)
    anterior = fr is None                                          # interface comum: função original de rr
    q = rr.ponto_operacao(C[nv], p, cfg, E2["estrategias"]["comum"]["fracao"]) if anterior else I.ponto_operacao(C[nv], p, cfg, fr, al)
    rede, out = _rede(cj, nv, q, al), []
    for leitura in (["um_ganho"] if anterior else ["um_ganho", "calibrada"]):
        coef, J = ajustar_avaliar(rede, leitura, cfg["sigma_lateral"])
        out.append({"conjunto": cj, "nivel": nv, "ponto": "anterior" if anterior else "regime", "fracao": 0.5 if anterior else fr, "alvo": al, "leitura": leitura,
                    "convergiu": q["_convergiu"], **J, "coef": coef.tolist(), "parametros": {k: float(v) for k, v in q.items()}})
    return out


def selecionar(cands: list) -> dict:
    """Menor J; até `empate_m` do menor, a fração mais perto de 0,5 e depois a tônica em todos."""
    cands = [c for c in cands if c["convergiu"]]
    lim = min(c["J_m"] for c in cands) + E2["empate_m"]
    return min((c for c in cands if c["J_m"] <= lim), key=lambda c: (abs(c["fracao"] - 0.5), c["alvo"] != "todos", c["J_m"]))


def _controle_negativo(x: dict) -> dict:
    """Recalibra a leitura escolhida com a bússola parada (não pode navegar) e com os hΔB permutados (equivale a permutar as linhas da fiação;
    mostra quanto a leitura calibrada recupera sozinha)."""
    cfg, _ = I.circuitos(x["conjunto"])
    rede = _rede(x["conjunto"], x["nivel"], x["parametros"], x["alvo"])
    k = "erro_cruzeiro_m_por_100m"
    parada, L, perm = ajustar_avaliar(rede, x["leitura"], cfg["sigma_lateral"], True)[1][k], rede.Lh, []
    for s in range(E2["permutacoes"]):
        rede.Lh = L[:, np.random.default_rng(I.CFG["sementes"]["calibracao"]["inicio"] + s).permutation(L.shape[1])]
        perm.append(ajustar_avaliar(rede, x["leitura"], cfg["sigma_lateral"])[1][k])
    return {"conjunto": x["conjunto"], "nivel": x["nivel"], "original": x[k], "bussola_parada": parada, "permutada_mediana": float(np.median(perm)),
            "permutada_min": min(perm), "permutada_max": max(perm), "permutadas_dentro_de_5": float(np.mean(np.array(perm) <= 5))}


def calibrar(processos: int) -> dict:
    I.conferir_heranca()
    g = E2["grade"]
    T = [(cj, nv, None, "todos") for nv in "DBA" for cj in CJS] + [(cj, nv, f, a) for nv in "DBA" for cj in CJS for f in g["fracao"] for a in g["alvo"]]
    with ProcessPoolExecutor(processos) as ex:
        cands = [y for x in ex.map(_candidato, T) for y in x]
        esc = {}
        for cj in CJS:
            for nv in "ABD":
                m = [c for c in cands if c["conjunto"] == cj and c["nivel"] == nv]
                esc[f"{cj}|{nv}|comum"] = next(c for c in m if c["ponto"] == "anterior")
                for e_, le in (("por_modelo", "um_ganho"), ("por_modelo_leitura", "calibrada")):
                    esc[f"{cj}|{nv}|{e_}"] = selecionar([c for c in m if c["ponto"] == "regime" and c["leitura"] == le])
        neg = list(ex.map(_controle_negativo, [v for k, v in esc.items() if k.endswith("_leitura")]))
    r = {"escolhas": esc, "controles_negativos": neg, "bussola_parada_reprova": all(x["bussola_parada"] >= E2["controles_negativos_erro_min"] for x in neg),
         "permutada_reprova": all(x["permutada_min"] >= E2["controles_negativos_erro_min"] for x in neg),
         "metadados": rr._meta(rr.datetime.now(rr.timezone.utc)) | {"config": I.CFG}}
    SAIDA.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{k: v for k, v in c.items() if k not in ("coef", "parametros")} for c in cands]).to_csv(SAIDA / "etapa2_grade.csv", index=False, float_format="%.6g")
    (SAIDA / "etapa2_calibracao.json").write_text(json.dumps(r, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    return r


# ------------------------------------------------------------------------------------------------ missões
def modelo(cj: str, nv: str, estrategia: str):
    """Arquitetura calibrada, com a mesma interface de fe (aberta, iniciar, trecho)."""
    if nv == "convencional":
        return fe.Convencional(1.0, fe.sinal_lateral())
    x = json.loads((SAIDA / "etapa2_calibracao.json").read_text(encoding="utf-8"))["escolhas"][f"{cj}|{nv}|{estrategia}"]
    return fe.Circuito(_rede(cj, nv, x["parametros"], x["alvo"], np.array(x["coef"])), 1.0)


def celulas() -> list:
    return [(cj, nv, e_) for nv in "DBA" for cj in CJS for e_ in ESTRATEGIAS] + [("-", "convencional", "-")]


def _celula(t) -> dict:
    (cj, nv, e_), cond, ids, separada = t
    t0 = time.perf_counter()
    m, c = modelo(cj, nv, e_), M.componentes(ids, cond, M.duracao(DIST))
    voo = {**rr.gravar_voos(ids, cond, rr.duracao_voo(DIST)), "condicao": cond}
    s = fe.filtrar(voo, I.CFG["filtro"], PROC)
    tab = rr.tabela(m.aberta(s), voo, [DIST], lambda _: M.voar(m, c, I.CFG["filtro"], PROC, DIST, fe.sinal_lateral())).reset_index(drop=True)
    if separada:                                                   # a mesma missão com a parada instantânea e a permanência à parte
        ant = fe.avaliar_voo(m, voo, I.CFG["filtro"], PROC, DIST)[0].reset_index(drop=True)
        for f in rr.FOLGAS:
            for k in ("entrou", "parou", "permaneceu"):
                tab[f"sep_{k}_{f}"] = ant[f"{k}_{f}"]
    rot = {"conjunto": cj, "modelo": nv, "estrategia": e_, "condicao": cond}
    return {"df": tab.assign(**rot), "info": {**rot, "voos": len(ids), "sinais_sha256": fe.assinatura(s), "duracao_s": time.perf_counter() - t0,
                                              "memoria_max_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}}


def rodar(ids: list, conds: list, processos: int, lote: int, separada=(), quais: list | None = None) -> tuple:
    T = [(x, c, ids[i:i + lote], c in separada) for c in conds for x in quais or celulas() for i in range(0, len(ids), lote)]
    with ProcessPoolExecutor(processos) as ex:
        r = list(ex.map(_celula, T))
    return pd.concat([x["df"] for x in r], ignore_index=True), pd.DataFrame([x["info"] for x in r])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["calibrar", "desenvolvimento"])
    ap.add_argument("--processos", type=int, default=4)
    ap.add_argument("--condicoes", nargs="*")
    a_ = ap.parse_args()
    if a_.acao == "calibrar":
        r_ = calibrar(a_.processos)
        print({k: r_[k] for k in ("bussola_parada_reprova", "permutada_reprova")})
    else:
        for c_ in a_.condicoes or E2["desenvolvimento"]["condicoes"]:
            df_, inf_ = rodar(sementes("controle")[:E2["desenvolvimento"]["voos"]], [c_], a_.processos, 50, ("C4",))
            df_.to_csv(SAIDA / f"desenvolvimento_{c_}.csv.gz", index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0})
            inf_.to_csv(SAIDA / f"desenvolvimento_{c_}_info.csv", index=False)
            print(c_, "sinais idênticos:", (inf_.groupby(["condicao", inf_.groupby(["conjunto", "modelo", "estrategia"]).cumcount()])["sinais_sha256"].nunique() == 1).all(), flush=True)
