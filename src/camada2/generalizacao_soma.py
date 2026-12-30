"""Generalização da soma vetorial (config/generalizacao_soma.yaml; docs/generalizacao_soma_protocolo.md).

G = FlyWire v783 contra fiações nulas; P = ±30% nos pesos de D; L = leitura anatômica × leituras com outra fase; M = propriedades da fiação.
Reaproveita, sem alterar, a calibração, a avaliação e as missões do PR #89 (interface_nulos, interface_pareada, interface_execucao).

  python src/camada2/generalizacao_soma.py ensaio --pasta /tmp/x        # sementes já vistas: confere o caminho e as conferências, não decide
  python src/camada2/generalizacao_soma.py final --estagio regime         # G, P, L e M no regime; grava as decisões de G, P e L
  python src/camada2/generalizacao_soma.py final --estagio missoes        # missões do FlyWire; exige a decisão do regime

Cada estágio grava um arquivo por lote, continua de onde parou, recusa repetir um estágio decidido e recusa código ou configuração alterados.
"""
import argparse
import gzip
import hashlib
import json
import resource
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse

sys.path.insert(0, str(Path(__file__).parent))
import filtragem_equivalente as fe  # noqa: E402
import interface_comparacao as K  # noqa: E402
import interface_decodificador as Q  # noqa: E402
import interface_leitura as Le  # noqa: E402
import interface_missao as M  # noqa: E402
import interface_nulos as N  # noqa: E402
import interface_pareada as P  # noqa: E402
import interface_soma as I  # noqa: E402
import retorno_reto as rr  # noqa: E402

RAIZ = Path(__file__).resolve().parents[2]
ARQ = RAIZ / "config" / "generalizacao_soma.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA = RAIZ / CFG["saida"]
LEITURAS = list(CFG["leituras"])                                  # L3, LW, LF
FAMILIAS = CFG["G"]["familias"]
UNIFORMES = CFG["G"]["uniformes"]
GRUPOS = {"PFN_hdb": ({"PFNd", "PFNv"}, {"hDeltaB"}), "PFN_PFN": ({"PFNd", "PFNv"}, {"PFNd", "PFNv"}),
          "hdb_hdb": ({"hDeltaB"}, {"hDeltaB"}), "hdb_PFN": ({"hDeltaB"}, {"PFNd", "PFNv"})}
MARG, ALFA, F0 = CFG["margens"], CFG["alfa"], CFG["G"]["missoes"]["folga_energia"]
DECISAO = {"regime": "decisao_regime.json", "missoes": "decisao_missoes.json"}
CHAVE = ["conjunto", "familia", "semente"]
REPRODUCAO_SEMENTE = 17101


def sementes(parte: str) -> list:
    s = CFG["sementes"][parte]
    return list(range(s["inicio"], s["inicio"] + s["n"]))


def _sha(f: Path) -> str:
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def conferir_heranca() -> None:
    for arq, sha in {**CFG["herda"], **CFG["dados_flywire"]}.items():
        if _sha(RAIZ / arq) != sha:
            raise RuntimeError(f"{arq} mudou: protocolos, dados e resultados publicados não podem ser alterados")
    P.conferir_heranca()                                           # o PR #89 confere o próprio congelamento de herança


# ------------------------------------------------------------------------------------------------ fiações
def tarefa(cj: str, familia: str, semente: int = -1, **extra) -> dict:
    """Descrição JSON de uma fiação. nivel = D (todas) ou A/B (só FlyWire, relato e missões)."""
    return {"conjunto": cj, "familia": familia, "semente": int(semente), "nivel": "D", "amplitude": None, "forma": None, "so_L3": False,
            "guardar": False, **extra}


@lru_cache(maxsize=None)
def tipos_arestas(cj: str) -> tuple:
    a, tipo, _ = N.arestas(cj)
    return a["pre_pt_root_id"].map(tipo).to_numpy(str), a["post_pt_root_id"].map(tipo).to_numpy(str)


def mascara_grupo(cj: str, grupo: str) -> np.ndarray:
    pre, pos = tipos_arestas(cj)
    a, b = GRUPOS[grupo]
    return np.isin(pre, list(a)) & np.isin(pos, list(b))


def fiacao(t: dict) -> pd.DataFrame:
    cj, fam, sem = t["conjunto"], t["familia"], t["semente"]
    if fam in ("medida", *FAMILIAS, "religado_graus_ei", *UNIFORMES):
        return N.fiacao(cj, fam, None if sem < 0 else sem)
    a = N.arestas(cj)[0].copy()
    c, rng = a["syn_count"].to_numpy(float).copy(), (np.random.default_rng(sem) if sem >= 0 else None)       # uniformizar_* não sorteia
    if fam == "perturbada":
        amp = float(t["amplitude"])
        if t["forma"] == "aresta":
            c *= rng.uniform(1 - amp, 1 + amp, len(c))
        elif t["forma"] == "bloco":
            g = N.blocos(cj, False)
            c *= rng.uniform(1 - amp, 1 + amp, g.max() + 1)[g]
        else:
            raise ValueError(t["forma"])
        return a.assign(syn_count=c)
    if fam.startswith(("embaralhar_", "uniformizar_")):                # mexe só nos pares de tipos do grupo; o resto fica medido
        acao, grupo = fam.split("_", 1)
        m, g = mascara_grupo(cj, grupo), N.blocos(cj, False)
        for k in np.unique(g[m]):
            i = np.flatnonzero(m & (g == k))
            c[i] = rng.permutation(c[i]) if acao == "embaralhar" else c[i].mean()
        return a.assign(syn_count=c)
    if fam in ("transplante_PFN_hdb", "totais_hdb_iguais"):
        nulo = N.fiacao(cj, "religado_graus", sem)
        if fam == "totais_hdb_iguais":                                 # a escala por hΔB é feita no circuito (circuito())
            return nulo
        tipo = N.arestas(cj)[1]
        pre, pos = nulo["pre_pt_root_id"].map(tipo), nulo["post_pt_root_id"].map(tipo)
        fora = pre.isin(["PFNd", "PFNv"]) & (pos == "hDeltaB")
        return pd.concat([nulo[~fora], a[mascara_grupo(cj, "PFN_hdb")]], ignore_index=True)
    raise ValueError(fam)


def circuito(t: dict, ar: pd.DataFrame | None):
    cj = t["conjunto"]
    if t["nivel"] != "D":
        return I.circuitos(cj)[1][t["nivel"]]
    circ = N.circuito_de(cj, ar)
    if t["familia"] == "totais_hdb_iguais":                            # mesmo total de entrada dos PFN em todo hΔB (I.trocar, "totais_hdb")
        ip, ih = I._indices(circ)
        B = circ.base.toarray()
        x = B[np.ix_(ih, ip)]
        B[np.ix_(ih, ip)] = x * (x.sum() / len(ih) / x.sum(axis=1))[:, None]
        circ.base = sparse.csr_matrix(B)
    return circ


def fase_fiacao(circ) -> np.ndarray:
    """Fase [graus] implícita na fiação, por neurônio (NaN fora dos hΔB): arg Σ_j W_ij exp(i(φ_j + 180°·[PFNv])). Não usa atividade."""
    ip, ih = I._indices(circ)
    n = circ.neuronios
    W = circ.base.toarray()[np.ix_(ih, ip)]
    fp = n["fase"].to_numpy(float)[ip] + np.where(n["tipo"].to_numpy()[ip] == "PFNv", 180.0, 0.0)
    out = np.full(circ.n, np.nan)
    out[ih] = np.angle(W @ np.exp(1j * fp * I.GRAU)) / I.GRAU
    return out


@lru_cache(maxsize=None)
def _arestas_medidas(cj: str) -> frozenset:
    a = N.arestas(cj)[0]
    return frozenset(zip(a["pre_pt_root_id"], a["post_pt_root_id"]))


def propriedades(t: dict, circ, ar: pd.DataFrame | None) -> dict:
    """Propriedades estruturais (M1). Só da fiação, sem atividade."""
    try:
        e = N.estrutura(circ)
    except Exception:                                                  # A tem outra geometria
        return {}
    ip, ih = I._indices(circ)
    fw, fa = fase_fiacao(circ)[ih], circ.neuronios["fase"].to_numpy(float)[ih]
    out = {**e, "alinhamento_PFNd": e["vetorial_PFNd"] / e["total_PFNd"], "alinhamento_PFNv": e["vetorial_PFNv"] / e["total_PFNv"],
           "alinhamento_fase_fiacao": float(abs(np.exp(1j * (fw - fa) * I.GRAU).mean()))}
    if ar is not None:
        tipo = N.arestas(t["conjunto"])[1]
        pre, pos, s = ar["pre_pt_root_id"].map(tipo), ar["post_pt_root_id"].map(tipo), ar["syn_count"].to_numpy(float)
        pfn = ["PFNd", "PFNv"]
        par = set(zip(ar["pre_pt_root_id"], ar["post_pt_root_id"]))
        out |= {"fracao_arestas_originais": len(par & _arestas_medidas(t["conjunto"])) / len(par),
                "peso_PFN_PFN_rel": float(s[pre.isin(pfn) & pos.isin(pfn)].sum() / s.sum()),
                "peso_hdb_rec_rel": float(s[(pre == "hDeltaB") & (pos == "hDeltaB")].sum() / s.sum())}
    return out


# ------------------------------------------------------------------------------------------------ leituras
def _z(L: np.ndarray, r: np.ndarray, idx: np.ndarray) -> np.ndarray:
    return (L @ r[idx])[-2:]


def atributos(leitura: str, rede, r: np.ndarray, fase: np.ndarray | None) -> np.ndarray:
    """[6, lote] = (Re z, Im z, 4 taxas médias de PFN). L3: fase anatômica (rede.Lh). LW: fase da fiação, mesma projeção pinv. LF: fase funcional,
    projeção simples exp(iφ)/n, como L3_fase_funcional do PR #89."""
    pfn = N.atributos(rede, r)["pfn"]
    if leitura == "L3":
        return N.montar("L3", N.atributos(rede, r))
    if leitura == "LW":
        f = fase[rede.idx_h] * I.GRAU
        z = _z(np.linalg.pinv(np.c_[np.ones_like(f), np.cos(f), np.sin(f)]), r, rede.idx_h)
    elif leitura == "LF":
        c = (np.exp(1j * fase) / len(fase)) @ r[rede.idx_h]
        z = np.stack([c.real, c.imag])
    else:
        raise ValueError(leitura)
    return np.concatenate([z, pfn])


def ajustar_medir(F0: np.ndarray, F1: np.ndarray, sg: float) -> tuple:
    """A conta de N.ajustar_medir para qualquer conjunto de atributos: ajusta na 1ª metade das sementes e mede J na 2ª."""
    aj, sel = N._dados()
    coef = N.ajustar("L3", F0, I.verdade(aj["H"], aj["th"], aj["v"], sg), K.pesos(aj))
    y = coef @ F1
    return coef, K.custo_J(y[0] + 1j * y[1], sel, sg)


def candidatos(circ, p: dict, cfg: dict, leituras: tuple) -> list:
    """N.candidatos com as leituras LW e LF ajustadas sobre os mesmos estados. L3 é a mesma conta do PR #89."""
    out, sg, fw = [], cfg["sigma_lateral"], fase_fiacao(circ)
    aj, _ = N._dados()
    for fr in I.CFG["etapa2"]["grade"]["fracao"]:
        for al in I.CFG["etapa2"]["grade"]["alvo"]:
            if fr == 0 and al == "pfn":                                # sem tônica os alvos coincidem
                out += [{**x, "alvo": "pfn"} for x in out if x["fracao"] == 0]
                continue
            q = N.ponto_operacao(circ, p, cfg, fr, al)
            base = {"fracao": fr, "alvo": al, "parametros": q, "convergiu": q["_convergiu"], "atingiu": q["_atingiu"], "metodo": q["_metodo"]}
            if not q["_convergiu"]:
                out += [{**base, "leitura": le, "J_m": np.inf, "coef": None, "fase": None} for le in leituras]
                continue
            rede = Le.RedeLida(circ, q, cfg, al)
            s = [N.estados(rede, a) for a in N._dados()]
            base |= {"residuo": max(x["residuo"] for x in s), "saturados": float(max((x["r"] >= 0.99 * N.RMAX).mean() for x in s))}
            for le in leituras:
                if le == "L3":
                    coef, J = N.ajustar_medir("L3", tuple(N.atributos(rede, x["r"]) for x in s), sg)
                    fase = None
                else:
                    fase = fw if le == "LW" else Q.fases_funcionais(s[0]["r"][rede.idx_h][:, aj["cruzeiro"]], aj["H"][aj["cruzeiro"]])
                    coef, J = ajustar_medir(*(atributos(le, rede, x["r"], fase) for x in s), sg)
                out.append({**base, "leitura": le, "coef": coef, "fase": fase, **J})
    return out


def _ruido(F, rede, x: dict, le: str, rg: np.ndarray, sg: float) -> dict:
    """Ruído nas taxas que a leitura enxerga, sem recalibrar: média de 20 realizações, a mesma semente para toda fiação."""
    out = {}
    for q in CFG["relato_leituras"]["ruido_rel"]:
        rng, m = np.random.default_rng(sementes("ruido")[0]), []
        for _ in range(CFG["relato_leituras"]["realizacoes_ruido"]):
            y = np.asarray(x["coef"]) @ F(le, rede, np.maximum(rg + q * rg.max() * rng.standard_normal(rg.shape), 0.0), x["fase"])
            m.append(N.medir(y[0] + 1j * y[1], sg))
        out |= {f"{k}_ruido_{q}": float(np.mean([z[k] for z in m])) for k in ("erro_cruzeiro", "erro_geral")}
    return out


def _linear_otimo(rede, rg: np.ndarray, sg: float) -> list:
    """Decodificador linear ótimo do PR #89 (19 hΔB + constante) na célula de L3, com a semente de ruído deste protocolo."""
    aj, _ = N._dados()
    ra, ih = N.estados(rede, aj)["r"], rede.idx_h
    v, w = I.verdade(aj["H"], aj["th"], aj["v"], sg), K.pesos(aj)
    out = []
    for q in (0.0, *CFG["relato_leituras"]["ruido_rel"]):
        dp = q * rg.max()
        cl = Q.otimo_linear(np.concatenate([ra[ih], np.ones((1, ra.shape[1]))]), v, w, np.r_[np.full(len(ih), dp), 0.0], Q.D["lambda_minimo"])
        rng, m = np.random.default_rng(sementes("ruido")[0]), []
        for _ in range(CFG["relato_leituras"]["realizacoes_ruido"] if q else 1):
            r = np.maximum(rg + dp * rng.standard_normal(rg.shape), 0.0) if q else rg
            y = cl @ np.concatenate([r[ih], np.ones((1, r.shape[1]))])
            m.append(N.medir(y[0] + 1j * y[1], sg))
        out.append({"ruido_rel": q, **{k: float(np.mean([z[k] for z in m])) for k in ("erro_cruzeiro", "erro_geral")}})
    return out


def avaliar(circ, cfg: dict, x: dict, le: str, completo: bool) -> tuple:
    """(métricas na grade, estimativa complexa na grade) de uma leitura na célula x."""
    g, sg = N.grades(), cfg["sigma_lateral"]
    if le == "L3":
        m = N.avaliar(circ, cfg, x["parametros"], x["alvo"], "L3", x["coef"])     # inclui biestabilidade, saturação e hΔB calados
    rede = Le.RedeLida(circ, x["parametros"], cfg, x["alvo"])
    rg = N.estados(rede, g)["r"]
    y = np.asarray(x["coef"]) @ atributos(le, rede, rg, x["fase"])
    est = y[0] + 1j * y[1]
    if le != "L3":
        m = N.medir(est, sg)
    if completo:
        m |= _ruido(atributos, rede, x, le, rg, sg)
    return m, est


def _info(x: dict) -> dict:
    q = x["parametros"]
    return {"fracao": x["fracao"], "alvo": x["alvo"], "J_m": x["J_m"], "metodo": x["metodo"], "atingiu_folga": bool(x["atingiu"]), "max_pfn": q["_max_pfn"], "max_hdb": q["_max_hdb"],
            "saturados": x["saturados"]}


def _controles_D(circ, cfg: dict, x: dict) -> dict:
    """Bússola parada (controle negativo) e ponto fixo × simulação de 12 s, na célula de L3."""
    sg, g = cfg["sigma_lateral"], N.grades()
    rede = Le.RedeLida(circ, x["parametros"], cfg, x["alvo"])
    est0 = [N.estados(rede, a, True)["r"] for a in N._dados()]
    coef, _ = N.ajustar_medir("L3", tuple(N.atributos(rede, r) for r in est0), sg)
    y = coef @ N.montar("L3", N.atributos(rede, N.estados(rede, g, True)["r"]))
    parada = N.medir(y[0] + 1j * y[1], sg)["erro_cruzeiro"]
    return {"bussola_parada_erro_cruzeiro": parada, "dinamica_dif_rel": dinamica(circ, cfg, x)}


def dinamica(circ, cfg: dict, x: dict) -> float:
    r = I.Rede(circ, x["parametros"], cfg, x["alvo"])
    H, th, v = I.grade(45.0, I.E1["theta_graus"][::3], [0.4, 0.8])
    e = I.entradas_corpo(H, th, v)
    zf, zs = r.fixo(*e)["z"], r.correr(*(np.tile(y, (12, 1)) for y in e), 1.0, 1.0)["z"][-1]
    return float((np.abs(zf - zs) / np.abs(zf).max()).max())


def _uma(t: dict) -> dict:
    """Uma fiação: calibração com as três leituras, avaliação na grade, relatos de ruído e propriedades."""
    t0 = time.perf_counter()
    cj, cfg = t["conjunto"], N.h.config_conjunto(t["conjunto"])
    ar = fiacao(t) if t["nivel"] == "D" else None
    circ = circuito(t, ar)
    p = N.h.parametros_nivel(cj, t["nivel"], cfg)
    leit = ("L3",) if t["so_L3"] else tuple(LEITURAS)
    cands = candidatos(circ, p, cfg, leit)
    base = {k: t[k] for k in ("conjunto", "familia", "semente", "nivel", "amplitude", "forma")}
    linhas, est, interfaces, completo = [], {}, {}, not t["so_L3"]
    escolhidas = {le: N.escolher(cands, le) for le in leit}
    for le in leit:
        x = escolhidas[le]
        if x is None:
            linhas.append({**base, "leitura": le, "celula": "propria", **N.linha_falha()})
            continue
        m, e = avaliar(circ, cfg, x, le, completo)
        linhas.append({**base, "leitura": le, "celula": "propria", "calibrou": True, **_info(x), **m})
        est[le] = e
    if completo and escolhidas["L3"] is not None:
        x3 = escolhidas["L3"]
        for le in ("LW", "LF"):                                        # LW e LF na célula escolhida por L3
            x = next(c for c in cands if c["leitura"] == le and c["fracao"] == x3["fracao"] and c["alvo"] == x3["alvo"])
            linhas.append({**base, "leitura": le, "celula": "de_L3", "calibrou": True, **_info(x), **avaliar(circ, cfg, x, le, False)[0]})
        rede = Le.RedeLida(circ, x3["parametros"], cfg, x3["alvo"])
        for y in _linear_otimo(rede, N.estados(rede, N.grades())["r"], cfg["sigma_lateral"]):
            linhas.append({**base, "leitura": f"LO_{y.pop('ruido_rel')}", "celula": "de_L3", "calibrou": True, **y})
    if escolhidas["L3"] is not None:
        x3 = escolhidas["L3"]
        interfaces["L3"] = {"parametros": x3["parametros"], "alvo": x3["alvo"], "fracao": x3["fracao"], "coef": N.coef6("L3", x3["coef"]).tolist(), "J_m": x3["J_m"]}
    extra = {}
    if t["familia"] == "medida" and escolhidas["L3"] is not None:
        extra = _controles_D(circ, cfg, escolhidas["L3"])
    elif t["nivel"] != "D" and escolhidas["L3"] is not None:
        extra = {"dinamica_dif_rel": dinamica(circ, cfg, escolhidas["L3"])}
    info = {**base, "sha256": N.assinatura(ar) if ar is not None else "", "duracao_s": time.perf_counter() - t0, "interfaces": interfaces,
            "propriedades": propriedades(t, circ, ar), "controles": extra, "mem_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            "celulas_sem_folga": sum(not c["atingiu"] for c in cands if c["leitura"] == "L3"), "celulas_inuteis": sum(not c["convergiu"] for c in cands if c["leitura"] == "L3")}
    if t["familia"] == "religado_graus":
        info["igual_ao_nulo_ei"] = N.assinatura(fiacao({**t, "familia": "religado_graus_ei"})) == info["sha256"]
    if t["guardar"]:                                                   # conferência independente: estimativas e métricas em precisão completa
        info["estimativas"] = {le: [e.real.tolist(), e.imag.tolist()] for le, e in est.items() if le in ("L3", "LW")}
        info["metricas_exatas"] = {y["leitura"]: {m: y[m] for m in CFG["metricas"]} for y in linhas if y["celula"] == "propria" and y["leitura"] in ("L3", "LW") and y.get("calibrou")}
    return {"linhas": linhas, "info": info}


# ------------------------------------------------------------------------------------------------ lista de tarefas do regime
def tarefas_regime(s: dict) -> list:
    """s: sementes por parte (permite o ensaio com sementes já vistas). Ordem fixa: a lista é conferida na retomada."""
    T, G_, L_ = [], CFG["G"], CFG["L"]
    guardar = 10                                                       # conferência independente: as 10 primeiras fiações de cada família
    for cj in ("hemibrain", "malecns"):                                # reprodução do PR #89 (resultado publicado)
        T += [tarefa(cj, "medida", so_L3=True, controle="reproducao")] + [tarefa(cj, f, REPRODUCAO_SEMENTE, so_L3=True, controle="reproducao") for f in FAMILIAS]
    for cj in ("flywire", "hemibrain", "malecns"):
        T += [tarefa(cj, "medida", guardar=True)] + [tarefa(cj, f, guardar=True) for f in UNIFORMES]
        n = G_["realizacoes"] if cj == "flywire" else L_["realizacoes"]
        T += [tarefa(cj, f, x, guardar=i < guardar) for i, x in enumerate(s["nulos"][:n]) for f in FAMILIAS]
    for nv in ("B", "A"):
        T.append(tarefa("flywire", f"nivel_{nv}", nivel=nv))
    pr = CFG["P"]["principal"]
    for cj in ("hemibrain", "malecns"):
        T += [tarefa(cj, "perturbada", x, amplitude=pr["amplitude"], forma=pr["forma"], so_L3=True) for x in s["perturbacao_030"][:pr["realizacoes"]]]
    for r in CFG["P"]["relato"]:
        parte = "perturbacao_blocos_030" if r["forma"] == "bloco" else {0.15: "perturbacao_015", 0.5: "perturbacao_050", 0.3: "perturbacao_030"}[r["amplitude"]]
        for cj in [r["conjunto"]] if "conjunto" in r else ["hemibrain", "malecns"]:
            T += [tarefa(cj, "perturbada", x, amplitude=r["amplitude"], forma=r["forma"], so_L3=True, relato=True) for x in s[parte][:r["realizacoes"]]]
    m = CFG["M"]
    for cj in ("flywire", "hemibrain", "malecns"):
        for b in m["M2_necessidade"]["blocos"]:
            T += [tarefa(cj, f"embaralhar_{b}", x, so_L3=True) for x in s["mecanismo_blocos"][:m["M2_necessidade"]["embaralhar"]]]
            T.append(tarefa(cj, f"uniformizar_{b}", so_L3=True))
        for x in s["mecanismo_transplante"][:m["M3_suficiencia"]["realizacoes"]]:
            T += [tarefa(cj, "religado_graus", x, so_L3=True, mecanismo=True), tarefa(cj, "transplante_PFN_hdb", x, so_L3=True), tarefa(cj, "totais_hdb_iguais", x, so_L3=True)]
    return T


def sementes_finais() -> dict:
    return {k: sementes(k) for k in ("nulos", "perturbacao_030", "perturbacao_015", "perturbacao_050", "perturbacao_blocos_030", "mecanismo_blocos", "mecanismo_transplante")}


# ------------------------------------------------------------------------------------------------ execução em lotes
def impressao() -> dict:
    return {"config": _sha(ARQ), "codigo": {f: _sha(RAIZ / f) for f in CFG.get("congelado", {})}}


def em_lotes(funcao, tarefas: list, processos: int, pasta: Path) -> list:
    """Como interface_execucao.em_lotes, com a impressão deste protocolo."""
    pasta.mkdir(parents=True, exist_ok=True)
    marca, agora = pasta / "impressao.json", impressao()
    if marca.exists() and json.loads(marca.read_text(encoding="utf-8")) != agora:
        raise RuntimeError("os lotes gravados são de outra configuração ou de outro código")
    marca.write_text(json.dumps(agora, indent=1), encoding="utf-8")
    falta = [(i, t) for i, t in enumerate(tarefas) if not (pasta / f"{i:05d}.json").exists()]
    with ProcessPoolExecutor(processos) as ex:
        fut = {ex.submit(funcao, t): (i, t) for i, t in falta}
        try:
            for k, f in enumerate(as_completed(fut), 1):
                i, t = fut[f]
                tmp = pasta / f"{i:05d}.tmp"
                tmp.write_text(json.dumps({"tarefa": t, "r": f.result()}, default=float), encoding="utf-8")
                tmp.rename(pasta / f"{i:05d}.json")
                if k % 50 == 0 or k == len(falta):
                    print(f"{datetime.now():%d/%m %H:%M} {pasta.name}: {len(tarefas) - len(falta) + k}/{len(tarefas)}", flush=True)
        except BaseException:
            ex.shutdown(cancel_futures=True)
            raise
    out = [json.loads((pasta / f"{i:05d}.json").read_text(encoding="utf-8")) for i in range(len(tarefas))]
    if [x["tarefa"] for x in out] != json.loads(json.dumps(tarefas)):
        raise RuntimeError("os lotes gravados são de outra lista de tarefas")
    return [x["r"] for x in out]


# ------------------------------------------------------------------------------------------------ estatística (semente deste protocolo)
def _rng():
    return np.random.default_rng(CFG["semente_bootstrap"])


def classificar(ic: list, margem: float) -> str:
    """Classes do PR #89 (interface_prospectiva.classificar). Ganho positivo = D melhor."""
    lo, hi = ic
    if lo > margem:
        return "superior"
    if lo >= -margem and hi <= margem:
        return "equivalente"
    if lo >= -margem:
        return "nao_inferior"
    return "inferior" if hi < -margem else "inconclusiva"


def conjuncao(classes: list) -> str:
    s = set(classes)
    if len(s) == 1:
        return s.pop()
    return "nao_inferior" if s <= {"superior", "equivalente", "nao_inferior"} else "inconclusiva"


def holm(ps: dict) -> dict:
    out, m, ant = {}, len(ps), 0.0
    for i, (k, p) in enumerate(sorted(ps.items(), key=lambda x: x[1])):
        ant = max(ant, min(1.0, (m - i) * p))
        out[k] = ant
    return out


def ganho_fiacoes(d: float, nulos: np.ndarray) -> dict:
    x = np.asarray(nulos, float)
    i = _rng().integers(0, len(x), (CFG["bootstrap"], len(x)))
    return {"ganho": float(np.median(x) - d), "ic95": [float(v) for v in np.quantile(np.median(x[i], axis=1) - d, [0.025, 0.975])]}


def posicao(d: float, nulos: np.ndarray) -> dict:
    x, n = int((np.asarray(nulos) <= d).sum()), len(nulos)
    return {"n": n, "nulos_ate_D": x, "fracao": x / n, "p": (1 + x) / (n + 1)}


def estagio1(df: pd.DataFrame, metrica: str, conjuntos: list) -> dict:
    """Regra do estágio 1 do PR #89. df: uma leitura, linhas de D (medida) e das famílias; sem calibração já vem com 100."""
    out = {}
    for cj in conjuntos:
        x = df[df["conjunto"] == cj]
        d = float(x.loc[x["familia"] == "medida", metrica].iloc[0])
        r = {f: {"D": d, "mediana_nulos": float(x.loc[x["familia"] == f, metrica].median()), **posicao(d, x.loc[x["familia"] == f, metrica]),
                 **ganho_fiacoes(d, x.loc[x["familia"] == f, metrica])} for f in FAMILIAS}
        for f, p in holm({f: r[f]["p"] for f in FAMILIAS}).items():
            r[f]["p_holm"] = p
            c = classificar(r[f]["ic95"], MARG["erro"])
            r[f]["classe"] = "nao_inferior" if c == "superior" and p > ALFA else c
        out[cj] = r
    return {"por_conjunto": out, "decisao": {f: conjuncao([out[cj][f]["classe"] for cj in conjuntos]) for f in FAMILIAS}}


def auc(a: np.ndarray, b: np.ndarray) -> float:
    """P(a < b) + P(a = b)/2."""
    a, b = np.sort(np.asarray(a, float)), np.asarray(b, float)
    menor, ate = np.searchsorted(a, b, "left"), np.searchsorted(a, b, "right")
    return float((menor + (ate - menor) / 2).sum() / (len(a) * len(b)))


def p1(dp: np.ndarray, nulos: np.ndarray) -> dict:
    """mediana(nulos) − mediana(D perturbado) e AUC = P(D perturbado < nulo), bootstrap independente dos dois conjuntos."""
    dp, x, rng = np.asarray(dp, float), np.asarray(nulos, float), _rng()
    g, a = np.empty(CFG["bootstrap"]), np.empty(CFG["bootstrap"])
    for b in range(len(g)):
        u, v = dp[rng.integers(0, len(dp), len(dp))], x[rng.integers(0, len(x), len(x))]
        g[b], a[b] = np.median(v) - np.median(u), auc(u, v)
    ic, ica = [float(z) for z in np.quantile(g, [0.025, 0.975])], [float(z) for z in np.quantile(a, [0.025, 0.975])]
    c = classificar(ic, MARG["erro"])
    if c == "superior" and ica[0] <= 0.95:
        c = "nao_inferior"
    return {"ganho": float(np.median(x) - np.median(dp)), "ic95": ic, "auc": auc(dp, x), "ic95_auc": ica, "classe": c}


def p2(d: float, dp: np.ndarray) -> dict:
    """mediana(D perturbado) − D, como no pré-registro (P.P2_estabilidade). Positivo = a perturbação piora, isto é, favorece o D original.
    Equivalente = a perturbação não muda D além da margem. Não inferior e superior se referem ao D original: não significam que a perturbação
    seja equivalente. Errata: até 9b4b8e9 o sinal estava invertido (docs/generalizacao_soma_errata.md)."""
    dp = np.asarray(dp, float)
    i = _rng().integers(0, len(dp), (CFG["bootstrap"], len(dp)))
    ic = [float(z) for z in np.quantile(np.median(dp[i], axis=1) - d, [0.025, 0.975])]
    return {"D": d, "mediana_perturbados": float(np.median(dp)), "ganho": float(np.median(dp) - d), "ic95": ic, "classe": classificar(ic, MARG["erro"]),
            "quantis_perturbados": [float(z) for z in np.quantile(dp, [0.05, 0.25, 0.5, 0.75, 0.95])]}


def ganho_cruzado(d: np.ndarray, nulos: np.ndarray) -> dict:
    d, x, rng = np.asarray(d, float), np.asarray(nulos, float), _rng()
    m = np.empty(CFG["bootstrap"])
    for b in range(len(m)):
        f, v = rng.integers(0, len(x), len(x)), rng.integers(0, len(d), len(d))
        m[b] = x[f][:, v].mean() - d[v].mean()
    return {"ganho": float(x.mean() - d.mean()), "ic95": [float(v) for v in np.quantile(m, [0.025, 0.975])]}


def ic_media(dif: np.ndarray) -> dict:
    dif, rng = np.asarray(dif, float), _rng()
    m = dif[rng.integers(0, len(dif), (CFG["bootstrap"], len(dif)))].mean(axis=1)
    return {"media": float(dif.mean()), "ic95": [float(x) for x in np.quantile(m, [0.025, 0.975])]}


# ------------------------------------------------------------------------------------------------ decisões e conferências do regime
def tabelas(r: list) -> tuple:
    d = pd.DataFrame([y for x in r for y in x["linhas"]])
    infos = [x["info"] for x in r]
    return d, infos


def _flag(d: pd.DataFrame, k: str) -> pd.Series:
    return d[k].fillna(False).astype(bool) if k in d else pd.Series(False, index=d.index)


def principais(d: pd.DataFrame) -> pd.DataFrame:
    """D e as famílias das perguntas G e L: sem a reprodução do PR #89 e sem os religados usados só no mecanismo (M3)."""
    rep = d["controle"].astype(str).eq("reproducao") if "controle" in d else pd.Series(False, index=d.index)
    return d[d["familia"].isin(["medida", *FAMILIAS]) & ~rep & ~_flag(d, "mecanismo")]


def _principal(d: pd.DataFrame, leitura: str) -> pd.DataFrame:
    x = d[(d["leitura"] == leitura) & (d["celula"] == "propria") & (d["nivel"] == "D")].copy()
    return x.fillna({m: 100.0 for m in CFG["metricas"]})


def decidir_regime(d: pd.DataFrame) -> dict:
    mets, sens = CFG["metricas"], CFG["conjuntos"]["sensibilidade"]
    rep = principais(d)
    out = {"G": {m: estagio1(_principal(rep, "L3"), m, ["flywire"]) for m in mets}}
    out["L"] = {le: {m: estagio1(_principal(rep, le), m, sens) for m in mets} for le in CFG["L"]["leituras_decidem"]}
    out["L_relato_flywire"] = {le: {m: estagio1(_principal(rep, le), m, ["flywire"]) for m in mets} for le in ("LW", "LF")}
    x3 = _principal(d, "L3")
    pr = CFG["P"]["principal"]
    pt = x3[(x3["familia"] == "perturbada") & (x3["amplitude"] == pr["amplitude"]) & (x3["forma"] == pr["forma"]) & ~_flag(x3, "relato")]
    P_ = {"P1": {}, "P2": {}}
    for m in mets:
        r1, r2 = {}, {}
        for cj in sens:
            dp = pt.loc[pt["conjunto"] == cj, m].to_numpy()
            nul = _principal(rep, "L3")
            nul = nul[nul["conjunto"] == cj]
            r1[cj] = {f: p1(dp, nul.loc[nul["familia"] == f, m].to_numpy()) for f in FAMILIAS}
            r2[cj] = p2(float(nul.loc[nul["familia"] == "medida", m].iloc[0]), dp)
        P_["P1"][m] = {"por_conjunto": r1, "decisao": {f: conjuncao([r1[cj][f]["classe"] for cj in sens]) for f in FAMILIAS}}
        P_["P2"][m] = {"por_conjunto": r2, "decisao": conjuncao([r2[cj]["classe"] for cj in sens])}
    out["P"] = P_
    return out


def conferir_regime(d: pd.DataFrame, infos: list, n_nulos: dict, publicadas: set, ref: pd.DataFrame | None) -> dict:
    """n_nulos = {conjunto: fiações por família}. publicadas: sha256 das fiações dos PRs anteriores. ref: regime.csv.gz do PR #89 (reprodução)."""
    x = _principal(d, "L3")
    novas = [i for i in infos if i.get("sha256") and i.get("controle") != "reproducao"]
    q = _principal(principais(d), "L3")
    q = q[q["familia"].isin(FAMILIAS)].groupby(["conjunto", "familia"])["semente"].agg(["size", "nunique"])
    sha_nulos = [i["sha256"] for i in novas if i["familia"] in FAMILIAS and not i.get("mecanismo")]
    D_sha = {i["conjunto"]: i["sha256"] for i in infos if i["familia"] == "medida"}
    pert = [i for i in infos if i["familia"] == "perturbada"]
    c = {"completa": all(int(q.loc[(cj, f), "size"]) == n == int(q.loc[(cj, f), "nunique"]) for cj, n in n_nulos.items() for f in FAMILIAS),
         "erro_finito": bool(np.isfinite(x[CFG["metricas"]].to_numpy(float)).all()),
         "fiacoes_distintas": len(set(sha_nulos)) == len(sha_nulos) and len({i["sha256"] for i in pert}) == len(pert),
         "nenhuma_fiacao_publicada": not ({i["sha256"] for i in novas if i["familia"] != "medida" and i["familia"] not in UNIFORMES} & publicadas),
         "graus_igual_graus_ei": all(i["igual_ao_nulo_ei"] for i in infos if i["familia"] == "religado_graus"),
         "perturbadas_diferentes_de_D": all(i["sha256"] != D_sha[i["conjunto"]] for i in pert),
         "dinamica": all(i["controles"].get("dinamica_dif_rel", 0.0) <= CFG["controles"]["dinamica"]["tolerancia_rel"] for i in infos if i["controles"]),
         "bussola_parada_falha": all(i["controles"]["bussola_parada_erro_cruzeiro"] > CFG["controles"]["bussola_parada_D"]["erro_cruzeiro_min"]
                                     for i in infos if "bussola_parada_erro_cruzeiro" in i["controles"])}
    if ref is not None:
        rr_ = ref[(ref["comparacao"] == "B") & (ref["leitura"] == "L3")].set_index(CHAVE)
        rp = d[d["controle"].astype(str).eq("reproducao") & (d["leitura"] == "L3")]
        dif = [abs(float(rr_.loc[(r["conjunto"], r["familia"], r["semente"]), m]) - float(r[m])) for _, r in rp.iterrows() for m in CFG["metricas"]]
        c["D_recalibrado_igual_ao_publicado"] = bool(len(dif) == 2 * 2 * (1 + len(FAMILIAS)) and max(dif) <= CFG["controles"]["reproducao_pr89"]["tolerancia_abs"])
    return c


def publicadas() -> set:
    a = json.loads(gzip.decompress((RAIZ / "resultados/interface_fiacao/final/interfaces.json.gz").read_bytes()))
    b = json.loads((RAIZ / "resultados/interface_fiacao/etapa3_interfaces.json").read_text(encoding="utf-8"))["fiacoes"]
    return {x["sha256"] for x in [*a, *b]}


# ------------------------------------------------------------------------------------------------ missões (FlyWire)
def sinal(cj: str) -> float:
    return float(N.h.config_conjunto(cj)["sigma_lateral"])


def avaliar_missao(m, ids: list, cond: str, sg: float) -> tuple:
    """interface_pareada.avaliar com o sinal lateral do conjunto (o do PR #89 é comum a hemibrain e male CNS, −1)."""
    dist = P.DIST
    c = P.registro(ids, cond, dist)
    voo = P.recortar(c["voo"], int(round(rr.duracao_voo(dist) / c["voo"]["dt"])))
    s = fe.filtrar(voo, P.FILTRO, P.PROC)
    tab = rr.tabela(m.aberta(s), voo, [dist], lambda _: M.voar(m, c, P.FILTRO, P.PROC, dist, sg)).reset_index(drop=True)
    return P.reserva(tab, dist), fe.assinatura(s)


def _modelo(rot: dict, info: dict | None):
    cj = rot["conjunto"]
    if rot["modelo"] == "convencional":
        return fe.Convencional(1.0, sinal(cj))
    if info is None or "L3" not in info["interfaces"]:
        return None
    t = tarefa(cj, rot["familia"], rot["semente_fiacao"], nivel=rot["nivel"])
    ar = fiacao(t) if t["nivel"] == "D" else None
    if ar is not None and N.assinatura(ar) != info["sha256"]:
        raise RuntimeError("fiação diferente da calibrada")
    return fe.Circuito(Le.RedeLida(circuito(t, ar), info["interfaces"]["L3"]["parametros"], N.h.config_conjunto(cj), info["interfaces"]["L3"]["alvo"],
                                   np.array(info["interfaces"]["L3"]["coef"])), 1.0)


def _missao(t) -> dict:
    rot, info, ids, cond = t
    t0, m = time.perf_counter(), _modelo(rot, info)
    if m is None:
        df, sha = pd.DataFrame({"semente": ids, "erro_vetor": N.NUL["erro_sem_calibracao"], **{f"{k}_{x}": False for k in fe.METRICAS for x in rr.FOLGAS}}), ""
    else:
        df, sha = avaliar_missao(m, ids, cond, sinal(rot["conjunto"]))
    return {"voos": df.assign(**rot, condicao=cond).to_dict("records"),
            "info": {**rot, "condicao": cond, "primeira_semente": ids[0], "calibrou": m is not None, "sinais_sha256": sha, "duracao_s": time.perf_counter() - t0,
                     "memoria_max_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}}


def _rot(modelo: str, familia: str = "", semente: int = -1, nivel: str = "D") -> dict:
    """semente_fiacao: a coluna `semente` das missões é a do voo."""
    return {"conjunto": "flywire", "modelo": modelo, "familia": familia, "semente_fiacao": semente, "nivel": nivel}


def tarefas_missoes(infos: list, familias: list, voos: list, n_nulos: int, n_voos_nulos: int, n_modelos: dict, n_unif: int) -> list:
    inf = {(x["conjunto"], x["familia"], x["semente"], x["nivel"]): x for x in infos}
    lote = CFG["lote_voos"]
    modelos = [_rot("D", "medida"), _rot("B", "nivel_B", nivel="B"), _rot("A", "nivel_A", nivel="A"), _rot("convencional")]
    sems = [x["semente"] for x in infos if x["conjunto"] == "flywire" and x["familia"] == FAMILIAS[0] and not x.get("mecanismo")][:n_nulos]
    T = []
    for cond, n in n_modelos.items():
        T += [(r, inf.get((r["conjunto"], r["familia"], r["semente_fiacao"], r["nivel"])), voos[:n][i:i + lote], cond) for r in modelos for i in range(0, n, lote)]
    for cond in CFG["G"]["missoes"]["condicoes"]:
        rs = [(_rot("nulo", f, s), n_voos_nulos) for f in familias for s in sems] + [(_rot("nulo", f), n_unif) for f in UNIFORMES]
        T += [(r, inf.get((r["conjunto"], r["familia"], r["semente_fiacao"], r["nivel"])), voos[:n][i:i + lote], cond) for r, n in rs for i in range(0, n, lote)]
    return T


def _x(df: pd.DataFrame, modelo: str, cond: str, familia: str = "") -> pd.DataFrame:
    x = df[(df["modelo"] == modelo) & (df["condicao"] == cond) & (df["familia"] == familia)] if modelo == "nulo" else df[(df["modelo"] == modelo) & (df["condicao"] == cond)]
    return x


def decidir_missoes(df: pd.DataFrame, familias: list) -> dict:
    out, met = {"F": {}, "relato": {}}, {"erro": ("erro_vetor", 1), "entrada": (f"entrou_{F0}", -1), "permanencia": (f"permaneceu_{F0}", -1)}
    for cond in CFG["G"]["missoes"]["condicoes"]:
        D = _x(df, "D", cond).set_index("semente").sort_index()
        for fam in [*familias, *UNIFORMES]:
            g = _x(df, "nulo", cond, fam)
            for m, (col, s) in met.items():
                piv = g.pivot_table(index="semente_fiacao", columns="semente", values=col, aggfunc="first").astype(float)
                d = D.loc[piv.columns, col].to_numpy(float)
                if len(piv) > 1:
                    y = ganho_cruzado(s * d, s * piv.to_numpy())
                    y["classe"] = classificar(y["ic95"], MARG[m])
                elif m == "erro":
                    r = ic_media(piv.to_numpy()[0] - d)
                    y = {"ganho": r["media"], "ic95": r["ic95"], "classe": classificar(r["ic95"], MARG[m])}
                else:
                    z = fe.ic_taxa(d.astype(bool), piv.to_numpy()[0].astype(bool))
                    y = {"ganho": z["media"], "ic95": z["ic95"], "classe": classificar(z["ic95"], MARG[m])}
                out["F"][f"{fam}|{cond}|{m}"] = {**y, "decide": m in CFG["G"]["missoes"]["decidem"], "fiacoes": len(piv), "voos": piv.shape[1]}
        for nome, a, b in (("D_menos_B", "D", "B"), ("D_menos_A", "D", "A"), ("A_menos_convencional", "A", "convencional"), ("D_menos_convencional", "D", "convencional"),
                           ("B_menos_A", "B", "A")):
            x, y = (_x(df, k, cond).set_index("semente").sort_index() for k in (a, b))
            r = {"erro": ic_media((x["erro_vetor"] - y["erro_vetor"]).to_numpy())}
            r |= {k: fe.ic_taxa(x[c].astype(bool), y[c].astype(bool)) for k, c in (("entrada", f"entrou_{F0}"), ("permanencia", f"permaneceu_{F0}"))}
            for k, v in r.items():                                     # classe com o sinal de "a melhor que b"
                ic = sorted((-1 if k == "erro" else 1) * np.array(v["ic95"]))
                v["classe_a_melhor"] = classificar(ic, MARG[k])
            out["relato"][f"{nome}|{cond}"] = r
    out["medias"] = df.groupby(["modelo", "familia", "condicao"])[["erro_vetor", f"entrou_{F0}", f"permaneceu_{F0}"]].mean().reset_index().to_dict("records")
    return out


def conferir_missoes(df: pd.DataFrame, info: pd.DataFrame) -> dict:
    fs = sorted(rr.FOLGAS)
    c = {k: df[k].astype(bool) for f in fs for k in (f"entrou_{f}", f"parou_{f}", f"permaneceu_{f}")}
    k = ["condicao", "primeira_semente"]
    s = info[info["calibrou"].astype(bool)]
    g = df.groupby(["modelo", "familia", "semente_fiacao", "condicao"])["semente"].agg(["size", "nunique"])
    return {"completa": bool((g["size"] == g["nunique"]).all()), "erro_finito": bool(np.isfinite(df["erro_vetor"]).all()),
            "permaneceu_implica_parou_implica_entrou": all(bool((c[f"permaneceu_{f}"] <= c[f"parou_{f}"]).all() and (c[f"parou_{f}"] <= c[f"entrou_{f}"]).all()) for f in fs),
            "sinais_identicos": bool((s.groupby(k)["sinais_sha256"].nunique() == 1).all())}


# ------------------------------------------------------------------------------------------------ estágios
def exigir_congelamento() -> None:
    if CFG["status"] != "congelado":
        raise PermissionError(f"status = {CFG['status']}: a execução final exige o congelamento do código")
    conferir_heranca()
    for arq, sha in CFG["congelado"].items():
        if _sha(RAIZ / arq) != sha:
            raise PermissionError(f"{arq} mudou depois do congelamento")
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(ARQ), *CFG["congelado"]], cwd=RAIZ).returncode:
        raise PermissionError("há mudança não commitada em arquivo congelado")


def _csv(df: pd.DataFrame, f: Path) -> None:
    df.to_csv(f, index=False, float_format="%.9g", compression={"method": "gzip", "mtime": 0})


def _gravar(pasta: Path, estagio: str, inicio: datetime, conf: dict, decisoes, **extra) -> dict:
    f = pasta / DECISAO[estagio]
    if f.exists():
        raise FileExistsError(f"{f.name} já existe: a avaliação não se repete")
    r = {"conferencias": conf, "decisoes": decisoes() if all(conf.values()) else None, **extra,
         "metadados": rr._meta(inicio) | {"config": CFG, "impressao": impressao()}, "sha256_saidas": {x.name: _sha(x) for x in sorted(pasta.glob("*.gz"))}}
    f.write_text(json.dumps(r, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    if not all(conf.values()):
        raise RuntimeError(f"conferência falhou, sem decisão: {[k for k, v in conf.items() if not v]}")
    return r


def regime(processos: int, pasta: Path, s: dict, n_nulos: dict, referencia: bool = True, ensaio_: bool = False) -> dict:
    if (pasta / DECISAO["regime"]).exists():
        raise FileExistsError("o regime já foi decidido")
    inicio = datetime.now(timezone.utc)
    T = tarefas_regime(s)
    r = em_lotes(_uma, T, processos, pasta / "regime")
    for t, x in zip(T, r):                                             # rótulos da tarefa que não são da fiação
        for y in x["linhas"]:
            y |= {k: t[k] for k in ("controle", "relato", "mecanismo") if k in t}
        x["info"] |= {k: t[k] for k in ("controle", "relato", "mecanismo") if k in t}
    d, infos = tabelas(r)
    est = {f"{i['conjunto']}|{i['familia']}|{i['semente']}|{le}": np.array(v) for i in infos for le, v in i.pop("estimativas", {}).items()}
    np.savez_compressed(pasta / "estimativas_grade.npz", **est)
    _csv(d, pasta / "regime.csv.gz")
    (pasta / "fiacoes.json.gz").write_bytes(gzip.compress(json.dumps(infos, default=float).encode(), mtime=0))
    ref = pd.read_csv(RAIZ / "resultados/interface_fiacao/final/regime.csv.gz") if referencia else None
    conf = conferir_regime(d, infos, n_nulos, publicadas(), ref)
    if ensaio_:                                                        # o ensaio usa sementes já publicadas de propósito: a conferência precisa acusá-las
        conf["ensaio_acusou_fiacoes_publicadas"] = not conf.pop("nenhuma_fiacao_publicada")
    return _gravar(pasta, "regime", inicio, conf, lambda: decidir_regime(d))


def missoes(processos: int, pasta: Path, voos: list, n_nulos: int, n_voos_nulos: int, n_modelos: dict, n_unif: int) -> dict:
    f = pasta / DECISAO["regime"]
    if not f.exists():
        raise RuntimeError("o regime ainda não tem decisão")
    reg = json.loads(f.read_text(encoding="utf-8"))
    if reg["decisoes"] is None:
        raise RuntimeError("o regime foi reprovado nas conferências")
    if (pasta / DECISAO["missoes"]).exists():
        raise FileExistsError("as missões já foram decididas")
    inicio = datetime.now(timezone.utc)
    fam = [k for k, v in reg["decisoes"]["G"]["erro_cruzeiro"]["decisao"].items() if v == "superior"]
    infos = [i for i in json.loads(gzip.decompress((pasta / "fiacoes.json.gz").read_bytes())) if i["conjunto"] == "flywire"]
    r = em_lotes(_missao, tarefas_missoes(infos, fam, voos, n_nulos, n_voos_nulos, n_modelos, n_unif), processos, pasta / "missoes")
    df = pd.concat([pd.DataFrame(x["voos"]) for x in r], ignore_index=True)
    info = pd.DataFrame([x["info"] for x in r])
    _csv(df, pasta / "missoes.csv.gz")
    info.to_csv(pasta / "lotes_missoes.csv", index=False)
    return _gravar(pasta, "missoes", inicio, conferir_missoes(df, info), lambda: decidir_missoes(df, fam), familias=fam)


def final(estagio: str, processos: int, pasta: Path = SAIDA) -> dict:
    exigir_congelamento()
    if estagio == "regime":
        return regime(processos, pasta, sementes_finais(), {"flywire": CFG["G"]["realizacoes"], "hemibrain": CFG["L"]["realizacoes"], "malecns": CFG["L"]["realizacoes"]})
    m = CFG["G"]["missoes"]
    return missoes(processos, pasta, sementes("voos"), m["nulos"]["realizacoes"], m["nulos"]["voos"], m["voos_modelos"], m["uniformes_voos"])


ERRATA_P2 = ("src/camada2/generalizacao_soma.py", "scripts/generalizacao_soma_conferencia.py", "tests/test_generalizacao_soma.py")


def _classes(x, caminho=()):
    """Todas as classes e decisões de um bloco de decisões, por caminho."""
    if isinstance(x, dict):
        return {k: v for c, y in x.items() for k, v in _classes(y, (*caminho, c)).items()}
    return {caminho: x} if isinstance(x, str) else {}


def errata_p2(pasta: Path = SAIDA) -> dict:
    """Errata do sinal de P2 (docs/generalizacao_soma_errata.md). Não simula nada: relê regime.csv.gz, confere que ele é a saída gravada, que só
    os três arquivos corrigidos mudaram desde o congelamento e que as demais decisões se repetem, e grava P2 com o sinal pré-registrado.
    A decisão original fica byte a byte em decisao_regime_pre_errata.json."""
    inicio, f, orig = datetime.now(timezone.utc), pasta / DECISAO["regime"], pasta / "decisao_regime_pre_errata.json"
    bruto = f.read_bytes()
    dec = json.loads(bruto)
    if "errata_p2" in dec or orig.exists():
        raise FileExistsError("a errata de P2 já foi aplicada")
    if _sha(pasta / "regime.csv.gz") != dec["sha256_saidas"]["regime.csv.gz"]:
        raise RuntimeError("regime.csv.gz não é a saída gravada")
    if _sha(ARQ) != dec["metadados"]["impressao"]["config"]:
        raise RuntimeError("a configuração mudou depois do regime")
    mudou = sorted(a for a, h in CFG["congelado"].items() if _sha(RAIZ / a) != h)
    if mudou != sorted(ERRATA_P2):
        raise RuntimeError(f"arquivos congelados alterados além da errata: {mudou}")
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(ARQ), *CFG["congelado"]], cwd=RAIZ).returncode:
        raise PermissionError("commite a correção antes de aplicar a errata (o commit fica registrado)")
    d = pd.read_csv(pasta / "regime.csv.gz", low_memory=False)
    novo = decidir_regime(d)
    antes = json.loads(bruto)["decisoes"]                              # cópia independente: dec é alterado abaixo (até 11c8cdb era um alias)
    ca, cn = _classes({k: v for k, v in antes.items() if k != "P"} | {"P1": antes["P"]["P1"]}), _classes({k: v for k, v in novo.items() if k != "P"} | {"P1": novo["P"]["P1"]})
    if ca != cn:
        raise RuntimeError(f"decisões fora de P2 não se repetem: {[k for k in ca if ca[k] != cn.get(k)]}")
    dif = _p2_espelhado(antes["P"]["P2"], novo["P"]["P2"])             # com o CSV (9 algarismos), o novo P2 é o antigo com o sinal trocado
    if dif > 1e-6:
        raise RuntimeError(f"P2 recalculado não é o antigo com o sinal trocado (diferença {dif})")
    orig.write_bytes(bruto)
    dec["decisoes"]["P"]["P2"] = novo["P"]["P2"]
    dec["errata_p2"] = {
        "metadados": rr._meta(inicio),
        "motivo": "p2() calculava D − mediana(D perturbado); o pré-registro (P.P2_estabilidade) fixa mediana(D perturbado) − D. Positivo favorece o D original.",
        "afeta": "só decisoes.P.P2 (estimativas, IC95, classes e conjunção). Nenhuma simulação, semente ou fiação foi refeita.",
        "missoes_dependem_de_P2": False, "motivo_missoes": "as missões usam só decisoes.G.erro_cruzeiro (familias superiores)",
        "decisao_antes_das_missoes": {"arquivo": orig.name, "sha256": _sha(orig)},
        "P2_antes": antes["P"]["P2"], "entrada": {"regime.csv.gz": _sha(pasta / "regime.csv.gz")},
        "codigo": {a: {"congelado": CFG["congelado"][a], "corrigido": _sha(RAIZ / a)} for a in ERRATA_P2},
        "conferencias": {"saida_gravada": True, "config_igual": True, "so_arquivos_da_errata_mudaram": True, "demais_decisoes_iguais": True,
                         "P2_igual_ao_antigo_com_sinal_trocado": True, "maior_diferenca": dif}}
    if dec["errata_p2"]["P2_antes"] != json.loads(bruto)["decisoes"]["P"]["P2"] or dec["errata_p2"]["P2_antes"] == dec["decisoes"]["P"]["P2"]:
        raise RuntimeError("o registro da errata não guarda o P2 original")
    f.write_text(json.dumps(dec, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    return dec["errata_p2"]


def _p2_espelhado(antes: dict, depois: dict) -> float:
    """Maior diferença entre o P2 corrigido e o original com o sinal trocado."""
    dif = 0.0
    for m, x in depois.items():
        for cj, y in x["por_conjunto"].items():
            z = antes[m]["por_conjunto"][cj]
            dif = max(dif, abs(y["ganho"] + z["ganho"]), abs(y["ic95"][0] + z["ic95"][1]), abs(y["ic95"][1] + z["ic95"][0]), abs(y["D"] - z["D"]))
    return dif


def corrigir_registro_errata_p2(pasta: Path = SAIDA) -> dict:
    """Até 11c8cdb, errata_p2.P2_antes apontava para o dicionário já substituído e gravou o P2 novo. Repõe o P2 original lido de
    decisao_regime_pre_errata.json, sem tocar em decisoes nem no arquivo original, e registra a correção. Não recalcula nada."""
    inicio, f, orig = datetime.now(timezone.utc), pasta / DECISAO["regime"], pasta / "decisao_regime_pre_errata.json"
    dec = json.loads(f.read_text(encoding="utf-8"))
    e = dec.get("errata_p2")
    if e is None:
        raise RuntimeError("a errata de P2 ainda não foi aplicada")
    if "correcao_registro" in e:
        raise FileExistsError("o registro da errata já foi corrigido")
    if _sha(orig) != e["decisao_antes_das_missoes"]["sha256"]:
        raise RuntimeError("decisao_regime_pre_errata.json não é o original registrado")
    o = json.loads(orig.read_bytes())
    if {k: v for k, v in o["decisoes"].items() if k != "P"} != {k: v for k, v in dec["decisoes"].items() if k != "P"} or o["decisoes"]["P"]["P1"] != dec["decisoes"]["P"]["P1"]:
        raise RuntimeError("as decisões fora de P2 diferem do original")
    if {k: v for k, v in o.items() if k != "decisoes"} != {k: v for k, v in dec.items() if k not in ("decisoes", "errata_p2")}:
        raise RuntimeError("conferências, metadados ou saídas diferem do original")
    dif = _p2_espelhado(o["decisoes"]["P"]["P2"], dec["decisoes"]["P"]["P2"])
    if dif > 1e-6:
        raise RuntimeError(f"o P2 atual não é o original com o sinal trocado (diferença {dif})")
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", *ERRATA_P2], cwd=RAIZ).returncode:
        raise PermissionError("commite a correção antes de corrigir o registro (o commit fica registrado)")
    errado = e["P2_antes"]
    e["P2_antes"] = o["decisoes"]["P"]["P2"]
    e["correcao_registro"] = {
        "metadados": rr._meta(inicio),
        "motivo": "até 11c8cdb, errata_p2() guardava em P2_antes uma referência ao dicionário substituído em seguida; P2_antes saiu igual ao P2 novo. "
                  "Agora é o P2 de decisao_regime_pre_errata.json. decisoes, o original e as demais chaves da errata não mudaram.",
        "P2_antes_gravado_igual_ao_P2_novo": errado == dec["decisoes"]["P"]["P2"], "sha256_P2_antes_gravado": hashlib.sha256(json.dumps(errado, sort_keys=True).encode()).hexdigest(),
        "codigo": {a: _sha(RAIZ / a) for a in ERRATA_P2}, "nota_codigo": "errata_p2.codigo continua com os hashes do código que calculou o P2 corrigido (aed35fc)",
        "conferencias": {"original_e_o_registrado": True, "demais_decisoes_iguais_ao_original": True, "P2_atual_espelha_o_original": True, "maior_diferenca": dif}}
    if e["P2_antes"] != o["decisoes"]["P"]["P2"] or e["P2_antes"] == dec["decisoes"]["P"]["P2"]:
        raise RuntimeError("P2_antes continua errado")
    f.write_text(json.dumps(dec, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    return e["correcao_registro"]


def ensaio(processos: int, pasta: Path) -> dict:
    """Todo o caminho com sementes já vistas e tamanhos mínimos. Confere código e conferências; os números não decidem nada e não são impressos."""
    if SAIDA.resolve() in pasta.resolve().parents or pasta.resolve() == SAIDA.resolve():
        raise ValueError("o ensaio precisa de uma pasta fora dos resultados")
    v = sementes("ensaio_nulos")
    s = {k: v[:2] for k in sementes_finais()}
    global CFG
    orig = CFG
    try:
        CFG = {**orig, "G": {**orig["G"], "realizacoes": 2}, "L": {**orig["L"], "realizacoes": 2},
               "P": {"principal": {**orig["P"]["principal"], "realizacoes": 2}, "relato": [{**r, "realizacoes": 1} for r in orig["P"]["relato"]], **{k: orig["P"][k] for k in orig["P"] if k not in ("principal", "relato")}},
               "M": {**orig["M"], "M2_necessidade": {**orig["M"]["M2_necessidade"], "embaralhar": 1}, "M3_suficiencia": {**orig["M"]["M3_suficiencia"], "realizacoes": 1}}}
        a = regime(processos, pasta, s, {"flywire": 2, "hemibrain": 2, "malecns": 2}, ensaio_=True)
        dec = json.loads((pasta / DECISAO["regime"]).read_text(encoding="utf-8"))
        dec["decisoes"]["G"]["erro_cruzeiro"]["decisao"] = {f: "superior" for f in FAMILIAS}          # força o caminho das missões dos nulos
        (pasta / DECISAO["regime"]).write_text(json.dumps(dec), encoding="utf-8")
        b = missoes(processos, pasta, sementes("ensaio_voos"), 1, 2, {"C0": 2, "C1": 2, "C4": 2}, 2)
    finally:
        CFG = orig
    return {"regime": a["conferencias"], "missoes": b["conferencias"]}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["ensaio", "final", "errata_p2", "corrigir_registro_errata_p2"])
    ap.add_argument("--estagio", choices=list(DECISAO), default="regime")
    ap.add_argument("--processos", type=int, default=CFG["processos"])
    ap.add_argument("--pasta", type=Path, help="só para o ensaio")
    a_ = ap.parse_args()
    if a_.acao == "corrigir_registro_errata_p2":
        print(json.dumps(corrigir_registro_errata_p2(), indent=1, ensure_ascii=False))
    elif a_.acao == "errata_p2":
        print(json.dumps({k: v for k, v in errata_p2().items() if k != "P2_antes"}, indent=1, ensure_ascii=False))
    elif a_.acao == "final":
        print(json.dumps(final(a_.estagio, a_.processos)["conferencias"], indent=1))
    else:
        if a_.pasta is None:
            sys.exit("o ensaio precisa de --pasta")
        print(json.dumps(ensaio(a_.processos, a_.pasta), indent=1))
