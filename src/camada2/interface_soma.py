"""Interface da soma vetorial em A, B e D (config/interface_soma.yaml; docs/interface_soma_desenho.md). Etapa 1: diagnóstico estacionário.

Reaproveita os circuitos (h2_substrato), a rede e o ponto de operação (retorno_reto) e os sinais filtrados (filtragem_equivalente), sem alterá-los.

  python src/camada2/interface_soma.py etapa1 --processos 4
"""
import argparse
import copy
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse

sys.path.insert(0, str(Path(__file__).parent))
import circuito as cc  # noqa: E402
import erro_distancia_diagnostico as e  # noqa: E402
import etapa3_deslocamento as e3d  # noqa: E402
import etapa3_entradas as e3  # noqa: E402
import filtragem_equivalente as fe  # noqa: E402
import h2_substrato as h  # noqa: E402
import retorno_reto as rr  # noqa: E402
from modelo_taxa import CONFIG as SIM  # noqa: E402

RAIZ = Path(__file__).resolve().parents[2]
ARQ = RAIZ / "config" / "interface_soma.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA = RAIZ / CFG["saida"]
MISSAO, GRAU = rr.MISSAO, np.pi / 180.0
VP, CRUZEIRO = MISSAO["velocidade_plena_m_s"], MISSAO["velocidade_cruzeiro_m_s"]
E1 = CFG["etapa1"]


def conferir_heranca() -> None:
    for arq, sha in CFG["herda"].items():
        if hashlib.sha256((RAIZ / arq).read_bytes()).hexdigest() != sha:
            raise RuntimeError(f"{arq} mudou: o protocolo congelado não pode ser alterado")


# ------------------------------------------------------------------------------------------------ rede com alvo da tônica
class Rede(rr.Rede):
    """rr.Rede com a tônica em `alvo` (todos = regra anterior; pfn = só PFN) e solução estacionária por ponto fixo."""

    def __init__(self, circ, p: dict, cfg: dict, alvo: str = "todos"):
        super().__init__(circ, p, cfg)
        if alvo not in ("todos", "pfn"):
            raise ValueError(alvo)
        if alvo == "pfn":
            self.ton = np.where(np.isin(np.arange(circ.n), self.pfn)[:, None], self.ton, 0.0)

    def fixo(self, H, vf, vd, r0=None) -> dict:
        """Regime para entradas constantes [lote] (graus; rapidez normalizada). r0 = taxas iniciais (o regime de D pode depender delas)."""
        c = E1["ponto_fixo"]
        xd, xg = (x[0] for x in self.projetar(H[None], vf[None], vd[None]))
        r = np.zeros((self.c.n, len(H))) if r0 is None else r0.copy()
        for k in range(c["iteracoes"]):
            i = self.W @ r + xd + self.ton
            g = (self.Wg @ r if self.tem_wg else 0.0) + xg
            i[self.i2c] = np.maximum(i[self.i2c], 0.0) * np.maximum(0.0, 1.0 + self.p["g_no"] * g)
            novo = np.clip(i / SIM["vazamento_por_s"], 0.0, SIM["taxa_max"])
            dif = np.abs(novo - r).max()
            r = r + c["amortecimento"] * (novo - r)
            if dif < c["tolerancia"]:
                break
        co = self.L @ r[self.idx]
        return {"r": r, "z": co[1] + 1j * co[2], "media": co[0], "residuo": float(dif), "iteracoes": k + 1}

    def cortes(self, H) -> dict:
        """Fração de PFN com a entrada de direção abaixo de zero (cortada), por rumo, em repouso."""
        xd = self.projetar(H[None], 0 * H[None], 0 * H[None])[0][0]
        return float(((xd + self.ton)[self.pfn] < -1e-12).mean())


def ponto_operacao(circ, p: dict, cfg: dict, fracao: float, alvo: str = "todos") -> dict:
    """A regra de rr.ponto_operacao (canal linear, taxas máximas em `folga`, fração da tônica que evita o corte; não olha erro), com escolha do
    alvo da tônica e resolvida no regime em vez de simulações de 3 s. Com alvo = todos difere da original só pela tolerância dela (2%)."""
    c, t = rr.CFG["interface"], E1["ponto_operacao"]
    q = dict(p, base_vel=1.0, ganho_vel=1.0, g_no=1.0 / float(np.abs(circ.entradas["VEL"].base.data).mean()), entrada_tonica=0.0)
    H, th, v = grade(c["passo_rumo_graus"], c["theta_graus"], [1.0])
    x, rede = entradas_corpo(H, th, v), Rede(circ, q, cfg)
    q["entrada_tonica"] = fracao * max(0.0, -float(rede.projetar(*(y[None] for y in x))[0][0][rede.pfn].min()))
    for k in ("g_bussola", "entrada_tonica", "g_exc"):
        q[k] *= c["escala_sonda"]

    def maximos():
        a = Rede(circ, q, cfg, alvo)
        r = a.fixo(*x)["r"]
        return r[a.pfn].max(), r[a.idx].max()
    mp, mh = maximos()
    for _ in range(t["iteracoes"]):
        f = c["folga"] / max(mp, 1e-12)
        q["g_bussola"], q["entrada_tonica"] = q["g_bussola"] * f, q["entrada_tonica"] * f
        rep = q["entrada_tonica"] / SIM["vazamento_por_s"] if alvo == "todos" else 0.0
        mp, mh = maximos()
        q["g_exc"] *= (c["folga"] - rep) / max(mh - rep, 1e-12)
        mp, mh = maximos()
        if max(abs(mp - c["folga"]), abs(mh - c["folga"])) <= t["tolerancia"]:
            break
    q["_convergiu"] = float(max(abs(mp - c["folga"]), abs(mh - c["folga"])) <= t["tolerancia"])
    return q


# ------------------------------------------------------------------------------------------------ trocas entre o ideal e o medido
def _indices(circ) -> tuple:
    t = circ.neuronios["tipo"].to_numpy()
    return np.flatnonzero(np.isin(t, ["PFNd", "PFNv"])), np.flatnonzero(t == "hDeltaB")


def _novo(circ, base=None, base_ganho=None):
    c = copy.copy(circ)
    c.neuronios, c.entradas, c.compartimentos = circ.neuronios.copy(), dict(circ.entradas), dict(circ.compartimentos)
    c._delta7_derivado = circ._delta7_derivado                     # já calculado em circuitos()
    if base is not None:
        c.base = sparse.csr_matrix(base)
    if base_ganho is not None:
        c.compartimentos["base_ganho"] = sparse.csr_matrix(base_ganho)
    return c


def entrada_ideal(circ, circ_a, cfg):
    """Cada PFN recebe o perfil de direção de A na sua fase: um EPG e um Δ7 virtuais por PFN; o Δ7 é derivado das 8 colunas de A."""
    ip, _ = _indices(circ)
    fase, n, m = circ.neuronios["fase"].to_numpy()[ip], circ.n, len(ip)
    f8 = circ_a.entradas["EPG"].neuronios["fase"].to_numpy()
    c = _novo(circ)
    for nome, sinal in (("EPG", 1.0), ("Delta7", -1.0)):
        tot = sinal * float(abs(circ_a.entradas[nome].base).sum() / len(_indices(circ_a)[0]))
        fs = np.concatenate([fase, f8]) if nome == "EPG" else fase
        c.entradas[nome] = cc.CamadaEntrada(pd.DataFrame({"tipo": nome, "fase": fs, "root_id": np.arange(len(fs))}),
                                            sparse.csr_matrix((np.full(m, tot), (ip, np.arange(m))), shape=(n, len(fs))), np.array(["rapida"] * len(fs)))
    w = np.zeros((m, m + 8))
    w[:, m:] = (1 + np.cos((fase[:, None] + 180.0 - f8[None]) * GRAU)) / 2
    c._delta7_derivado = (sparse.csr_matrix(w), e3._delta7_derivado(circ_a, cfg)[1])
    return c


def _regular(fase: np.ndarray) -> np.ndarray:
    """Mesma ordem, fases igualmente espaçadas, com o deslocamento comum que menos as afasta das medidas."""
    o, n = np.argsort(fase % 360), len(fase)
    alvo = np.arange(n) * 360.0 / n
    d = np.angle(np.exp(1j * ((fase % 360)[o] - alvo) * GRAU).mean()) / GRAU
    out = np.empty(n)
    out[o] = alvo + d
    return out


def trocar(circ, trocas: tuple, circ_a, circ_b, cfg):
    """Aplica trocas pelo ideal: entrada, fases_hdb, fases_pfn, pesos, equilibrio, sem_rec_hdb, sem_rec_pfn, sem_hdb_pfn, totais_hdb."""
    ip, ih = _indices(circ)
    c = _novo(circ, circ.base.toarray(), circ.compartimentos["base_ganho"].toarray())
    B, G = c.base.toarray(), c.compartimentos["base_ganho"].toarray()
    n = c.neuronios
    if "fases_hdb" in trocas:
        n.loc[n.index[ih], "fase"] = _regular(n["fase"].to_numpy()[ih])
    if "fases_pfn" in trocas:
        for _, g in n.iloc[ip].groupby(["tipo", "side"]):
            n.loc[g.index, "fase"] = _regular(g["fase"].to_numpy())
    if "pesos" in trocas:
        B[np.ix_(ih, ip)] = circ_b.base.toarray()[np.ix_(ih, ip)]
    if "equilibrio" in trocas:                                    # mesmo total de PFNd e PFNv, mantendo o padrão medido
        t = n["tipo"].to_numpy()[ip]
        tot = {k: B[np.ix_(ih, ip[t == k])].sum() for k in ("PFNd", "PFNv")}
        for k, x in tot.items():
            B[np.ix_(ih, ip[t == k])] *= sum(tot.values()) / 2 / x
    if "sem_rec_hdb" in trocas:
        B[np.ix_(ih, ih)] = 0
    if "sem_rec_pfn" in trocas:
        B[np.ix_(ip, ip)] = 0
        G[np.ix_(ip, ip)] = 0
    if "sem_hdb_pfn" in trocas:
        B[np.ix_(ip, ih)] = 0
        G[np.ix_(ip, ih)] = 0
    if "totais_hdb" in trocas:                                    # mesmo total de entrada PFN em todos os hΔB
        x = B[np.ix_(ih, ip)]
        B[np.ix_(ih, ip)] = x * (x.sum() / len(ih) / x.sum(axis=1))[:, None]
    c.base, c.compartimentos["base_ganho"] = sparse.csr_matrix(B), sparse.csr_matrix(G)
    if {"fases_hdb", "fases_pfn"} & set(trocas):                  # pesos ideais recalculados nas novas fases
        c = e3d.fasores_ideais(c, cfg)
    return entrada_ideal(c, circ_a, cfg) if {"entrada", "fases_pfn"} & set(trocas) else c


def peso_efetivo(circ) -> dict:
    """Por tipo de PFN: peso total por hΔB e módulo da soma vetorial (contatos em fases opostas se cancelam), somados nos dois lados."""
    ip, ih = _indices(circ)
    n, W = circ.neuronios, circ.base.toarray()[np.ix_(ih, ip)]
    fp, fh, t, s = n["fase"].to_numpy()[ip], n["fase"].to_numpy()[ih], n["tipo"].to_numpy()[ip], n["side"].astype(str).to_numpy()[ip]
    out = {}
    for k in ("PFNd", "PFNv"):
        vet = sum(abs((W * np.exp(1j * (fh[:, None] - fp[None]) * GRAU))[:, (t == k) & (s == l)].sum()) for l in ("left", "right"))
        out[k] = {"total": float(W[:, t == k].sum() / len(ih)), "vetorial": float(vet / len(ih))}
    return out


@lru_cache(maxsize=None)
def circuitos(conjunto: str) -> tuple:
    cfg = h.config_conjunto(conjunto)
    d_ = e3.carregar(cfg=cfg)
    e3._delta7_derivado(d_, cfg)
    b = h.d.controle_dinamico(d_, cfg)
    e3._delta7_derivado(b, cfg)
    return cfg, {"A": h.nivel_A(b, cfg), "B": b, "D": d_}


# ------------------------------------------------------------------------------------------------ medidas no regime
def grade(passo: float, thetas: list, rapidez: list) -> tuple:
    """(H, θ, rapidez) achatados, com H variando mais rápido."""
    v, th, H = (x.ravel() for x in np.meshgrid(rapidez, thetas, np.arange(0.0, 360.0, passo), indexing="ij"))
    return H, th, v


def entradas_corpo(H, th, v):
    return H, v * np.cos(th * GRAU), v * np.sin(th * GRAU)


def verdade(H, th, v, sg: float) -> np.ndarray:
    return v * VP * np.exp(1j * (H + sg * th) * GRAU)


def decompor(z: np.ndarray, alvo: np.ndarray, g: float) -> dict:
    """z e alvo = |v|·exp(i(H + const)) numa volta de rumos: erro em m/100 m, separado por harmônico do rumo (as parcelas somam o erro²)."""
    y = g * z / np.abs(alvo)
    c = np.fft.fft(y * np.conj(alvo[0]) / np.abs(alvo[0])) / len(y)                 # c[k]: componente exp(i k H) relativa ao alvo (k = 1)
    dir_ = np.angle(y * np.conj(alvo)) / GRAU
    er = np.abs(y - alvo / np.abs(alvo)) * 100
    P = {"ganho": abs(c[1] - 1) ** 2, "fixo": abs(c[0]) ** 2, "espelho": abs(c[-1]) ** 2}
    tot = float(np.mean(er ** 2)) / 1e4
    return {"erro": float(er.mean()), "erro_rms": float(np.sqrt(np.mean(er ** 2))), "erro_max": float(er.max()), "dentro_5": float((er <= 5).mean()),
            "direcao_media_abs": float(np.abs(dir_).mean()), "direcao_max": float(np.abs(dir_).max()), "direcao_vies": float(np.angle(c[1]) / GRAU),
            "magnitude_media": float(np.abs(y).mean()), "magnitude_cv": float(np.abs(y).std() / np.abs(y).mean()),
            **{f"rms_{k}": float(100 * np.sqrt(x)) for k, x in P.items()}, "rms_harmonicos": float(100 * np.sqrt(max(0.0, tot - sum(P.values()))))}


def ganho(rede: Rede, passo: float) -> float:
    """Um ganho real, regra anterior (menor erro quadrático do vetor em voo frontal de cruzeiro), com os rumos numa grade regular."""
    H = np.arange(0.0, 360.0, passo)
    z = rede.fixo(*entradas_corpo(H, 0 * H, np.full_like(H, CRUZEIRO / VP)))["z"]
    return rr.ganho_retorno(z, H, CRUZEIRO)


def caracterizar(circ, p: dict, cfg: dict, fracao: float, alvo: str, completa: bool = True, passo: float | None = None) -> tuple:
    """(tabela por θ e rapidez, repouso e resumo) de um circuito numa interface."""
    passo = passo or E1["passo_rumo_graus"]
    q = ponto_operacao(circ, p, cfg, fracao, alvo)
    rede, sg = Rede(circ, q, cfg, alvo), cfg["sigma_lateral"]
    g = ganho(rede, passo)
    cr = CRUZEIRO / VP
    H, th, v = grade(passo, E1["theta_graus"], [x for x in E1["rapidez_rel"] if x > 0] if completa else [cr])
    s = rede.fixo(*entradas_corpo(H, th, v))
    alvo_v, n, linhas = verdade(H, th, v, sg), int(round(360 / passo)), []
    for i in range(0, len(H), n):
        j = slice(i, i + n)
        linhas.append({"theta": th[i], "rapidez": v[i], **decompor(s["z"][j], alvo_v[j], g)})
    H0 = np.arange(0.0, 360.0, passo)
    zero = 0 * H0
    a = rede.fixo(H0, zero, zero)
    k = np.flatnonzero((th == 0) & np.isclose(v, cr))
    b = rede.fixo(H0, zero, zero, s["r"][:, k])                   # parte do cruzeiro: detecta memória no regime
    rep = {"repouso_m_s": float(np.abs(g * a["z"]).mean()), "repouso_max_m_s": float(np.abs(g * a["z"]).max()), "repouso_vetor_medio_m_s": float(abs((g * a["z"]).mean())),
           "repouso_apos_cruzeiro_m_s": float(np.abs(g * b["z"]).mean())}
    info = {"ganho": g, "convergiu": q["_convergiu"], "residuo": max(s["residuo"], a["residuo"], b["residuo"]), "fracao_pfn_cortada": rede.cortes(H0),
            "saturados": float((s["r"] >= 0.99 * SIM["taxa_max"]).mean()), "max_taxa": float(s["r"].max()), **rep,
            **{f"q_{k}": float(q[k]) for k in ("g_exc", "g_bussola", "entrada_tonica", "g_no")}}
    return pd.DataFrame(linhas), info, q


# ------------------------------------------------------------------------------------------------ dinâmica
def atraso_medio_s() -> float:
    """Atraso médio da cadeia velocidade -> hΔB: duas membranas (1/α) e dois filtros sinápticos (1/a + 1/b)."""
    k = SIM["cinetica"]["rapida"]
    return 2 / SIM["vazamento_por_s"] + 2 * (1 / k["a_por_s"] + 1 / k["b_por_s"])


def convencional_filtrada(psi, vf, vd, passo_s: float, sg: float, dt: float | None = None) -> np.ndarray:
    """A conta da convencional, v·exp(iψ), com os mesmos filtros do circuito: sinapse no rumo e em cada projeção, produto, membrana dos PFN,
    sinapse e membrana dos hΔB. Devolve a média de 1 s [m/s]. É o limite de A sem corte, sem saturação e com colunas suficientes."""
    dt = dt or SIM["dt_s"]
    k, alfa, n = SIM["cinetica"]["rapida"], SIM["vazamento_por_s"], int(round(passo_s / dt))
    a, b = k["a_por_s"], k["b_por_s"]
    eixos = np.array([45.0, -45.0]) * GRAU
    u = np.exp(1j * psi * GRAU)
    pr_ = np.stack([vf * np.cos(x) + vd * np.sin(x) for x in eixos], axis=1)           # [T, 2 eixos, voos]
    su, vu, sp, vp = u[0].copy(), 0 * u[0], pr_[0].copy(), 0 * pr_[0]
    rot = np.exp(1j * sg * eixos)[:, None]
    r = np.zeros((2, u.shape[1]), complex)
    sr, vr, out, ac, z = 0 * r, 0 * r, 0 * r[0], 0 * r[0], []
    for i in range(len(u)):
        for _ in range(n):
            ac += out
            r_, o_ = r + dt * alfa * (su[None] * sp - r), out + dt * alfa * ((sr * rot).sum(0) - out)
            su, vu = su + dt * vu, vu + dt * (a * b * (u[i] - su) - (a + b) * vu)
            sp, vp = sp + dt * vp, vp + dt * (a * b * (pr_[i] - sp) - (a + b) * vp)
            sr, vr = sr + dt * vr, vr + dt * (a * b * (r - sr) - (a + b) * vr)
            r, out = r_, o_
        if (i + 1) % int(round(1 / passo_s)) == 0:
            z.append(ac / (n * int(round(1 / passo_s))))
            ac = 0 * ac
    return np.array(z)


# ------------------------------------------------------------------------------------------------ etapa 1
def _interfaces() -> list:
    return [(f, a) for a in E1["alvos_tonica"] for f in E1["fracoes_tonica"] if not (f == 0 and a == "pfn")]       # sem tônica os alvos coincidem


TROCAS = {"B": [(), ("entrada",), ("fases_pfn",), ("fases_hdb",), ("sem_rec_hdb",), ("fases_pfn", "fases_hdb"), ("fases_pfn", "fases_hdb", "sem_rec_hdb"),
                ("fases_pfn", "fases_hdb", "sem_rec_hdb", "totais_hdb"), ("totais_hdb",)],
          "D": [(), ("entrada",), ("pesos",), ("equilibrio",), ("sem_rec_pfn",), ("sem_hdb_pfn",), ("sem_rec_hdb",), ("equilibrio", "sem_rec_pfn"),
                ("pesos", "sem_rec_pfn", "sem_hdb_pfn")]}


def _mapa(t):
    cj, nv, fr, al = t
    cfg, C = circuitos(cj)
    df, info, q = caracterizar(C[nv], h.parametros_nivel(cj, nv, cfg), cfg, fr, al)
    rot = {"conjunto": cj, "nivel": nv, "fracao": fr, "alvo": al}
    # conferência: ponto fixo × simulação de 12 s, numa subamostra
    H, th, v = grade(45.0, E1["theta_graus"][::3], [0.4, 0.8])
    x, rede = entradas_corpo(H, th, v), Rede(C[nv], q, cfg, al)
    zf, zs = rede.fixo(*x)["z"], rede.correr(*(np.tile(y, (12, 1)) for y in x), 1.0, 1.0)["z"][-1]
    info["conferencia_simulacao"] = float((np.abs(zf - zs) / np.abs(zf).max()).max())
    return df.assign(**rot), {**rot, **info}


def _troca(t):
    cj, nv, trocas, fr, al = t
    cfg, C = circuitos(cj)
    df, info, _ = caracterizar(trocar(C[nv], trocas, C["A"], C["B"], cfg), h.parametros_nivel(cj, nv, cfg), cfg, fr, al, completa=False, passo=10.0)
    rot = {"conjunto": cj, "nivel": nv, "troca": "+".join(trocas) or "nenhuma", "fracao": fr, "alvo": al}
    return df.assign(**rot), {**rot, **info}


def _colunas(t):
    cj, n, fr = t
    cfg, C = circuitos(cj)
    df, info, _ = caracterizar(h.nivel_A(C["B"], cfg, n), h.parametros_nivel(cj, "A", cfg), cfg, fr, "todos", completa=False, passo=2.5)
    rot = {"conjunto": cj, "colunas": n, "fracao": fr}
    return df[df["theta"] == 0].assign(**rot), {**rot, **info}


def _histerese(t):
    """Cruzeiro e parada numa só simulação: leitura e deslocamento acumulado com velocidade real zero."""
    cj, nv, fr, al = t
    cfg, C = circuitos(cj)
    q = ponto_operacao(C[nv], h.parametros_nivel(cj, nv, cfg), cfg, fr, al)
    rede, c = Rede(C[nv], q, cfg, al), E1["histerese"]
    g, H = ganho(rede, E1["passo_rumo_graus"]), np.arange(0.0, 360.0, 15.0)
    T = c["cruzeiro_s"] + c["parado_s"]
    vf = np.where(np.arange(T)[:, None] < c["cruzeiro_s"], CRUZEIRO / VP, 0.0) * np.ones(len(H))
    z = g * rede.correr(np.tile(H, (T, 1)), vf, 0 * vf, 1.0, 1.0)["z"] * np.exp(-1j * H * GRAU)
    dep = z[c["cruzeiro_s"]:]
    ac = np.abs(np.cumsum(dep, axis=0))
    return [{"conjunto": cj, "nivel": nv, "fracao": fr, "alvo": al, "t_parado_s": i + 1, "leitura_m_s": float(np.abs(dep[i]).mean()), "leitura_max_m_s": float(np.abs(dep[i]).max()),
             "acumulado_m": float(ac[i].mean()), "acumulado_max_m": float(ac[i].max())} for i in range(len(dep))]


def _equivalencia(t):
    """A sem corte × convencional com os mesmos atrasos, nos sinais do filtro robusto (sementes de calibração), voo e parada."""
    cj, cond = t
    cfg, C = circuitos(cj)
    ids = list(range(CFG["sementes"]["calibracao"]["inicio"], CFG["sementes"]["calibracao"]["inicio"] + 20))
    out = []
    for fr in (0.5, 1.0):
        q = ponto_operacao(C["A"], h.parametros_nivel(cj, "A", cfg), cfg, fr)
        rede, sg = Rede(C["A"], q, cfg), cfg["sigma_lateral"]
        g = ganho(rede, E1["passo_rumo_graus"])
        a, b = rr.gravar_voos(ids, cond, 60.0), rr.gravar_voos([i + 100000 for i in ids], cond, 20.0, 0.0)
        voo = {**a, **{k: np.concatenate([a[k], b[k]]) for k in ("giro", "vf", "vd", "ok", "ref", "comando")}}
        s = fe.filtrar(voo, CFG["filtro"], fe.CFG["calibracao"]["processo"])
        za = g * rede.correr(s["psi"], s["vf"] / VP, s["vd"] / VP, voo["dt"], 1.0)["z"]
        zf, zc = convencional_filtrada(s["psi"], s["vf"], s["vd"], voo["dt"], sg), fe.Convencional(1.0, sg).aberta(s)
        n = 5
        out.append({"conjunto": cj, "condicao": cond, "fracao": fr, "A_menos_filtrada_max_m_s": float(np.abs(za - zf)[n:].max()),
                    "A_menos_convencional_max_m_s": float(np.abs(za - zc)[n:].max()),
                    "deslocamento_A_menos_convencional_m": float(np.abs((za - zc)[n:].sum(0)).mean()),
                    "deslocamento_filtrada_menos_convencional_m": float(np.abs((zf - zc)[n:].sum(0)).mean()), "previsto_m": atraso_medio_s() * CRUZEIRO})
    return out


def etapa1(processos: int) -> None:
    conferir_heranca()
    SAIDA.mkdir(parents=True, exist_ok=True)
    cjs, itf = CFG["conjuntos"], _interfaces()
    with ProcessPoolExecutor(processos) as ex:
        mapa = ex.map(_mapa, [(c, n, f, a) for n in "DBA" for c in cjs for f, a in itf])
        troca = ex.map(_troca, [(c, n, x, f, a) for n in "DB" for c in cjs for x in TROCAS[n] for f, a in ((0.5, "todos"), (1.0, "pfn"))])
        col = ex.map(_colunas, [(c, n, f) for c in cjs for n in E1["colunas_A"] for f in (0.0, 0.5, 1.0)])
        his = ex.map(_histerese, [(c, n, f, a) for n in "DBA" for c in cjs for f, a in ((0.5, "todos"), (0.5, "pfn"), (1.0, "pfn"))])
        equ = ex.map(_equivalencia, [(c, k) for c in cjs for k in ("C1", "C4")])
        for nome, r in (("mapa", mapa), ("trocas", troca), ("colunas", col)):
            r = list(r)
            pd.concat([x[0] for x in r]).to_csv(SAIDA / f"etapa1_{nome}.csv", index=False, float_format="%.6g")
            pd.DataFrame([x[1] for x in r]).to_csv(SAIDA / f"etapa1_{nome}_resumo.csv", index=False, float_format="%.6g")
        for nome, r in (("parada", his), ("equivalencia", equ)):
            pd.DataFrame([y for x in r for y in x]).to_csv(SAIDA / f"etapa1_{nome}.csv", index=False, float_format="%.6g")
    pd.DataFrame([{"conjunto": c, "nivel": n, "tipo": t, **x} for c in cjs for n in "BD" for t, x in peso_efetivo(circuitos(c)[1][n]).items()]).to_csv(
        SAIDA / "etapa1_pesos.csv", index=False, float_format="%.6g")
    (SAIDA / "etapa1_metadados.json").write_text(json.dumps(rr._meta(rr.datetime.now(rr.timezone.utc)) | {"config": CFG}, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["etapa1"])
    ap.add_argument("--processos", type=int, default=4)
    a_ = ap.parse_args()
    etapa1(a_.processos)
