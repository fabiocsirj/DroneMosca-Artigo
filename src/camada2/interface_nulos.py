"""Etapas 2 e 3 de config/interface_fiacao.yaml, no regime: leituras do decodificador e fiações nulas com a mesma calibração de D.

  python src/camada2/interface_nulos.py leituras --processos 4     # etapa 2: A, B e D
  python src/camada2/interface_nulos.py nulos    --processos 4     # etapa 3: famílias de nulos e pesos uniformes
"""
import argparse
import hashlib
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "camada1"))
import circuito as cc  # noqa: E402
import etapa3_entradas as e3  # noqa: E402
import h2_substrato as h  # noqa: E402
import interface_comparacao as K  # noqa: E402
import interface_leitura as Le  # noqa: E402
import interface_pareada as P  # noqa: E402
import interface_soma as I  # noqa: E402
import modelos_nulos as MN  # noqa: E402
import retorno_reto as rr  # noqa: E402
from modelo_taxa import CONFIG as SIM  # noqa: E402

CFG, SAIDA, CJS = P.CFG, P.SAIDA, P.CFG["conjuntos"]
CAL, NUL = CFG["calibracao"], CFG["nulos"]
LEITURAS = list(CFG["leituras"])
FAMILIAS = NUL["familias_h1a"] + NUL["familias_bloco"]
ALFA, RMAX = SIM["vazamento_por_s"], SIM["taxa_max"]


# ------------------------------------------------------------------------------------------------ fiações nulas
@lru_cache(maxsize=None)
def arestas(cj: str) -> tuple:
    """(arestas do subcircuito na ordem de modelos_nulos.gerar, tipo e lado por neurônio)."""
    pasta = cc.PROCESSED / h.config_conjunto(cj)["circuito"]
    n = pd.read_csv(pasta / "neuronios.csv")
    n = n[n["tipo"].str.match(MN.CONFIG["subcircuitos"]["deslocamento"])].set_index("root_id")
    a = pd.read_csv(pasta / "arestas.csv")[MN.COLUNAS]
    return a[a["pre_pt_root_id"].isin(n.index) & a["post_pt_root_id"].isin(n.index)].reset_index(drop=True), n["tipo"], n["side"].astype(str)


def blocos(cj: str, com_lado: bool) -> np.ndarray:
    """Rótulo inteiro do par de tipos de cada aresta; com_lado separa também os lados dos PFN."""
    a, tipo, lado = arestas(cj)
    nome = tipo.where(tipo == "hDeltaB", tipo + "|" + lado) if com_lado else tipo
    return np.unique((a["pre_pt_root_id"].map(nome) + ">" + a["post_pt_root_id"].map(nome)).to_numpy(str), return_inverse=True)[1]


def fiacao(cj: str, familia: str, semente: int | None = None) -> pd.DataFrame:
    a = arestas(cj)[0]
    rng = None if semente is None else np.random.default_rng(semente)
    if familia == "medida":
        return a.copy()
    if familia in MN.MODELOS:
        return MN.MODELOS[familia](a, rng)[0]
    if familia == "religado_blocos":
        return MN.religar(a, blocos(cj, True), rng)[0]
    n, g = a.copy(), blocos(cj, False)
    c = n["syn_count"].to_numpy(float).copy()
    if familia == "embaralhado_blocos":
        for k in np.unique(g):
            c[g == k] = rng.permutation(c[g == k])
    elif familia == "uniforme_blocos":
        for k in np.unique(g):
            c[g == k] = c[g == k].mean()
    elif familia == "uniforme_global":
        c[:] = c.mean()
    else:
        raise ValueError(familia)
    return n.assign(syn_count=c)


def circuito_de(cj: str, ar: pd.DataFrame):
    """O circuito D com as arestas internas trocadas. Entradas, fases, normalização e compartimentos continuam medidos."""
    cfg = h.config_conjunto(cj)

    def trocar(circ, _):
        idx = pd.Series(np.arange(circ.n), index=circ.neuronios["root_id"])
        circ.base = cc._matriz(ar, idx, idx, cc.sinais_da_variante(cc.CONFIG_SIM["variante_sinal"]), circ.neuronios["sinapses_entrada_total"].to_numpy(float))
    return e3.carregar(cfg=cfg, perturbar=trocar)


def assinatura(ar: pd.DataFrame) -> str:
    x = ar.sort_values(["pre_pt_root_id", "post_pt_root_id"])[["pre_pt_root_id", "post_pt_root_id", "syn_count"]]
    return hashlib.sha256(x.to_csv(index=False, float_format="%.9g").encode()).hexdigest()


def estrutura(circ) -> dict:
    """Descrição da fiação: peso total e vetorial (o que sobra depois do cancelamento entre fases) e desigualdade do total por hΔB."""
    ip, ih = I._indices(circ)
    p, tot = I.peso_efetivo(circ), circ.base.toarray()[np.ix_(ih, ip)].sum(axis=1)
    return {**{f"{k}_{t}": p[t][k] for t in p for k in ("total", "vetorial")}, "cv_total_por_hdb": float(tot.std() / tot.mean())}


# ------------------------------------------------------------------------------------------------ ponto de operação
class Busca:
    """Regra do PR #84 (taxas máximas de PFN e hΔB em `folga`) e, se ela não converge, bissecção com o mesmo alvo.
    As conexões internas são todas excitatórias: a partir de zero, a atividade só cresce até o menor ponto fixo, e basta saber se passa do alvo."""

    def __init__(self, circ, p: dict, cfg: dict, fracao: float, alvo: str):
        c = rr.CFG["interface"]
        self.folga, self.alvo, self.esc = c["folga"], alvo, c["escala_sonda"]
        self.q = dict(p, base_vel=1.0, ganho_vel=1.0, g_no=1.0 / float(np.abs(circ.entradas["VEL"].base.data).mean()), entrada_tonica=0.0)
        x = I.entradas_corpo(*I.grade(c["passo_rumo_graus"], c["theta_graus"], [1.0]))
        r = I.Rede(circ, {**self.q, "g_bussola": 1.0, "g_exc": 1.0, "g_inh": 1.0, "entrada_tonica": 1.0}, cfg, alvo)
        if circ.base.data.size and circ.base.data.min() < 0:
            raise ValueError("a bissecção supõe conexões internas excitatórias")
        self.xd, self.xg = (y[0] for y in r.projetar(*(y[None] for y in x)))
        self.ton1 = fracao * max(0.0, -float(self.xd[r.pfn].min()))      # tônica por unidade de g_bussola
        self.ton, self.B, self.Wg, self.tem = r.ton, r.W, r.Wg, r.tem_wg
        self.i2c, self.pfn, self.idx, self.avaliacoes = r.i2c, r.pfn, r.idx, 0

    def maximos(self, g_exc: float, g_bus: float, tol: float = 1e-12, itmax: int = 20000) -> tuple:
        """(maior taxa dos PFN, maior taxa dos hΔB, resíduo), com a mesma iteração de I.Rede.fixo."""
        self.avaliacoes += 1
        W, ext, r = g_exc * self.B, g_bus * (self.xd + self.ton1 * self.ton), np.zeros_like(self.xd)
        for _ in range(itmax):
            novo = self._passo(W, ext, self.xg, r)
            dif = np.abs(novo - r).max()
            r = r + 0.5 * (novo - r)
            if dif < tol:
                break
        return float(r[self.pfn].max()), float(r[self.idx].max()), float(dif)

    def _passo(self, W, ext, xg, r):
        i = W @ r + ext
        g = (self.Wg @ r if self.tem else 0.0) + xg
        i[self.i2c] = np.maximum(i[self.i2c], 0.0) * np.maximum(0.0, 1.0 + self.q["g_no"] * g)
        return np.clip(i / ALFA, 0.0, RMAX)

    def _rapido(self, g_exc: float, g_bus: float) -> tuple:
        """Só para a bissecção: sem amortecimento (a iteração é monótona), com as condições de maior atividade, e para quando os PFN passam do alvo."""
        self.avaliacoes += 1
        c = CAL["bisseccao"]
        W, ext, xg, r = g_exc * self.B, g_bus * (self.xd + self.ton1 * self.ton), self.xg, np.zeros_like(self.xd)
        for k in range(c["iteracoes_ponto_fixo"]):
            novo = self._passo(W, ext, xg, r)
            if k % 10 == 0:
                dif = np.abs(novo - r).max()
                if dif < c["tolerancia_ponto_fixo"] or novo[self.pfn].max() > self.folga * 1.002:
                    return float(novo[self.pfn].max()), float(novo[self.idx].max())
            r = novo
            if k == c["poda_apos"]:
                m = np.union1d(np.argsort(r[self.pfn].max(0))[-c["condicoes_mantidas"]:], np.argsort(r[self.idx].max(0))[-c["condicoes_mantidas"]:])
                ext, xg, r = ext[:, m], xg[:, m], r[:, m]
        return float(r[self.pfn].max()), float(r[self.idx].max())

    def regra(self) -> dict:
        t = I.E1["ponto_operacao"]["tolerancia"]
        gb, ge = self.q["g_bussola"] * self.esc, self.q["g_exc"] * self.esc
        mp, mh, _ = self.maximos(ge, gb)
        for _ in range(CAL["regra_ponto"]["iteracoes"]):
            gb *= self.folga / max(mp, 1e-12)
            rep = gb * self.ton1 / ALFA if self.alvo == "todos" else 0.0
            mp, mh, _ = self.maximos(ge, gb)
            ge *= (self.folga - rep) / max(mh - rep, 1e-12)
            mp, mh, _ = self.maximos(ge, gb)
            if not np.isfinite(ge) or ge <= 0:
                break
            if max(abs(mp - self.folga), abs(mh - self.folga)) <= t:
                return self._saida(ge, gb, mp, mh, "regra", True)
        return self.bisseccao()

    def _g_bus(self, ge: float, g: float) -> tuple:
        """Maior g_bussola cuja taxa máxima dos PFN não passa do alvo, para g_exc dado: (g_bussola, máximos ali, houve salto). g = partida."""
        c = CAL["bisseccao"]
        lo, hi, m = 0.0, None, (0.0, 0.0)
        for _ in range(c["iteracoes"]):
            x = self._rapido(ge, g)
            if x[0] > self.folga:
                hi = g
            else:
                lo, m = g, x
                if self.folga - x[0] < 1e-3 * self.folga:
                    return g, m, False
            if hi is not None and lo > 0 and np.log(hi / lo) < c["tolerancia_log"]:
                return lo, m, True
            prop = g * self.folga / max(x[0], 1e-9)                       # quase proporcional longe do salto
            if hi is None:
                g = min(prop, 10 * g) if x[0] > 0 else 10 * g
                if g > c["escala_max"] * self.q["g_bussola"]:
                    break
            else:
                g = prop if x[0] < self.folga and lo < prop < hi * (1 - 1e-5) and prop / lo > 1 + 1e-5 else np.sqrt(max(lo, hi / 100) * hi)
        return lo, m, True

    def bisseccao(self) -> dict:
        """Para cada g_exc, o maior g_bussola permitido; depois o menor g_exc em que os hΔB também chegam ao alvo."""
        c, base = CAL["bisseccao"], self.q["g_exc"]
        ant, melhor, partida = None, None, self.q["g_bussola"]

        def ponto(ge):
            nonlocal melhor, partida
            gb, m, s = self._g_bus(ge, partida)
            partida = gb or partida
            x = {"ge": ge, "gb": gb, "mp": m[0], "mh": m[1], "salto": s}
            if m[1] <= self.folga * 1.002 and (melhor is None or m[1] > melhor["mh"]):
                melhor = x
            return x
        for ge in base * np.geomspace(*c["varredura_g_exc"]):                      # a primeira passagem pelo alvo
            x = ponto(ge)
            if x["mh"] > self.folga:
                break
            ant = x
        if x["mh"] > self.folga and ant is not None:
            lo, hi, ylo, yhi = ant["ge"], x["ge"], ant["mh"], x["mh"]
            for k in range(c["iteracoes"]):
                if np.log(hi / lo) < c["tolerancia_log"] or abs(melhor["mh"] - self.folga) < 1e-3 * self.folga:
                    break
                w = (self.folga - ylo) / (yhi - ylo) if k % 3 < 2 else 0.5         # secante; a cada três passos, o meio do intervalo
                ge = lo * (hi / lo) ** float(np.clip(w, 0.02, 0.98))
                y = ponto(ge)["mh"]
                if y > self.folga:
                    hi, yhi = ge, y
                else:
                    lo, ylo = ge, y
        elif ant is not None and melhor is not None:                      # os hΔB nunca chegam ao alvo: refina em torno do maior valor
            passo = (c["varredura_g_exc"][1] / c["varredura_g_exc"][0]) ** (1 / (c["varredura_g_exc"][2] - 1))
            for _ in range(3):
                passo, meio = np.sqrt(passo), melhor["ge"]
                for ge in (meio / passo, meio * passo):
                    ponto(ge)
        if melhor is None or melhor["gb"] == 0:
            return self._saida(base, 0.0, 0.0, 0.0, "falhou", False)
        melhor["mp"], melhor["mh"], _ = self.maximos(melhor["ge"], melhor["gb"], 1e-10)      # todas as condições, sem atalhos
        ok = max(abs(melhor["mp"] - self.folga), abs(melhor["mh"] - self.folga)) <= c["tolerancia_alvo"]
        return self._saida(melhor["ge"], melhor["gb"], melhor["mp"], melhor["mh"], "bisseccao", ok)

    def _saida(self, ge, gb, mp, mh, metodo, atingiu) -> dict:
        ativa = min(mp, mh) > CAL["taxa_min_ativa"]
        return {**self.q, "g_exc": float(ge), "g_bussola": float(gb), "entrada_tonica": float(gb * self.ton1), "_convergiu": float(ativa),
                "_atingiu": float(atingiu), "_metodo": metodo, "_max_pfn": float(mp), "_max_hdb": float(mh), "_avaliacoes": self.avaliacoes}


def ponto_operacao(circ, p: dict, cfg: dict, fracao: float, alvo: str) -> dict:
    return Busca(circ, p, cfg, fracao, alvo).regra()


# ------------------------------------------------------------------------------------------------ leituras
def atributos(rede, r: np.ndarray) -> dict:
    """Tudo o que alguma leitura pode receber, só do estado da rede."""
    x = rede.atributos(r)
    return {"z": x[:2], "pfn": x[2:], "constante": np.ones((1, r.shape[1])), "hdb": r[rede.idx_h]}


def montar(leitura: str, at: dict) -> np.ndarray:
    return np.concatenate([at[k] for k in CFG["leituras"][leitura]["atributos"]])


def ajustar(leitura: str, F: np.ndarray, v: np.ndarray, peso: np.ndarray) -> np.ndarray:
    """coef [2, atributos], por mínimos quadrados ponderados, a mesma função de custo do PR #84."""
    c = CFG["leituras"][leitura]
    if c["forma"] == "um_ganho":
        return Le.ajustar("um_ganho", F, v, peso)[:, :2]
    if c["forma"] == "livre":
        return Le.ajustar("calibrada", F, v, peso)
    w, esc = np.sqrt(peso), np.maximum(np.abs(F).max(axis=1), 1e-12)
    X = (F / esc[:, None] * w).T
    G = X.T @ X
    return np.linalg.solve(G + c["lambda_rel"] * np.trace(G) / len(G) * np.eye(len(G)), X.T @ (np.stack([v.real, v.imag]) * w).T).T / esc


def coef6(leitura: str, coef: np.ndarray) -> np.ndarray:
    """No formato [2, 6] de RedeLida (missões)."""
    out = np.zeros((2, 6))
    if leitura in ("L0", "L1"):
        out[:, :2] = coef
    elif leitura == "L2":
        out[:, 2:] = coef
    elif leitura == "L3":
        out = np.asarray(coef)
    else:
        raise ValueError(leitura)
    return out


@lru_cache(maxsize=None)
def _dados() -> tuple:
    ids = P.sementes("calibracao")
    return K.amostras(ids[:len(ids) // 2]), K.amostras(ids[len(ids) // 2:])


def estados(rede, a: dict, bussola_parada: bool = False) -> dict:
    H, vf, vd = I.entradas_corpo(a["H"], a["th"], a["v"])
    return rede.fixo(0 * H if bussola_parada else H, vf, vd)


def ajustar_medir(leitura: str, at: tuple, sg: float) -> tuple:
    """Ajusta na primeira metade das sementes e mede J na segunda."""
    aj, sel = _dados()
    coef = ajustar(leitura, montar(leitura, at[0]), I.verdade(aj["H"], aj["th"], aj["v"], sg), K.pesos(aj))
    y = coef @ montar(leitura, at[1])
    return coef, K.custo_J(y[0] + 1j * y[1], sel, sg)


def candidatos(circ, p: dict, cfg: dict, leituras: list) -> list:
    """A grade inteira de tônica, com todas as leituras ajustadas sobre os mesmos estados."""
    out, sg = [], cfg["sigma_lateral"]
    for fr in I.CFG["etapa2"]["grade"]["fracao"]:
        for al in I.CFG["etapa2"]["grade"]["alvo"]:
            if fr == 0 and al == "pfn":                                   # sem tônica os alvos coincidem
                out += [{**x, "alvo": "pfn"} for x in out if x["fracao"] == 0]
                continue
            q = ponto_operacao(circ, p, cfg, fr, al)
            base = {"fracao": fr, "alvo": al, "parametros": q, "convergiu": q["_convergiu"], "atingiu": q["_atingiu"], "metodo": q["_metodo"]}
            if not q["_convergiu"]:
                out += [{**base, "leitura": le, "J_m": np.inf, "coef": None} for le in leituras]
                continue
            rede = Le.RedeLida(circ, q, cfg, al)
            s = [estados(rede, a) for a in _dados()]
            base |= {"residuo": max(x["residuo"] for x in s), "saturados": float(max((x["r"] >= 0.99 * RMAX).mean() for x in s))}
            at = tuple(atributos(rede, x["r"]) for x in s)
            for le in leituras:
                coef, J = ajustar_medir(le, at, sg)
                out.append({**base, "leitura": le, "coef": coef, **J})
    return out


def escolher(cands: list, leitura: str, estrita: bool = False) -> dict | None:
    c = [x for x in cands if x["leitura"] == leitura and x["convergiu"] and np.isfinite(x["J_m"]) and (x["atingiu"] or not estrita)]
    return K.selecionar(c) if c else None


# ------------------------------------------------------------------------------------------------ avaliação fora da calibração
@lru_cache(maxsize=None)
def grades() -> dict:
    a = CFG["avaliacao_estacionaria"]
    c, g = a["cruzeiro"], a["geral"]
    Hc = np.arange(c["inicio_graus"], 360, c["passo_rumo_graus"])
    v, th, H = (x.ravel() for x in np.meshgrid(np.array(g["rapidez_m_s"]) / I.VP, g["theta_graus"], np.arange(g["inicio_graus"], 360, g["passo_rumo_graus"]), indexing="ij"))
    n = len(Hc)
    return {"H": np.r_[Hc, H, Hc], "th": np.r_[np.zeros(n), th, np.zeros(n)], "v": np.r_[np.full(n, I.CRUZEIRO / I.VP), v, np.zeros(n)],
            "parte": np.r_[np.full(n, "cruzeiro"), np.full(len(H), "geral"), np.full(n, "repouso")]}


def medir(est: np.ndarray, sg: float) -> dict:
    """est: velocidade estimada [m/s] na grade. Separa erro vetorial, angular e de magnitude; a extrapolação a 15 m/s fica à parte."""
    g = grades()
    vv = I.verdade(g["H"], g["th"], g["v"], sg)
    er, ang = np.abs(est - vv), np.abs(np.angle(est * np.conj(vv))) / I.GRAU
    razao = np.abs(est) / np.maximum(np.abs(vv), 1e-9)
    c, r, ms = g["parte"] == "cruzeiro", g["parte"] == "repouso", g["v"] * I.VP
    ge, ex = (g["parte"] == "geral") & (ms < 12.5), (g["parte"] == "geral") & (ms > 12.5)
    out = {"erro_cruzeiro": 100 * er[c].mean() / I.CRUZEIRO, "erro_cruzeiro_max": 100 * er[c].max() / I.CRUZEIRO, "angulo_cruzeiro": ang[c].mean(), "magnitude_cruzeiro": razao[c].mean(),
           "erro_geral": 100 * (er[ge] / np.abs(vv[ge])).mean(), "angulo_geral": ang[ge].mean(), "magnitude_geral": razao[ge].mean(), "erro_15": 100 * (er[ex] / np.abs(vv[ex])).mean(),
           "repouso_m_s": er[r].mean()}
    for t, th in (("frente", (0,)), ("lateral", (90, 270)), ("obliquo", (30, 60, 300, 330)), ("obliquo_tras", (120, 150, 210, 240)), ("tras", (180,))):
        m = ge & np.isin(g["th"], th)
        out |= {f"erro_{t}": 100 * (er[m] / np.abs(vv[m])).mean(), f"angulo_{t}": ang[m].mean(), f"magnitude_{t}": razao[m].mean()}
    return {k: float(x) for k, x in out.items()}


def avaliar(circ, cfg: dict, q: dict, alvo: str, leitura: str, coef: np.ndarray) -> dict:
    g = grades()
    rede = Le.RedeLida(circ, q, cfg, alvo)
    s = estados(rede, g)
    y = np.asarray(coef) @ montar(leitura, atributos(rede, s["r"]))
    m = medir(y[0] + 1j * y[1], cfg["sigma_lateral"])
    # estado inicial alto: detecta mais de um regime para a mesma entrada
    c = g["parte"] == "cruzeiro"
    H, vf, vd = I.entradas_corpo(g["H"][c], g["th"][c], g["v"][c])
    alto = rede.fixo(H, vf, vd, np.full((circ.n, c.sum()), RMAX))["r"]
    ih = rede.idx_h
    return m | {"saturados_grade": float((s["r"] >= 0.99 * RMAX).mean()), "residuo_grade": s["residuo"], "biestavel": bool(np.abs(alto - s["r"][:, c]).max() > 1e-3),
                "hdb_calados": float((s["r"][ih].max(axis=1) < CAL["taxa_min_ativa"]).mean())}


def linha_falha() -> dict:
    """Nulo sem célula utilizável: erro de uma leitura nula em qualquer condição."""
    return {"erro_cruzeiro": NUL["erro_sem_calibracao"], "erro_geral": NUL["erro_sem_calibracao"], "calibrou": False}


def info(x: dict) -> dict:
    q = x["parametros"]
    return {"fracao": x["fracao"], "alvo": x["alvo"], "J_m": x["J_m"], "metodo": x["metodo"], "atingiu_folga": bool(x["atingiu"]), "max_pfn": q["_max_pfn"], "max_hdb": q["_max_hdb"], "saturados": x["saturados"]}


# ------------------------------------------------------------------------------------------------ etapa 3
def calibracao_84(cj: str, nv: str) -> dict:
    return json.loads((I.SAIDA / "etapa2_calibracao.json").read_text(encoding="utf-8"))["escolhas"][f"{cj}|{nv}|por_modelo_leitura"]


def _nulo(t) -> tuple:
    """(linhas por leitura e comparação, interfaces escolhidas) de uma fiação."""
    cj, fam, sem, leituras = t
    t0 = time.perf_counter()
    cfg, ar = h.config_conjunto(cj), fiacao(cj, fam, sem)
    circ, p = circuito_de(cj, ar), h.parametros_nivel(cj, "D", cfg)
    rot = {"conjunto": cj, "familia": fam, "semente": -1 if sem is None else sem}
    est, cands = estrutura(circ), candidatos(circ, p, cfg, leituras)
    cel = [x for x in cands if x["leitura"] == leituras[0]]
    celulas = {"celulas_regra": sum(x["metodo"] == "regra" for x in cel), "celulas_bisseccao": sum(x["metodo"] == "bisseccao" for x in cel),
               "celulas_sem_folga": sum(not x["atingiu"] for x in cel), "celulas_inuteis": sum(not x["convergiu"] for x in cel)}
    linhas, guardar = [], {}
    for le in leituras:
        for comp, estrita in (("B", False), ("B_estrita", True)):
            x = escolher(cands, le, estrita)
            y = linha_falha() if x is None else {"calibrou": True, **info(x), **avaliar(circ, cfg, x["parametros"], x["alvo"], le, x["coef"])}
            linhas.append({**rot, "comparacao": comp, "leitura": le, **y, **celulas, **est})
            if comp == "B" and x is not None and le in ("L0", "L1", "L2", "L3"):
                guardar[le] = {"parametros": x["parametros"], "alvo": x["alvo"], "fracao": x["fracao"], "coef": coef6(le, x["coef"]).tolist(), "J_m": x["J_m"]}
    d_ = calibracao_84(cj, "D")
    linhas.append({**rot, "comparacao": "A", "leitura": "L3", "calibrou": True, "fracao": d_["fracao"], "alvo": d_["alvo"], **avaliar(circ, cfg, d_["parametros"], d_["alvo"], "L3", np.array(d_["coef"])), **est})
    return linhas, {**rot, "sha256": assinatura(ar), "duracao_s": time.perf_counter() - t0, "interfaces": guardar}


def _gravar(nome: str, x) -> None:
    SAIDA.mkdir(parents=True, exist_ok=True)
    (SAIDA / nome).write_text(json.dumps(x, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


def tarefas_nulos(sems: list) -> list:
    return [(cj, "medida", None) for cj in CJS] + [(cj, f, None) for cj in CJS for f in NUL["uniformes"]] + [(cj, f, s) for s in sems for f in FAMILIAS for cj in CJS]


def nulos(processos: int) -> None:
    P.conferir_heranca()
    with ProcessPoolExecutor(processos) as ex:
        r = list(ex.map(_nulo, [(*t, LEITURAS) for t in tarefas_nulos(P.sementes("nulos_exploracao"))]))
    P.gravar(pd.DataFrame([y for x in r for y in x[0]]), "etapa3_nulos.csv.gz")
    _gravar("etapa3_interfaces.json", {"metadados": rr._meta(rr.datetime.now(rr.timezone.utc)) | {"config": CFG}, "fiacoes": [x[1] for x in r]})


# ------------------------------------------------------------------------------------------------ etapa 2
def _componentes_z_pfn(coef: np.ndarray, at: dict, H: np.ndarray, g: np.ndarray) -> dict:
    """Quanto do vetor certo (1º harmônico do rumo) vem de cada parte da leitura L3 em cruzeiro, em fração da velocidade."""
    u = np.exp(1j * H * I.GRAU)
    out = {}
    for nome, y in (("z", coef[:, :2] @ at["z"]), ("pfn", coef[:, 2:] @ at["pfn"])):
        c = (y[0] + 1j * y[1])[g] / I.CRUZEIRO
        out |= {f"{nome}_harmonico1": float(np.real(np.mean(c * np.conj(u[g])))), f"{nome}_fixo": float(np.abs(c.mean())), f"{nome}_espelho": float(np.abs(np.mean(c * u[g])))}
    m = at["pfn"][:, g]
    ativo = m.mean(axis=1) > CAL["taxa_min_ativa"]
    return out | {"modulacao_pfn_max": float(((m.max(1) - m.min(1)) / np.maximum(m.mean(1), 1e-12))[ativo].max())}


def _leituras(t) -> list:
    cj, nv = t
    cfg, C = I.circuitos(cj)
    circ, p, sg, L = C[nv], h.parametros_nivel(cj, nv, cfg), cfg["sigma_lateral"], []
    cands, ref = candidatos(circ, p, cfg, LEITURAS), calibracao_84(cj, nv)
    g = grades()
    cruz = g["parte"] == "cruzeiro"

    def linha(tipo, le, x, **k):
        rede = Le.RedeLida(circ, x["parametros"], cfg, x["alvo"])
        L.append({"conjunto": cj, "nivel": nv, "tipo": tipo, "leitura": le, "parametros_leitura": 2 * len(x["coef"][0]) if le != "L0" else 1, **info(x), **avaliar(circ, cfg, x["parametros"], x["alvo"], le, x["coef"]), **k})
        return rede
    for le in LEITURAS:
        fixa = next(x for x in cands if x["leitura"] == le and x["fracao"] == ref["fracao"] and x["alvo"] == ref["alvo"])
        for tipo, x in (("interface_fixa", fixa), ("melhor", escolher(cands, le))):
            rede = linha(tipo, le, x)
            s = estados(rede, g)["r"]
            if le == "L3" and tipo == "melhor":
                L[-1] |= _componentes_z_pfn(x["coef"], atributos(rede, s), g["H"], cruz)
            for q in CFG["etapa2"]["ruido_taxas_rel"][1:]:                # ruído nas taxas que a leitura enxerga, sem recalibrar
                rng = np.random.default_rng(P.sementes("ruido")[0])
                y = x["coef"] @ montar(le, atributos(rede, np.maximum(s + q * s.max() * rng.standard_normal(s.shape), 0.0)))
                L[-1][f"erro_cruzeiro_ruido_{q}"] = medir(y[0] + 1j * y[1], sg)["erro_cruzeiro"]
    # controles no ponto da leitura principal
    pr_ = escolher(cands, CFG["principal"])
    rede = Le.RedeLida(circ, pr_["parametros"], cfg, pr_["alvo"])
    est, est0 = ([estados(rede, a, z)["r"] for a in _dados()] for z in (False, True))
    r_g, r_g0 = estados(rede, g)["r"], estados(rede, g, True)["r"]

    def controle(tipo, le, sem, ests, grade_r, at=None):
        f = at or atributos
        coef, J = ajustar_medir(le, tuple(f(rede, x) for x in ests), sg)
        y = coef @ montar(le, f(rede, grade_r))
        L.append({"conjunto": cj, "nivel": nv, "tipo": tipo, "leitura": le, "semente": sem, "fracao": pr_["fracao"], "alvo": pr_["alvo"], "J_m": J["J_m"], **medir(y[0] + 1j * y[1], sg)})
    for le in ("L0", "L1", "L2", "L3"):
        controle("L5_bussola_parada", le, -1, est0, r_g0)
    Lh = rede.Lh
    for k in range(CFG["etapa2"]["permutacoes_hdb"]):
        s0 = I.CFG["sementes"]["calibracao"]["inicio"] + k                # as permutações do PR #84
        rede.Lh = Lh[:, np.random.default_rng(s0).permutation(Lh.shape[1])]
        for le in ("L1", "L3"):
            controle("L4_hdb_permutados", le, s0, est, r_g)
    rede.Lh = Lh
    todos, tam = np.concatenate(rede.pops), np.cumsum([len(x) for x in rede.pops])[:-1]
    for s0 in P.sementes("grupos_pfn")[:CFG["etapa2"]["permutacoes_grupos_pfn"]]:
        grupos = np.split(np.random.default_rng(s0).permutation(todos), tam)
        for le in ("L2", "L3"):
            controle("L6_pfn_misturados", le, s0, est, r_g, lambda rd, r, grupos=grupos: {**atributos(rd, r), "pfn": np.stack([r[i].mean(axis=0) for i in grupos])})
    guardar = {le: {"parametros": x["parametros"], "alvo": x["alvo"], "fracao": x["fracao"], "coef": coef6(le, x["coef"]).tolist(), "J_m": x["J_m"]}
               for le in ("L0", "L1", "L2", "L3") for x in [escolher(cands, le)]}
    return L, {"conjunto": cj, "nivel": nv, "interfaces": guardar}


def leituras(processos: int) -> None:
    P.conferir_heranca()
    with ProcessPoolExecutor(processos) as ex:
        r = list(ex.map(_leituras, [(cj, nv) for nv in "DBA" for cj in CJS]))
    P.gravar(pd.DataFrame([y for x in r for y in x[0]]), "etapa2_leituras.csv")
    _gravar("etapa2_interfaces.json", {"metadados": rr._meta(rr.datetime.now(rr.timezone.utc)) | {"config": CFG}, "modelos": [x[1] for x in r]})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["leituras", "nulos"])
    ap.add_argument("--processos", type=int, default=4)
    a_ = ap.parse_args()
    {"leituras": leituras, "nulos": nulos}[a_.acao](a_.processos)
