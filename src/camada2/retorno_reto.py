"""Retorno em voo reto antes da H3 (config/erro_distancia.yaml; docs/erro_distancia_desenho.md). RASCUNHO de pré-registro.

O mesmo voo gravado (rumo, giroscópio, fluxo óptico, referência de direção) é reproduzido para todos os modelos: A, B e D (soma
vetorial do complexo central), navegação estimada convencional e filtro de Kalman robusto. Integrador e bússola são engenharia comum.

  python src/camada2/retorno_reto.py portao --processos 4     # só A, B e controles; calibração e portão
  python src/camada2/retorno_reto.py final  --processos 4     # recusa enquanto status != congelado
"""
import argparse
import hashlib
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import erro_distancia_diagnostico as e  # noqa: E402
import etapa3_dinamico as d  # noqa: E402
import h2_substrato as h  # noqa: E402
import protocolos as pr  # noqa: E402
from etapa2_bussola import commit_git  # noqa: E402
from modelo_taxa import CONFIG as SIM, com_ganhos  # noqa: E402

RAIZ = Path(__file__).resolve().parents[2]
ARQ = RAIZ / "config" / "erro_distancia.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
MISSAO = {**yaml.safe_load((RAIZ / "config" / "h3.yaml").read_text(encoding="utf-8"))["decisoes_autor"]["1_perfil_missao"], **CFG["missao"]}
GRAU = np.pi / 180.0
SAIDA = RAIZ / CFG["saida"]
FOLGAS = [MISSAO["folga_energia"], *MISSAO["folgas_relato"]]


# ------------------------------------------------------------------------------------------------ circuito
class Rede:
    """simular_lote com leitura do fasor em linha. Como todas as sinapses daqui têm a mesma cinética, o filtro (linear) é aplicado
    depois da projeção pelos pesos: mesma conta, sem carregar as camadas de entrada. Igualdade em tests/test_retorno_reto.py."""

    def __init__(self, circ, p: dict, cfg: dict):
        self.cfg, self.p = cfg, p
        self.c = cg = d.com_ganho_bussola(circ, p, cfg)
        cin = np.concatenate([cg.cinetica] + [x.cinetica for x in cg.entradas.values()])
        if len(set(cin)) != 1:
            raise ValueError("Rede: exige uma só cinética sináptica")
        k = SIM["cinetica"][cin[0]]
        self.a, self.b = k["a_por_s"], k["b_por_s"]
        self.W = com_ganhos(cg.base, p["g_exc"], p["g_inh"]).toarray()
        comp = cg.compartimentos
        self.gan, self.i2c = comp["camadas_ganho"], comp["indices"]
        self.Wg = comp["base_ganho"].toarray()[self.i2c]
        self.tem_wg = bool(np.any(self.Wg))
        self.Win = {n: (x.base.toarray()[self.i2c] if n in self.gan else com_ganhos(x.base, p["g_exc"], p["g_inh"]).toarray())
                    for n, x in cg.entradas.items()}
        self.ton = pr.tonica(cg, p)[:, None]
        idx = cg.indices(cfg["leitura"])
        self.idx, fase = idx, cg.neuronios["fase"].to_numpy()[idx] * GRAU
        self.L = np.linalg.pinv(np.c_[np.ones_like(fase), np.cos(fase), np.sin(fase)])
        self.pfn = np.flatnonzero(cg.neuronios["tipo"].isin(["PFNd", "PFNv"]).to_numpy())
        self.reinicia()

    def reinicia(self):
        self.est = None

    def projetar(self, H, vf, vd):
        """Entradas [tempo, lote] (graus; rapidez normalizada) -> correntes de direção e de ganho [tempo, neurônio, lote]."""
        traj = {j: {"H": H[:, j], "v_frente": vf[:, j], "v_direita": vd[:, j]} for j in range(H.shape[1])}
        ent = e.entradas(self.c, self.p, traj, self.cfg)
        dir_ = sum(ent[n].astype(float) @ self.Win[n].T for n in ent if n not in self.gan)
        gan = sum(ent[n].astype(float) @ self.Win[n].T for n in ent if n in self.gan)
        return dir_.transpose(0, 2, 1), gan.transpose(0, 2, 1)

    def correr(self, H, vf, vd, passo_s: float, media_s: float, dt: float | None = None) -> dict:
        """Entradas amostradas a cada passo_s e mantidas; devolve o fasor médio por janela de media_s. Continua do estado anterior."""
        dt = dt or SIM["dt_s"]
        a, b, alfa, rmax, g_no = self.a, self.b, SIM["vazamento_por_s"], SIM["taxa_max"], self.p["g_no"]
        n_por, n_med = int(round(passo_s / dt)), int(round(media_s / passo_s))
        T, B = H.shape
        xd, xg = self.projetar(H, vf, vd)
        if self.est is None:
            n, m = self.c.n, len(self.i2c)
            self.est = [np.zeros((n, B)), xd[0].copy(), np.zeros((n, B)), xg[0].copy(), np.zeros((m, B))]
        r, s, v, sg, vg = self.est
        z, sat, mx = [], 0.0, [0.0, 0.0]
        acum = np.zeros((len(self.idx), B))
        for k in range(T):
            for _ in range(n_por):
                acum += r[self.idx]
                y = self.W @ r + xd[k]
                yg = self.Wg @ r + xg[k] if self.tem_wg else xg[k]
                inp = s + self.ton
                inp[self.i2c] = np.maximum(inp[self.i2c], 0.0) * np.maximum(0.0, 1.0 + g_no * sg)
                r_novo = np.clip(r + dt * (inp - alfa * r), 0.0, rmax)
                s, v = s + dt * v, v + dt * (a * b * (y - s) - (a + b) * v)
                sg, vg = sg + dt * vg, vg + dt * (a * b * (yg - sg) - (a + b) * vg)
                r = r_novo
            mx = [max(mx[0], float(r[self.pfn].max())), max(mx[1], float(r[self.idx].max()))]
            sat += float((r >= 0.99 * rmax).mean()) / T
            if (k + 1) % n_med == 0:
                co = self.L @ (acum / (n_por * n_med))
                z.append(co[1] + 1j * co[2])
                acum[:] = 0.0
        self.est = [r, s, v, sg, vg]
        return {"z": np.array(z), "max_pfn": mx[0], "max_hdb": mx[1], "saturacao": sat}


def ponto_operacao(circ, p: dict, cfg: dict, fracao: float) -> dict:
    """Interface comum: velocidade linear, taxas máximas em `folga`, `fracao` da tônica que evita o corte em zero. Não olha erro."""
    c = CFG["interface"]
    q = dict(p, base_vel=1.0, ganho_vel=1.0, g_no=1.0 / float(np.abs(circ.entradas["VEL"].base.data).mean()))
    H, th = (x.ravel()[None] for x in np.meshgrid(np.arange(0.0, 360.0, c["passo_rumo_graus"]), c["theta_graus"]))
    vf, vd = np.cos(th * GRAU), np.sin(th * GRAU)
    ent = e.entradas(circ, q, {j: {"H": H[:, j], "v_frente": vf[:, j], "v_direita": vd[:, j]} for j in range(H.shape[1])}, cfg)
    pfn = circ.neuronios["tipo"].isin(["PFNd", "PFNv"]).to_numpy()
    dir_ = sum(np.asarray(circ.entradas[n].base[pfn] @ ent[n][0].T) for n in ("EPG", "Delta7"))
    q["entrada_tonica"] = fracao * max(0.0, -float(dir_.min())) * p["g_bussola"]
    for k in ("g_bussola", "entrada_tonica", "g_exc"):       # sobe de uma escala pequena, sem corte em taxa_max
        q[k] *= c["escala_sonda"]

    def maximos():
        x = Rede(circ, q, cfg).correr(H, vf, vd, c["duracao_s"], c["duracao_s"])
        return x["max_pfn"], x["max_hdb"]
    mp, mh = maximos()
    for _ in range(c["iteracoes"]):
        f = c["folga"] / max(mp, 1e-12)
        q["g_bussola"], q["entrada_tonica"] = q["g_bussola"] * f, q["entrada_tonica"] * f
        rep = q["entrada_tonica"] / SIM["vazamento_por_s"]
        mp, mh = maximos()
        q["g_exc"] *= (c["folga"] - rep) / max(mh - rep, 1e-12)
        mp, mh = maximos()
        if max(abs(mp - c["folga"]), abs(mh - c["folga"])) <= c["tolerancia"]:
            break
    q["_convergiu"] = float(max(abs(mp - c["folga"]), abs(mh - c["folga"])) <= c["tolerancia"])
    return q


def regime(circ, q: dict, cfg: dict, rumos: np.ndarray, rapidez: float) -> np.ndarray:
    """Fasor em regime para voo frontal em cada rumo (6 s, média do último segundo)."""
    H = np.tile(rumos, (6, 1))
    return Rede(circ, q, cfg).correr(H, np.full_like(H, rapidez), np.zeros_like(H), 1.0, 1.0)["z"][-1]


# ------------------------------------------------------------------------------------------------ sensores e filtros
def dobra(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def sementes(parte: str) -> list:
    s = CFG["sementes"][parte]
    return list(range(s["inicio"], s["inicio"] + s["n"]))


def _blocos(rng, T: int, passo: float, fracao_ligado: float, bloco_s: float) -> np.ndarray:
    """Sequência liga/desliga com durações exponenciais; bloco_s = duração média desligada."""
    if fracao_ligado >= 1:
        return np.ones(T, bool)
    medias = {False: bloco_s, True: bloco_s * fracao_ligado / (1 - fracao_ligado)}
    out, i, lig = np.zeros(T, bool), 0, bool(rng.random() < fracao_ligado)
    while i < T:
        n = max(1, int(round(rng.exponential(medias[lig]) / passo)))
        out[i:i + n] = lig
        i, lig = i + n, not lig
    return out


def gravar_voos(ids: list, condicao: str, duracao_s: float, rapidez_m_s: float | None = None) -> dict:
    """Voo frontal, rumo fixo sorteado por semente. Os sorteios de cada semente são os mesmos em todas as condições (pareado)."""
    S, c = CFG["sensores"], CFG["condicoes"][condicao]
    v = MISSAO["velocidade_cruzeiro_m_s"] if rapidez_m_s is None else rapidez_m_s
    dt = S["passo_s"]
    T, B = int(round(duracao_s / dt)), len(ids)
    ruido, com = "giro" in c, S["comum"]
    g = S[c["giro"]] if ruido else {"passeio_graus_raiz_s": 0.0, "vies_graus_s": 0.0}
    sv = np.sqrt(com["fluxo_sigma_d_m"] ** 2 * v / dt + com["fluxo_piso_m_s"] ** 2) if ruido else 0.0
    H, rumo0 = np.zeros(B), np.zeros(B)
    giro, vf, vd, ok, ref = np.zeros((T, B)), np.zeros((T, B)), np.zeros((T, B)), np.ones((T, B), bool), np.full((T, B), np.nan)
    f, rf = S["falhas"], S["referencia"]
    n_ref = int(round(rf["periodo_s"] / dt))
    for j, sem in enumerate(ids):
        a = [np.random.default_rng([sem, k]) for k in range(6)]        # um gerador por fonte: mudar uma não desloca as outras
        H[j] = a[0].uniform(0, 360)
        rumo0[j] = H[j] + ruido * com["rumo_inicial_graus"] * a[1].standard_normal()
        giro[:, j] = g["vies_graus_s"] * a[1].standard_normal() + g["passeio_graus_raiz_s"] / np.sqrt(dt) * a[2].standard_normal(T)
        escala = 1.0 + ruido * com["escala_altura"] * a[1].standard_normal()
        n = a[3].standard_normal((T, 2)) * sv
        vf[:, j], vd[:, j] = v * escala + n[:, 0], n[:, 1]
        if c.get("referencia"):
            pers = np.sqrt(rf["fracao_persistente"]) * rf["rmse_graus"] * a[4].standard_normal()
            y = H[j] + pers + np.sqrt(1 - rf["fracao_persistente"]) * rf["rmse_graus"] * a[4].standard_normal(T)
            m = (np.arange(T) + 1) % n_ref == 0
            if c.get("falhas"):
                m &= _blocos(a[4], T, dt, f["referencia_disponivel"], f["bloco_referencia_s"])
                y = y + 180.0 * (a[4].random(T) < f["referencia_invertida"])       # ambiguidade de 180° da luz polarizada
            ref[m, j] = y[m]
        if c.get("falhas"):
            ok[:, j] = _blocos(a[5], T, dt, 1 - f["fluxo_perdido"], f["bloco_s"])
            esp = a[5].random(T) < f["fluxo_espurio"]
            mod, ang = a[5].uniform(0, MISSAO["velocidade_plena_m_s"], T), a[5].uniform(0, 2 * np.pi, T)
            vf[esp, j], vd[esp, j] = (mod * np.cos(ang))[esp], (mod * np.sin(ang))[esp]
    return {"ids": list(ids), "H": H, "rumo0": rumo0, "giro": giro, "vf": vf, "vd": vd, "ok": ok, "ref": ref, "v": v, "dt": dt, "comando": np.full(T, v),
            "esp": {"rumo0": ruido * com["rumo_inicial_graus"], "vies": g["vies_graus_s"], "passeio": g["passeio_graus_raiz_s"],
                    "ref": rf["rmse_graus"], "fluxo": sv}}


def filtro_rumo(voo: dict, porta: float | None = None) -> np.ndarray:
    """Kalman de 2 estados (rumo, viés do giroscópio), comum a todos os modelos. porta = teste de inovação (só no EKF robusto)."""
    dt, x = voo["dt"], voo["esp"]
    psi, b = voo["rumo0"].copy(), np.zeros(len(voo["H"]))
    p11, p12, p22 = np.full_like(b, x["rumo0"] ** 2), np.zeros_like(b), np.full_like(b, x["vies"] ** 2)
    out = np.empty_like(voo["giro"])
    for k in range(len(out)):
        psi = psi + dt * (voo["giro"][k] - b)
        p11, p12 = p11 - 2 * dt * p12 + dt ** 2 * p22 + x["passeio"] ** 2 * dt, p12 - dt * p22
        y = voo["ref"][k]
        m = np.isfinite(y)
        if m.any():
            ino = np.where(m, dobra(np.where(m, y, 0.0) - psi), 0.0)
            S = p11 + x["ref"] ** 2
            if porta is not None:
                m = m & (ino ** 2 / S <= porta)
            k1, k2 = np.where(m, p11 / S, 0.0), np.where(m, p12 / S, 0.0)
            psi, b = psi + k1 * ino, b + k2 * ino
            p11, p12, p22 = p11 * (1 - k1), p12 * (1 - k1), p22 - k2 * p12
        out[k] = psi
    return out


def fluxo_mantido(voo: dict) -> tuple:
    """Sem medida: repete a última válida (comum ao CX e à navegação convencional)."""
    T, B = voo["ok"].shape
    i = np.maximum.accumulate(np.where(voo["ok"], np.arange(T)[:, None], 0), axis=0)
    j = np.arange(B)[None]
    return voo["vf"][i, j], voo["vd"][i, j]


def fluxo_robusto(voo: dict, processo: float) -> tuple:
    """Kalman da velocidade no corpo (passeio aleatório) com teste de inovação. Parte da velocidade conhecida até a falha (GNSS) e
    recebe as mudanças de velocidade comandadas pelo piloto automático; sem isso rejeitaria uma parada real."""
    R, q = max(voo["esp"]["fluxo"], 1e-6) ** 2, processo ** 2 * voo["dt"]
    cmd = voo["comando"]
    x = np.stack([np.full(voo["vf"].shape[1], cmd[0]), np.zeros(voo["vf"].shape[1])])
    P = np.full(x.shape[1], R)
    out = np.empty((len(voo["vf"]), *x.shape))
    for k in range(len(out)):
        x[0] += cmd[k] - cmd[max(k - 1, 0)]
        P = P + q
        ino = np.stack([voo["vf"][k], voo["vd"][k]]) - x
        m = voo["ok"][k] & ((ino ** 2).sum(0) / (P + R) <= CFG["ekf"]["porta_qui2_2gl"])
        K = np.where(m, P / (P + R), 0.0)
        x, P = x + K * ino, P * (1 - K)
        out[k] = x
    return out[:, 0], out[:, 1]


# ------------------------------------------------------------------------------------------------ modelos -> velocidade no mundo (m/s, 1 s)
def _media(x, voo):
    n = int(round(1.0 / voo["dt"]))
    return x.reshape(len(x) // n, n, -1).mean(axis=1)


def navegacao(voo: dict, sg: float, robusto: bool = False, processo: float = 1.0) -> np.ndarray:
    psi = filtro_rumo(voo, CFG["ekf"]["porta_qui2_1gl"] if robusto else None)
    vf, vd = fluxo_robusto(voo, processo) if robusto else fluxo_mantido(voo)
    return _media((vf + 1j * sg * vd) * np.exp(1j * psi * GRAU), voo)


def circuito(voo: dict, rede: Rede, bloco_s: float = 20.0, dt: float | None = None) -> dict:
    """Fasor do hΔB (média de 1 s) com os sensores do voo gravado e o rumo do filtro comum."""
    psi, (vf, vd) = filtro_rumo(voo), fluxo_mantido(voo)
    vf, vd = vf / MISSAO["velocidade_plena_m_s"], vd / MISSAO["velocidade_plena_m_s"]
    rede.reinicia()
    n = int(round(bloco_s / voo["dt"]))
    ps = [rede.correr(psi[i:i + n], vf[i:i + n], vd[i:i + n], voo["dt"], 1.0, dt) for i in range(0, len(psi), n)]
    return {"z": np.concatenate([x["z"] for x in ps]), "saturacao": float(np.mean([x["saturacao"] for x in ps]))}


def ganho_retorno(z: np.ndarray, H: np.ndarray, v: float) -> float:
    """Um ganho real que minimiza o erro quadrático do vetor (z em regime, sensores ideais, sementes de calibração)."""
    alvo = v * np.exp(1j * H * GRAU)
    return float(np.real(np.vdot(z, alvo)) / np.real(np.vdot(z, z)))


# ------------------------------------------------------------------------------------------------ métricas
def _acum(x):
    return np.concatenate([[0.0], np.cumsum(x)])


def _em(c, t):
    i = min(int(t), len(c) - 2)
    return c[i] + (t - i) * (c[i + 1] - c[i])


def erro_vetor(vh: np.ndarray, H: float, dist: float, v: float) -> dict:
    """Malha aberta: vh = velocidade estimada (m/s, mundo, 1 s) desde a falha, no voo reto gravado. |deslocamento estimado − real|
    após `dist`, por 100 m."""
    D = _em(_acum(vh * np.exp(-1j * H * GRAU)), dist / v) / dist
    return {"erro_vetor": float(abs(D - 1) * 100), "direcao_graus": float(np.degrees(np.angle(D))), "razao_magnitude": float(abs(D))}


def _mais_perto(a, passo):
    """Menor distância à casa (origem) ao longo do segmento a -> a + passo."""
    m2 = np.abs(passo) ** 2
    c = np.clip(-np.real(a * np.conj(passo)) / np.where(m2 > 0, m2, 1.0), 0, 1)
    return np.abs(a + c * passo)


def malha_fechada(voo: dict, dist: float, modelo, psi: np.ndarray, folgas: list, deriva=0.0) -> dict:
    """Guiagem cinemática: a aeronave aponta para onde a própria estimativa diz que está a casa. modelo(rumo_estimado, k0, k1) ->
    velocidade estimada média no intervalo de amostras. O erro do rumo (psi − H) não depende da trajetória, porque o filtro é linear e o
    giroscópio não tem erro de escala; por isso vem do voo gravado. Casa na origem; a posição na falha é conhecida (GNSS até ali).
    Entrada e distância final valem até o instante EXATO do limite de energia (f·dist/v), interpolado dentro da amostra dos sensores.
    deriva = deslocamento estimado acumulado enquanto paira, [instantes, voos] (pairar) ou 0: a permanência exige TODOS dentro de R."""
    dt, v, R = voo["dt"], voo["v"], MISSAO["raio_recuperacao_R_m"] + 1e-6           # 1e-6 m: só arredondamento
    n, k = int(round(MISSAO["passo_guiagem_s"] / dt)), int(round(MISSAO["acomodacao_s"] / dt))
    B, T = len(voo["H"]), dist / v
    err = psi - voo["H"]
    u = np.exp(1j * voo["H"] * GRAU)
    pos, resto = -dist * u, dist * u
    t, chegou, perto = 0.0, np.full(B, np.inf), np.full(B, dist, float)
    foto = {}
    while len(foto) < len(folgas):
        voando = ~np.isfinite(chegou)
        rumo = np.degrees(np.angle(resto))
        trechos = np.where(voando, v * dt * np.exp(1j * (rumo - err[k:k + n]) * GRAU), 0.0)
        for i, passo in enumerate(trechos):
            for f in folgas:
                if f not in foto and f * T <= t + (i + 1) * dt + 1e-9:
                    ate = passo * np.clip((f * T - t - i * dt) / dt, 0.0, 1.0)      # só o trecho voado até o limite
                    foto[f] = (pos + ate, np.minimum(perto, _mais_perto(pos, ate)))
            perto, pos = np.minimum(perto, _mais_perto(pos, passo)), pos + passo
        if voando.any():
            vh = modelo(rumo, k, k + n)
            resto = np.where(voando, resto - vh * n * dt, resto)
            chegou = np.where(voando & (np.abs(resto) <= MISSAO["chegada_m"]), t + n * dt, chegou)
        t, k = t + n * dt, k + n
    out = {}
    for f, (q, m) in foto.items():
        fim = (chegou <= f * T + 1e-9) & (np.abs(q) <= R)
        out |= {f"menor_distancia_{f}": m, f"entrou_{f}": m <= R, f"distancia_final_{f}": np.abs(q), f"parou_{f}": fim,
                f"permaneceu_{f}": fim & (np.abs(q - np.atleast_2d(deriva)) <= R).all(axis=0)}
    return out


# ------------------------------------------------------------------------------------------------ montagem
def montar(conjunto: str, nivel: str, fracao: float) -> tuple:
    """(config, circuito, parâmetros de interface, ganho em m/s calibrado em voo reto limpo nas sementes de calibração)."""
    cfg = h.config_conjunto(conjunto)
    circ = h.carregar_nivel(conjunto, nivel, cfg)
    q = ponto_operacao(circ, h.parametros_nivel(conjunto, nivel, cfg), cfg, fracao)
    H = gravar_voos(sementes("calibracao"), "C0", 1.0)["H"]
    v = MISSAO["velocidade_cruzeiro_m_s"]
    z = regime(circ, q, cfg, H, v / MISSAO["velocidade_plena_m_s"])
    return cfg, circ, q, ganho_retorno(z, H, v), z, H


def duracao_voo(dist: float) -> float:
    return MISSAO["acomodacao_s"] + float(np.ceil(MISSAO["folga_energia"] * dist / MISSAO["velocidade_cruzeiro_m_s"])) + 2.0


def tabela(vh: np.ndarray, voo: dict, distancias: list, fechada=None, **rotulos) -> pd.DataFrame:
    """fechada(dist) -> dict de vetores por voo (malha_fechada); None = só o erro do vetor."""
    n, dfs = int(MISSAO["acomodacao_s"]), []
    for x in distancias:
        df = pd.DataFrame([{**rotulos, "semente": s, "rumo": voo["H"][j], "distancia_m": x, **erro_vetor(vh[n:, j], voo["H"][j], x, voo["v"])}
                           for j, s in enumerate(voo["ids"])])
        dfs.append(df if fechada is None else df.assign(**fechada(x)))
    return pd.concat(dfs)


def guiar_circuito(voo: dict, rede: Rede, g: float, dist: float, deriva=0.0, dt: float | None = None) -> dict:
    psi, (vf, vd) = filtro_rumo(voo), fluxo_mantido(voo)
    vf, vd = vf / MISSAO["velocidade_plena_m_s"], vd / MISSAO["velocidade_plena_m_s"]
    n = int(round(MISSAO["acomodacao_s"] / voo["dt"]))
    rede.reinicia()
    rede.correr(psi[:n], vf[:n], vd[:n], voo["dt"], MISSAO["acomodacao_s"], dt)

    def modelo(rumo, a, b):
        return g * rede.correr(np.tile(rumo, (b - a, 1)), vf[a:b], vd[a:b], voo["dt"], (b - a) * voo["dt"], dt)["z"][0]
    return malha_fechada(voo, dist, modelo, psi, FOLGAS, deriva)


def guiar_navegacao(voo: dict, dist: float, robusto: bool, processo: float, deriva=0.0) -> dict:
    psi = filtro_rumo(voo, CFG["ekf"]["porta_qui2_1gl"] if robusto else None)
    vf, vd = fluxo_robusto(voo, processo) if robusto else fluxo_mantido(voo)
    return malha_fechada(voo, dist, lambda rumo, a, b: (vf[a:b] + 1j * vd[a:b]).mean(axis=0) * np.exp(1j * rumo * GRAU), psi, FOLGAS, deriva)


def pairar(ids: list, cond: str, estimador) -> np.ndarray:
    """Deslocamento estimado ACUMULADO a cada 1 s [pairar_s, voos] com velocidade real zero, logo depois de 10 s de cruzeiro (inclui o
    resto do transiente). Como R é convexo, estar dentro nos dois extremos de cada segundo garante o segmento entre eles."""
    a, b = gravar_voos(ids, cond, 10.0), gravar_voos([i + 100000 for i in ids], cond, MISSAO["pairar_s"], 0.0)
    b["H"], b["rumo0"] = a["H"], a["rumo0"]
    voo = {**a, **{k: np.concatenate([a[k], b[k]]) for k in ("giro", "vf", "vd", "ok", "comando")}}
    voo["ref"] = np.full_like(voo["giro"], np.nan)                # rumo congelado: só interessa a deriva de posição
    return np.cumsum(estimador(voo)[10:], axis=0)


def avaliar_circuito(tarefa: tuple) -> dict:
    conjunto, nivel, fracao, ids, conds, distancias, dt = tarefa
    if nivel == "D" and CFG["status"] != "congelado":
        raise PermissionError("D só roda depois do congelamento aprovado pelo autor")
    t0 = time.time()
    cfg, circ, q, g, _, _ = montar(conjunto, nivel, fracao)
    rede, dfs, sat, custo = Rede(circ, q, cfg), [], {}, 0.0
    for c in conds:
        voo = gravar_voos(ids, c, duracao_voo(max(distancias)))
        t1 = time.time()
        if c == "C0":                                             # entradas constantes: regime repetido
            curto = {**voo, **{k: voo[k][:80] for k in ("giro", "vf", "vd", "ok", "ref")}}
            r = circuito(curto, rede, dt=dt)
            z = np.concatenate([r["z"], np.repeat(r["z"][-1:], int(round(len(voo["giro"]) * voo["dt"])) - 8, axis=0)])
        else:
            r = circuito(voo, rede, dt=dt)
            z = r["z"]
            custo += (time.time() - t1) / (len(voo["giro"]) * voo["dt"])
        sat[c] = r["saturacao"]
        der = pairar(ids, c, lambda x: g * circuito(x, rede, dt=dt)["z"])
        rot = {"conjunto": conjunto, "modelo": nivel, "condicao": c}
        dfs.append(tabela(g * z, voo, distancias, lambda x, v=voo, a=der: guiar_circuito(v, rede, g, x, a, dt), decodificador="ganho", **rot))
        psi, (vf, vd) = _media(np.ones_like(voo["vf"]), voo), fluxo_mantido(voo)       # híbrido: direção do CX, rapidez do sensor
        rap = np.abs(_media(vf + 1j * vd, voo)) * psi
        dfs.append(tabela(e.fasor(z) * rap, voo, distancias, decodificador="hibrido", **rot))
    return {"df": pd.concat(dfs), "info": {"conjunto": conjunto, "nivel": nivel, "fracao_tonica": fracao, "ganho": g, "saturacao": sat,
            "parametros": {k: float(v) for k, v in q.items()}, "s_por_s_simulado_por_condicao": custo / max(1, len([c for c in conds if c != "C0"])),
            "duracao_s": time.time() - t0}}


def avaliar_navegacao(ids: list, conds: list, distancias: list, processo: float) -> pd.DataFrame:
    dfs = []
    for c in conds:
        voo = gravar_voos(ids, c, duracao_voo(max(distancias)))
        for nome, rob in (("convencional", False), ("ekf_robusto", True)):
            f = lambda x, rob=rob: navegacao(x, 1.0, rob, processo)  # noqa: E731  (voo frontal: o sinal lateral não importa)
            der = pairar(ids, c, f)
            dfs.append(tabela(f(voo), voo, distancias, lambda x, v=voo, r=rob, a=der: guiar_navegacao(v, x, r, processo, a),
                              conjunto="-", modelo=nome, condicao=c, decodificador="direto"))
    return pd.concat(dfs)


def calibrar_ekf() -> tuple:
    """Um parâmetro (ruído de processo da velocidade), pelo erro médio a 2 km em C4, nas sementes de calibração."""
    dist = MISSAO["distancia_decisao_m"]
    voo = gravar_voos(sementes("calibracao"), "C4", duracao_voo(dist))
    erros = {q: float(tabela(navegacao(voo, 1.0, True, q), voo, [dist])["erro_vetor"].mean()) for q in CFG["ekf"]["grade_processo_m_s_raiz_s"]}
    return min(erros, key=erros.get), erros


# ------------------------------------------------------------------------------------------------ decisão
def wilson_inferior(k: int, n: int, conf: float = 0.95) -> float:
    z = scipy.stats.norm.ppf(0.5 + conf / 2)
    p = k / n
    return float((p + z ** 2 / (2 * n) - z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2))) / (1 + z ** 2 / n))


def diferenca(df: pd.DataFrame, conjunto: str, a: str, b: str, cond: str) -> dict:
    """Erro de a menos erro de b, pareado por voo, a 2 km, IC 95% por bootstrap sobre voos."""
    x = df[(df["condicao"] == cond) & (df["distancia_m"] == MISSAO["distancia_decisao_m"]) & df["decodificador"].isin(["ganho", "direto"])]
    p = {m: x[(x["modelo"] == m) & x["conjunto"].isin([conjunto, "-"])].set_index("semente")["erro_vetor"] for m in (a, b)}
    dif = (p[a] - p[b]).to_numpy()
    if len(dif) != len(p[a]) or np.isnan(dif).any():
        raise ValueError("pares incompletos")
    rng = np.random.default_rng(CFG["decisao"]["semente_bootstrap"])
    m = dif[rng.integers(0, len(dif), (CFG["decisao"]["bootstrap"], len(dif)))].mean(axis=1)
    return {"media": float(dif.mean()), "ic95": [float(q) for q in np.quantile(m, [0.025, 0.975])]}


def veredito_comparacao(ics: list, margem: float) -> str:
    """Conjunção nos dois conectomas; `pior` = o primeiro modelo erra mais."""
    if all(b < 0 for _, b in ics):
        return "melhor"
    if all(a > 0 for a, _ in ics):
        return "pior"
    if all(a >= -margem and b <= margem for a, b in ics):
        return "equivalente"
    return "inconclusiva"


def decidir(df: pd.DataFrame) -> dict:
    dc, margem = CFG["decisao"], CFG["decisao"]["margem_m_por_100m"]
    e1, out = dc["E1_viabilidade"], {}
    x = df[(df["condicao"] == e1["condicao"]) & (df["distancia_m"] == MISSAO["distancia_decisao_m"]) & (df["decodificador"] == "ganho")]
    via = {}
    for m in CFG["niveis"]:
        via[m] = {}
        for cj in CFG["conjuntos"]:
            y = x[(x["modelo"] == m) & (x["conjunto"] == cj)]["erro_vetor"] <= MISSAO["limite_m_por_100m"]
            li = wilson_inferior(int(y.sum()), len(y), e1["confianca"])
            via[m][cj] = {"fracao": float(y.mean()), "ic_inferior": li, "cumpre": bool(li >= e1["fracao_min"])}
    out["E1_viabilidade_A"] = {"decisao": "sustentada" if all(v["cumpre"] for v in via["A"].values()) else "nao_sustentada", "por_nivel": via}
    dif = {cj: diferenca(df, cj, "A", "convencional", "C1") for cj in CFG["conjuntos"]}
    out["E2_A_nao_inferior_convencional"] = {"decisao": "sustentada" if all(v["ic95"][1] <= margem for v in dif.values()) else "nao_sustentada", "diferenca": dif}
    for nome, a, b in (("E3_fiacao_D_menos_B", "D", "B"), ("E4_fases_B_menos_A", "B", "A")):
        dif = {cj: diferenca(df, cj, a, b, "C0") for cj in CFG["conjuntos"]}
        out[nome] = {"decisao": veredito_comparacao([v["ic95"] for v in dif.values()], margem), "diferenca": dif}
    return out


# ------------------------------------------------------------------------------------------------ portão e final
def _fracao(tarefa):
    cj, nivel, fr = tarefa
    cfg, circ, q, g, z, H = montar(cj, nivel, fr)
    er = np.abs(g * z / (MISSAO["velocidade_cruzeiro_m_s"] * np.exp(1j * H * GRAU)) - 1) * 100
    return {"conjunto": cj, "nivel": nivel, "fracao": fr, "convergiu": q["_convergiu"], "erro": float(er.mean()), "erro_max": float(er.max()),
            "dentro": float((er <= MISSAO["limite_m_por_100m"]).mean())}


def _controles(tarefa):
    """dt/2, controle negativo e guiagem dinâmica × estática, nas sementes do portão."""
    cj, nivel, fr = tarefa
    cfg, circ, q, g, _, _ = montar(cj, nivel, fr)
    v = MISSAO["velocidade_cruzeiro_m_s"]
    H = gravar_voos(sementes("portao"), "C0", 1.0)["H"]
    X, r, vp = np.tile(H, (6, 1)), v / MISSAO["velocidade_plena_m_s"], v * np.exp(1j * H * GRAU)
    rede = Rede(circ, q, cfg)
    er = np.abs(g * rede.correr(X, np.full_like(X, r), 0 * X, 1.0, 1.0)["z"][-1] / vp - 1) * 100
    # passo de integração: em regime o ponto fixo não depende de dt; por isso a conferência usa os sensores com ruído e falhas (C4)
    cd = CFG["portao"]["dt_metade_distancia_m"]
    vr = gravar_voos(sementes("portao"), "C4", duracao_voo(cd))
    ed = [tabela(g * circuito(vr, rede, dt=dt)["z"], vr, [cd])["erro_vetor"].to_numpy() for dt in (None, SIM["dt_s"] / 2)]
    rede_ok = Rede(circ, q, cfg)
    rede.L = rede.L[:, np.random.default_rng(CFG["sementes"]["portao"]["inicio"]).permutation(rede.L.shape[1])]
    rede.reinicia()
    zp = rede.correr(X, np.full_like(X, r), 0 * X, 1.0, 1.0)["z"][-1]
    Hc = gravar_voos(sementes("calibracao"), "C0", 1.0)["H"]
    rede.reinicia()
    zc = rede.correr(np.tile(Hc, (6, 1)), np.full((6, len(Hc)), r), np.zeros((6, len(Hc))), 1.0, 1.0)["z"][-1]
    neg = np.abs(ganho_retorno(zc, Hc, v) * zp / vp - 1) * 100            # o ganho do controle negativo também é recalibrado
    # guiagem com o circuito dinâmico × guiagem com a tabela estática rumo -> velocidade estimada do mesmo circuito
    grade = np.arange(0.0, 361.0, CFG["portao"]["guiagem_tabela_graus"])
    zg = g * regime(circ, q, cfg, grade[:-1], r)
    zg = np.append(zg, zg[0])
    dist = MISSAO["distancia_decisao_m"]
    voo = gravar_voos(sementes("portao"), "C0", duracao_voo(dist))
    k = f"distancia_final_{FOLGAS[0]}"
    fim = [guiar_circuito(voo, rede_ok, g, dist)[k], malha_fechada(
        voo, dist, lambda x, a, b: np.interp(x % 360, grade, zg.real) + 1j * np.interp(x % 360, grade, zg.imag), filtro_rumo(voo), FOLGAS)[k]]
    dg = np.abs(fim[0] - fim[1])
    return {"conjunto": cj, "nivel": nivel, "erro": float(er.mean()), "dentro": float((er <= MISSAO["limite_m_por_100m"]).mean()),
            "dt_metade_dif_max": float(np.abs(ed[0] - ed[1]).max()),
            "negativo_dentro": float((neg <= MISSAO["limite_m_por_100m"]).mean()), "guiagem_dif_max_m": float(dg.max())}


def _meta(inicio) -> dict:
    ent = [ARQ, Path(__file__), RAIZ / "src/camada2/erro_distancia_diagnostico.py", RAIZ / "src/camada2/h2_substrato.py", h.ARQ_CFG, RAIZ / "config/h3.yaml",
           RAIZ / "config/simulador.yaml", RAIZ / "config/etapa3.yaml"]
    for c in CFG["conjuntos"]:
        cfg = h.config_conjunto(c)
        ent += [RAIZ / "config" / f"{c}.yaml", RAIZ / "data/processed" / cfg["circuito"] / "arestas.csv", RAIZ / "data/processed" / cfg["pasta_fases"] / "fases_fb.csv"]
    return {"gerado_em": inicio.isoformat(), "duracao_s": (datetime.now(timezone.utc) - inicio).total_seconds(), "commit_git": commit_git(),
            "plataforma": {"sistema": platform.platform(), "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                           "omp": os.environ.get("OMP_NUM_THREADS")},
            "config": CFG, "sha256": {str(f.relative_to(RAIZ)): hashlib.sha256(f.read_bytes()).hexdigest() for f in ent}}


def _gravar(nome: str, x: dict):
    SAIDA.mkdir(parents=True, exist_ok=True)
    (SAIDA / nome).write_text(json.dumps(x, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


def portao(processos: int) -> dict:
    inicio, c, dist = datetime.now(timezone.utc), CFG["portao"], MISSAO["distancia_decisao_m"]
    with ProcessPoolExecutor(processos) as ex:
        fr = list(ex.map(_fracao, [(cj, n, f) for n in "BA" for cj in CFG["conjuntos"] for f in CFG["interface"]["grade_fracao_tonica"]]))
        t = pd.DataFrame(fr)
        ok = t.groupby("fracao")["convergiu"].min() == 1
        media = t.groupby("fracao")["erro"].mean()[ok]
        escolhida = float(media.idxmin())
        ctr = list(ex.map(_controles, [(cj, n, escolhida) for n in "BA" for cj in CFG["conjuntos"]]))
        processo, grade_ekf = calibrar_ekf()
        nav = avaliar_navegacao(sementes("portao"), list(CFG["condicoes"]), [dist], processo)
        circ = list(ex.map(avaliar_circuito, [(cj, n, escolhida, sementes("portao"), list(CFG["condicoes"]), [dist], None) for n in "BA" for cj in CFG["conjuntos"]]))
    df = pd.concat([nav, *[x["df"] for x in circ]])
    erro = df[df["decodificador"] != "hibrido"].groupby(["modelo", "conjunto", "condicao"])["erro_vetor"].mean()
    a = [x for x in ctr if x["nivel"] == "A"]
    crit = {"convencional_exata_c0": bool(erro["convencional", "-", "C0"] <= c["igualdade_convencional_c0"]),
            "A_dentro_do_limite_c0": all(x["dentro"] == 1.0 for x in a),
            "controle_negativo_reprova": all(x["negativo_dentro"] <= c["controle_negativo_fracao_max"] for x in a),
            "dt_metade": all(x["dt_metade_dif_max"] <= c["dt_metade_max_m_por_100m"] for x in ctr),
            "guiagem_dinamica_igual_estatica": all(x["guiagem_dif_max_m"] <= c["guiagem_dif_max_m"] for x in a),
            "convencional_chega_c0": bool(df[(df["modelo"] == "convencional") & (df["condicao"] == "C0")][f"distancia_final_{FOLGAS[0]}"].max() <= MISSAO["chegada_m"]),
            "ekf_melhor_com_falhas": bool(erro["ekf_robusto", "-", "C4"] < erro["convencional", "-", "C4"])}
    r = {"metadados": _meta(inicio), "passou": all(crit.values()), "criterios": crit, "fracao_tonica": escolhida, "varredura": fr, "controles": ctr,
         "ekf": {"processo": processo, "grade": grade_ekf}, "circuitos": [x["info"] for x in circ]}
    _gravar("portao.json", r)
    df.to_csv(SAIDA / "portao_voos.csv", index=False)
    return r


def exigir_congelamento():
    if CFG["status"] != "congelado":
        raise PermissionError(f"status = {CFG['status']}: a avaliação final exige congelamento aprovado pelo autor")
    r = json.loads((SAIDA / "portao.json").read_text(encoding="utf-8"))
    if not r["passou"]:
        raise PermissionError("o portão não passou")
    if CFG["interface"]["fracao_tonica"] != r["fracao_tonica"]:
        raise PermissionError("interface.fracao_tonica difere da escolhida no portão")
    return r


def _secundaria(tarefa):
    """Trajetórias da H2 com sensores ideais: mesmo ponto de operação e mesmo ganho do voo reto."""
    cj, nivel, fr = tarefa
    cfg, circ, q, g, _, _ = montar(cj, nivel, fr)
    s = e.simular(circ, q, {k: h.trajetoria(k, cfg) for k in sementes("secundaria_h2")}, cfg)
    g1 = g / MISSAO["velocidade_plena_m_s"]
    return e.erro_retorno(s, lambda x: g1 * x["z"], h.CFG["trajetorias"]["antes_s"]).assign(conjunto=cj, modelo=nivel)


def final(processos: int) -> dict:
    p = exigir_congelamento()
    if (SAIDA / "decisao.json").exists():
        raise FileExistsError("a avaliação final já rodou")
    inicio, fr, ids, conds = datetime.now(timezone.utc), p["fracao_tonica"], sementes("final"), list(CFG["condicoes"])
    pares = [(cj, n) for n in "DBA" for cj in CFG["conjuntos"]]
    with ProcessPoolExecutor(processos) as ex:
        fut = [ex.submit(avaliar_circuito, (cj, n, fr, ids, conds, MISSAO["distancias_m"], None)) for cj, n in pares]
        sens = [ex.submit(avaliar_circuito, (cj, n, 1.0, ids, ["C0"], MISSAO["distancias_m"], None)) for cj, n in pares]
        sec = [ex.submit(_secundaria, (cj, n, fr)) for cj, n in pares]
        nav = avaliar_navegacao(ids, conds, MISSAO["distancias_m"], p["ekf"]["processo"])
        circ = [f.result() for f in fut]
        SAIDA.mkdir(parents=True, exist_ok=True)
        df = pd.concat([nav, *[x["df"] for x in circ]])
        df.to_csv(SAIDA / "voos.csv.gz", index=False)
        pd.concat([f.result()["df"] for f in sens]).to_csv(SAIDA / "sensibilidade_sem_corte.csv.gz", index=False)
        pd.concat([f.result() for f in sec]).to_csv(SAIDA / "secundaria_h2.csv", index=False)
    r = {"metadados": _meta(inicio), "decisao": decidir(df), "circuitos": [x["info"] for x in circ]}
    _gravar("decisao.json", r)
    return r


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("acao", choices=["portao", "final"])
    ap.add_argument("--processos", type=int, default=4)
    a = ap.parse_args()
    r = {"portao": portao, "final": final}[a.acao](a.processos)
    print(json.dumps({k: v for k, v in r.items() if k in ("passou", "criterios", "fracao_tonica", "decisao")}, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
