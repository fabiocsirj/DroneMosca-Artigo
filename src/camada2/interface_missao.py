"""Missão contínua: voo, desaceleração, parada e permanência em UMA simulação, com o estado do circuito e do filtro preservado.

A avaliação anterior parava instantaneamente na chegada e media a permanência numa simulação de parada à parte (rr.pairar). Aqui a aeronave
desacelera, trava o rumo perto da casa e corrige a posição pela própria estimativa, também de lado e para trás. Engenharia declarada: lei de
aproximação em config/interface_soma.yaml -> missao_continua. O comando de velocidade continua sendo cumprido sem erro, como nos PRs #76 e #83.
"""
import numpy as np

import filtragem_equivalente as fe
import interface_soma as I
import retorno_reto as rr

GRAU, MISSAO = np.pi / 180.0, rr.MISSAO


def componentes(ids: list, cond: str, dur: float) -> dict:
    """Os mesmos sorteios de rr.gravar_voos, separados da velocidade: com 12 m/s constantes o fluxo é idêntico (tests/test_interface_missao.py)."""
    voo = {**rr.gravar_voos(ids, cond, dur), "condicao": cond}
    S, c, dt, (T, B) = rr.CFG["sensores"], rr.CFG["condicoes"][cond], voo["dt"], voo["vf"].shape
    f, com, ruido = S["falhas"], S["comum"], "giro" in c
    esc, n, esp, falso = np.ones(B), np.zeros((T, B, 2)), np.zeros((T, B), bool), np.zeros((T, B), complex)
    for j, s in enumerate(ids):
        g1 = np.random.default_rng([s, 1])
        g1.standard_normal(2)                                      # rumo inicial e viés do giroscópio, já em voo["rumo0"] e voo["giro"]
        esc[j] = 1.0 + ruido * com["escala_altura"] * g1.standard_normal()
        n[:, j] = ruido * np.random.default_rng([s, 3]).standard_normal((T, 2))
        if c.get("falhas"):
            g5 = np.random.default_rng([s, 5])
            rr._blocos(g5, T, dt, 1 - f["fluxo_perdido"], f["bloco_s"])
            esp[:, j] = g5.random(T) < f["fluxo_espurio"]
            mod, ang = g5.uniform(0, MISSAO["velocidade_plena_m_s"], T), g5.uniform(0, 2 * np.pi, T)
            falso[:, j] = mod * np.cos(ang) + 1j * mod * np.sin(ang)
    return {"voo": voo, "escala": esc, "n": n, "espurio": esp, "falso": falso, "ruido": ruido}


def fluxo(c: dict, k: int, vf: np.ndarray, vd: np.ndarray) -> tuple:
    """Leitura do fluxo óptico na amostra k para a velocidade real no corpo."""
    com = rr.CFG["sensores"]["comum"]
    sv = np.sqrt(com["fluxo_sigma_d_m"] ** 2 * np.hypot(vf, vd) / c["voo"]["dt"] + com["fluxo_piso_m_s"] ** 2) if c["ruido"] else 0.0
    a, b = vf * c["escala"] + c["n"][k, :, 0] * sv, vd * c["escala"] + c["n"][k, :, 1] * sv
    e = c["espurio"][k]
    return np.where(e, c["falso"][k].real, a), np.where(e, c["falso"][k].imag, b)


class FiltroVelocidade:
    """Filtro do PR #83, amostra a amostra e com o comando nos dois eixos do corpo. No voo gravado é idêntico a fe.filtrar."""

    def __init__(self, voo: dict, filtro: str, processo: float):
        self.rob = fe.CFG["filtros"][filtro]["velocidade_robusta"]
        B = len(voo["H"])
        self.R, self.q = max(voo["esp"]["fluxo"], 1e-6) ** 2, processo ** 2 * voo["dt"]
        self.x, self.P, self.cmd = np.stack([np.full(B, voo["comando"][0]), np.zeros(B)]), None, None
        self.P = np.full(B, self.R)

    def passo(self, vf, vd, ok, cmd) -> np.ndarray:
        y = np.stack([vf, vd])
        if not self.rob:
            self.x = np.where(ok, y, self.x)
            return self.x
        self.x = self.x + (0.0 if self.cmd is None else cmd - self.cmd)
        self.cmd, self.P = cmd, self.P + self.q
        ino = y - self.x
        m = ok & ((ino ** 2).sum(0) / (self.P + self.R) <= rr.CFG["ekf"]["porta_qui2_2gl"])
        K = np.where(m, self.P / (self.P + self.R), 0.0)
        self.x, self.P = self.x + K * ino, self.P * (1 - K)
        return self.x


def duracao(dist: float) -> float:
    return MISSAO["acomodacao_s"] + float(np.ceil(MISSAO["folga_energia"] * dist / MISSAO["velocidade_cruzeiro_m_s"])) + MISSAO["pairar_s"] + 1.0


def voar(modelo, c: dict, filtro: str, processo: float, dist: float, sg: float, historia: bool = False) -> dict:
    """modelo: arquitetura com iniciar/trecho (filtragem_equivalente). Posição real e estimada relativas à casa, a cada amostra."""
    voo, L = c["voo"], I.CFG["missao_continua"]
    dt, v, R, acel = voo["dt"], voo["v"], MISSAO["raio_recuperacao_R_m"] + 1e-6, L["aceleracao_m_s2"]
    n, k = int(round(MISSAO["passo_guiagem_s"] / dt)), int(round(MISSAO["acomodacao_s"] / dt))
    psi = rr.filtro_rumo(voo, rr.CFG["ekf"]["porta_qui2_1gl"] if fe.CFG["filtros"][filtro]["porta_rumo"] else None)
    err, B, T = psi - voo["H"], len(voo["H"]), dist / v
    fv = FiltroVelocidade(voo, filtro, processo)
    vf0, vd0 = np.full(B, v), np.zeros(B)
    ini = np.array([fv.passo(*fluxo(c, i, vf0, vd0), voo["ok"][i], np.stack([vf0, vd0])) for i in range(k)])
    modelo.iniciar({"psi": psi[:k], "vf": ini[:, 0], "vd": ini[:, 1], "dt": dt}, k)
    u = np.exp(1j * voo["H"] * GRAU)
    pos, resto, cmd = -dist * u, dist * u, np.full(B, v, complex)              # cmd: velocidade no corpo, frente + i·(esquerda ou direita, conforme sg)
    travado, rumo, chegou, t = np.zeros(B, bool), voo["H"].copy(), np.full(B, np.inf), 0.0
    P, E, limite = [pos], [resto], max(rr.FOLGAS) * T
    while True:
        d = np.abs(resto)
        travado |= d <= v ** 2 / (2 * acel)
        rumo = np.where(travado, rumo, np.angle(resto) / GRAU)
        alvo = resto / np.maximum(d, 1e-9) * np.minimum(np.minimum(v, np.sqrt(2 * acel * d)), L["ganho_posicao_por_s"] * d) * np.exp(-1j * rumo * GRAU)
        s = np.empty((n, 2, B))
        for i in range(n):
            x = alvo - cmd
            cmd = cmd + x * np.minimum(1.0, acel * dt / np.maximum(np.abs(x), 1e-12))
            pos = pos + cmd * np.exp(1j * (rumo - err[k + i]) * GRAU) * dt
            P.append(pos)
            a, b = cmd.real, sg * cmd.imag
            s[i] = fv.passo(*fluxo(c, k + i, a, b), voo["ok"][k + i], np.stack([a, b]))
        resto = resto - modelo.trecho(rumo, s[:, 0], s[:, 1], dt) * n * dt
        E.append(resto)
        t, k = t + n * dt, k + n
        chegou = np.where(~np.isfinite(chegou) & (np.abs(resto) <= MISSAO["chegada_m"]), t, chegou)
        uteis = chegou[chegou <= limite + 1e-9]
        if t >= limite and (len(uteis) == 0 or t >= uteis.max() + MISSAO["pairar_s"] - 1e-9):
            break
    P = np.array(P)
    ts, dist_ = np.arange(len(P)) * dt, np.abs(P)
    out = {"chegada_s": chegou}
    ic = np.clip(np.round(np.where(np.isfinite(chegou), chegou, 0) / dt).astype(int), 0, len(P) - 1)
    m = int(round(MISSAO["pairar_s"] / dt))
    jan = np.stack([dist_[np.clip(ic[j] + np.arange(m + 1), 0, len(P) - 1), j] for j in range(B)], axis=1)
    out |= {"distancia_na_chegada_m": np.where(np.isfinite(chegou), jan[0], np.nan), "distancia_max_parada_m": np.where(np.isfinite(chegou), jan.max(0), np.nan),
            "deslocamento_parada_m": np.where(np.isfinite(chegou), np.abs(P[np.clip(ic + m, 0, len(P) - 1), np.arange(B)] - P[ic, np.arange(B)]), np.nan)}
    for f in rr.FOLGAS:
        q = int(np.floor(f * T / dt + 1e-9))                       # amostras inteiras dentro da energia; a fração final é interpolada
        ult = P[q] + (P[q + 1] - P[q]) * (f * T / dt - q)
        S = np.concatenate([P[:q + 1], ult[None]])
        perto = np.stack([rr._mais_perto(a, b - a) for a, b in zip(S, S[1:])])
        entrou, parou = perto.min(0) <= R, (chegou <= f * T + 1e-9) & (jan[0] <= R)
        i_ent = np.argmax(perto <= R, axis=0)
        out |= {f"entrou_{f}": entrou, f"menor_distancia_{f}": perto.min(0), f"sobra_ao_entrar_s_{f}": np.where(entrou, f * T - ts[i_ent], np.nan),
                f"parou_{f}": parou, f"permaneceu_{f}": parou & (jan <= R).all(0)}
    return out | ({"pos": P, "resto": np.array(E)} if historia else {})
