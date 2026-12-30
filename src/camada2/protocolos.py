"""Camada 2, sub-etapa 2.4: protocolos e métricas do anel da bússola.

Leitura do pico (decodificador de ENGENHARIA declarado): ajuste senoidal por mínimos quadrados
nos neurônios de leitura, r_i ≈ c0 + A cos(fase_i - phi). Leva em conta a amostragem desigual das
fases (o vetor populacional simples enviesava a leitura) e ignora a atividade uniforme (c0).
  fase do pico = phi ;  força do pico = A (amplitude da senoide, em unidades de taxa)
validar_leitura_e_pista() mede o erro da leitura em picos sintéticos e a soma da pista por ângulo.

P1 persistência: pista nos EPG por um tempo, depois escuro (entrada zero).
P2 rotação: com o pico formado, entrada assimétrica nos PEN de cada lado da PB.
"""

import copy

import numpy as np
from scipy.special import i0e

from circuito import CONFIG_SIM, Circuito
from modelo_taxa import simular


def conjunto(cfg: dict, nome: str) -> dict:
    """Cópia da configuração com os ângulos/omegas do conjunto "calibracao" ou "avaliacao"."""
    if nome not in ("calibracao", "avaliacao"):
        raise ValueError(f"conjunto desconhecido: {nome}")
    c = copy.deepcopy(cfg)
    c["persistencia"]["angulos_graus"] = c["persistencia"][f"angulos_{nome}_graus"]
    c["rotacao"]["omegas"] = c["rotacao"][f"omegas_{nome}"]
    c["rotacao"]["angulo_inicial_graus"] = c["rotacao"][f"angulo_inicial_{nome}_graus"]
    c["conjunto"] = nome
    return c


def ler_pico(circ: Circuito, r: np.ndarray, idx_leitura: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Devolve (fase do pico em graus, força do pico) para cada instante de r [tempo, neurônio]."""
    fase = np.radians(circ.neuronios["fase"].to_numpy()[idx_leitura])
    P = np.linalg.pinv(np.c_[np.ones_like(fase), np.cos(fase), np.sin(fase)])
    co = r[:, idx_leitura] @ P.T
    return np.degrees(np.arctan2(co[:, 2], co[:, 1])), np.hypot(co[:, 1], co[:, 2])


def diferenca_angular(a, b):
    return (np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0


def vetor_pista(circ: Circuito, angulo_graus: float, cfg_pista: dict) -> np.ndarray:
    """Gaussiana circular (von Mises com kappa = 1/sigma^2) nos neurônios da pista.

    soma_constante (controle de ENGENHARIA declarado): reescala para que a entrada total seja a
    mesma em qualquer ângulo, = amplitude * N * i0e(kappa) (o total esperado com fases uniformes).
    Sem isso, fases desiguais fazem a pista injetar mais em umas direções que em outras."""
    idx = circ.indices(cfg_pista["tipos"])
    kappa = 1.0 / np.radians(cfg_pista["largura_graus"]) ** 2
    d = np.radians(diferenca_angular(circ.neuronios["fase"].to_numpy()[idx], angulo_graus))
    v = cfg_pista["amplitude"] * np.exp(kappa * (np.cos(d) - 1.0))
    if cfg_pista["soma_constante"]:
        v *= cfg_pista["amplitude"] * len(idx) * i0e(kappa) / v.sum()
    I = np.zeros(circ.n)
    I[idx] = v
    return I


def validar_leitura_e_pista(circ: Circuito, cfg: dict) -> dict:
    """Sem dinâmica: (1) erro da leitura em picos sintéticos von Mises em todo o círculo, para
    várias larguras; (2) soma da pista e erro da leitura da própria pista por ângulo."""
    v = cfg["validacao_leitura"]
    idx = circ.indices(cfg["leitura"])
    fase = np.radians(circ.neuronios["fase"].to_numpy()[idx])
    alvos = np.arange(0.0, 360.0, v["passo_graus"])
    out = {"leitura_picos_sinteticos": {}, "pista": []}
    for larg in v["larguras_graus"]:
        kappa = 1.0 / np.radians(larg) ** 2
        R = np.zeros((len(alvos), circ.n))
        R[:, idx] = np.exp(kappa * (np.cos(fase[None, :] - np.radians(alvos)[:, None]) - 1.0))
        e = diferenca_angular(ler_pico(circ, R, idx)[0], alvos)
        out["leitura_picos_sinteticos"][str(larg)] = {"erro_max_graus": float(np.abs(e).max()),
                                                     "erro_rms_graus": float(np.sqrt((e ** 2).mean()))}
    for ang in cfg["persistencia"]["angulos_graus"]:
        I = vetor_pista(circ, ang, cfg["pista"])
        f = ler_pico(circ, I[None, :], idx)[0][0]
        out["pista"].append({"angulo_graus": ang, "soma": float(I.sum()), "erro_leitura_graus": float(diferenca_angular(f, ang))})
    somas = [x["soma"] for x in out["pista"]]
    out["pista_razao_soma_max_min"] = float(max(somas) / min(somas))
    return out


def _mediana_finita(valores) -> float:
    v = np.asarray(valores, dtype=float)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if len(v) else float("nan")


def tonica(circ: Circuito, p: dict) -> np.ndarray:
    return np.full(circ.n, p["entrada_tonica"])


def fundo_entradas(circ: Circuito, p: dict) -> dict:
    """Atividade constante de cada camada de entrada.

    Com atividade constante e filtro em equilíbrio, a corrente da camada é proporcional a
    ganho x atividade; por isso o parâmetro livre é o FUNDO EFETIVO "fundo_<camada>" (= ganho x
    atividade) e a atividade é derivada dele: atividade = fundo / ganho (ganho = g_inh para camada
    inibitória, g_exc para excitatória). Assim a inibição recorrente (g_inh) e o fundo externo
    variam de forma independente. Atividade acima de taxa_max = combinação inválida (ValueError)."""
    out = {}
    for nome, cam in circ.entradas.items():
        sinais = np.sign(cam.base.data)
        if not (np.all(sinais < 0) or np.all(sinais > 0)):
            raise ValueError(f"camada {nome} mistura sinapses excitatórias e inibitórias")
        ganho = p["g_inh"] if sinais[0] < 0 else p["g_exc"]
        atividade = p[f"fundo_{nome.lower()}"] / ganho if ganho > 0 else 0.0
        if atividade > CONFIG_SIM["taxa_max"]:
            raise ValueError(f"fundo_{nome.lower()}={p[f'fundo_{nome.lower()}']} exige atividade {atividade:.2f} > taxa_max")
        vetor = np.full(len(cam.neuronios), atividade)
        out[nome] = lambda t, vetor=vetor: vetor
    return out


def fracao_ativa(r_leitura: np.ndarray) -> np.ndarray:
    """Por instante: fração dos neurônios de leitura acima de metade do máximo (1 = platô)."""
    mx = r_leitura.max(axis=1, keepdims=True)
    return np.where(mx[:, 0] > 0, (r_leitura > 0.5 * mx).mean(axis=1), 0.0)


def pico_valido(forca: np.ndarray, frac: np.ndarray, c: dict) -> np.ndarray:
    """Pico VÁLIDO num instante: força >= mínimo e localizado (não platô)."""
    return (forca >= c["amplitude_min_pico"]) & (frac <= c["fracao_ativos_max"]) & (frac > 0)


def avaliar_trajetoria(t, fase, forca, frac, angulo, t_off, c) -> dict:
    """Métricas de persistência a partir dos traços lidos (função pura, testável).

    Depois da pista há um período de FORMAÇÃO (c["formacao_s"]) em que o pico pode se assentar.
    MANTEVE = pico válido em TODOS os instantes da janela [t_off + formacao_s, fim] e desvio
    angular máximo nessa janela <= erro_max_graus. A deriva é a inclinação da fase nessa janela.
    """
    valido = pico_valido(forca, frac, c)
    k_off = int(np.searchsorted(t, t_off)) - 1
    k_form = int(np.searchsorted(t, t_off + c["formacao_s"]))
    janela = slice(k_form, None)
    v_esc = valido[k_off:]
    # duração contínua mais longa com pico válido depois da pista, e nº de perdas (válido -> inválido)
    trocas = np.flatnonzero(np.diff(np.r_[0, v_esc.astype(int), 0]))
    runs = trocas[1::2] - trocas[::2]
    passo = float(np.median(np.diff(t)))
    perdas = int(np.sum(np.diff(v_esc.astype(int)) == -1))
    desvio = np.abs(diferenca_angular(fase[janela], angulo))
    continuo = bool(valido[janela].all())
    desvio_max = float(desvio.max()) if continuo else float("nan")
    manteve = bool(continuo and desvio_max <= c["erro_max_graus"])
    if continuo:
        fd = np.degrees(np.unwrap(np.radians(fase[janela])))
        deriva = float(np.polyfit(t[janela], fd, 1)[0])
    else:
        deriva = float("nan")
    f0, erro0 = float(forca[k_off]), float(diferenca_angular(fase[k_off], angulo))
    abaixo = np.flatnonzero(forca[k_off:] < c["fracao_decaimento"] * f0) if f0 > 0 else np.array([0])
    return {
        "angulo_graus": angulo, "manteve": manteve,
        "formou": bool(valido[k_off] and abs(erro0) <= c["erro_max_graus"]),   # diagnóstico
        "duracao_continua_max_s": float(runs.max() * passo) if len(runs) else 0.0,
        "perdas_do_pico": perdas, "desvio_max_janela_graus": desvio_max, "deriva_graus_por_s": deriva,
        "forca_fim_pista": f0, "erro_fim_pista_graus": erro0, "forca_fim_escuro": float(forca[-1]),
        "erro_fim_escuro_graus": float(diferenca_angular(fase[-1], angulo)),
        "fracao_leitura_ativa_fim": float(frac[-1]),
        "decaimento_s": float(t[k_off:][abaixo[0]] - t_off) if len(abaixo) else float(t[-1] - t_off),
    }


def persistencia(circ: Circuito, p: dict, cfg: dict) -> dict:
    """P1 para cada ângulo da pista. Devolve métricas por ângulo e um traço de exemplo."""
    c, cp = cfg["persistencia"], cfg["pista"]
    idx_l = circ.indices(cfg["leitura"])
    base = tonica(circ, p)
    t_on, t_off = c["antes_s"], c["antes_s"] + cp["duracao_s"]
    total = t_off + c["escuro_s"]
    por_angulo, exemplo = [], None
    for ang in c["angulos_graus"]:
        I_pista = vetor_pista(circ, ang, cp)
        res = simular(circ, p["g_exc"], p["g_inh"], total,
                      lambda t: base + (I_pista if t_on <= t < t_off else 0.0), fundo_entradas(circ, p))
        fase, forca = ler_pico(circ, res.r, idx_l)
        m = avaliar_trajetoria(res.t, fase, forca, fracao_ativa(res.r[:, idx_l]), ang, t_off, c)
        m["atividade_media_fim_escuro"] = float(res.r[-1].mean())
        por_angulo.append(m)
        if exemplo is None:
            exemplo = {"t": res.t, "r": res.r, "fase": fase, "forca": forca, "t_on": t_on, "t_off": t_off, "angulo": ang}
    mant = [a for a in por_angulo if a["manteve"]]
    resumo = {
        "fracao_angulos_manteve": float(np.mean([a["manteve"] for a in por_angulo])),
        "fracao_angulos_formou": float(np.mean([a["formou"] for a in por_angulo])),
        "deriva_mediana_abs_graus_por_s": _mediana_finita([abs(a["deriva_graus_por_s"]) for a in mant]),
        "desvio_max_mediano_graus": _mediana_finita([a["desvio_max_janela_graus"] for a in mant]),
        "duracao_continua_mediana_s": float(np.median([a["duracao_continua_max_s"] for a in por_angulo])),
        "perdas_medianas": float(np.median([a["perdas_do_pico"] for a in por_angulo])),
        "decaimento_mediano_s": float(np.median([a["decaimento_s"] for a in por_angulo])),
    }
    return {"resumo": resumo, "por_angulo": por_angulo, "exemplo": exemplo}


def rotacao(circ: Circuito, p: dict, cfg: dict) -> dict:
    """P2: pista, assentar no escuro, depois entrada nos PEN ±ganho_pen*omega por lado da PB."""
    c, cp = cfg["rotacao"], cfg["pista"]
    idx_l = circ.indices(cfg["leitura"])
    idx_pen = circ.indices(c["tipos_pen"])
    lado = circ.neuronios["lado_pb"].to_numpy()[idx_pen]
    sinal_lado = np.where(lado == "left", 1.0, -1.0)
    base = tonica(circ, p)
    I_pista = vetor_pista(circ, c["angulo_inicial_graus"], cp)
    t_gira = cp["duracao_s"] + c["assentar_s"]
    total = t_gira + c["duracao_s"]
    por_omega, exemplos = [], {}
    for w in c["omegas"]:
        I_pen = np.zeros(circ.n)
        I_pen[idx_pen] = p["ganho_pen"] * w * sinal_lado

        def entrada(t, I_pen=I_pen):
            if t < cp["duracao_s"]:
                return base + I_pista
            return base + (I_pen if t >= t_gira else 0.0)
        res = simular(circ, p["g_exc"], p["g_inh"], total, entrada, fundo_entradas(circ, p))
        fase, forca = ler_pico(circ, res.r, idx_l)
        janela = res.t >= t_gira + c["descartar_s"]
        # Sem pico em algum instante da janela, a fase não representa direção: FALHA DE
        # MANUTENÇÃO; a velocidade não é aceita como integração angular.
        valido = pico_valido(forca, fracao_ativa(res.r[:, idx_l]), cfg["persistencia"])
        manteve = bool(janela.sum() > 10 and valido[janela].all())
        if manteve:
            fd = np.degrees(np.unwrap(np.radians(fase[janela])))
            vel = float(np.polyfit(res.t[janela], fd, 1)[0])
        else:
            vel = float("nan")
        por_omega.append({"omega": w, "manteve_pico": manteve, "velocidade_graus_por_s": vel,
                          "forca_media": float(forca[janela].mean()), "forca_min": float(forca[janela].min())})
        exemplos[w] = {"t": res.t, "fase": fase, "forca": forca, "t_gira": t_gira}
    om = np.array([x["omega"] for x in por_omega])
    vel = np.array([x["velocidade_graus_por_s"] for x in por_omega])
    ok = np.isfinite(vel)
    if ok.sum() >= 3:
        coef = np.polyfit(om[ok], vel[ok], 1)
        pred = np.polyval(coef, om[ok])
        ss = ((vel[ok] - vel[ok].mean()) ** 2).sum()
        r2 = float(1 - ((vel[ok] - pred) ** 2).sum() / ss) if ss > 0 else float("nan")
        ganho, vies = float(coef[0]), float(coef[1])
    else:
        ganho = vies = r2 = float("nan")
    # RESPOSTA VÁLIDA de integração angular (critérios congelados em config/etapa2.yaml -> rotacao):
    #   sentido do ganho = convenção anatômica; |ganho| * max|omega| >= velocidade mínima;
    #   com omega = 0 o pico foi mantido e a deriva ficou abaixo do limite.
    v0 = [x for x in por_omega if x["omega"] == 0.0]
    vel0 = v0[0]["velocidade_graus_por_s"] if v0 else float("nan")
    sentido_ok = bool(np.isfinite(ganho) and np.sign(ganho) == (-1.0 if c["sentido_esperado"] == "negativo" else 1.0))
    magnitude_ok = bool(np.isfinite(ganho) and abs(ganho) * np.max(np.abs(om)) >= c["velocidade_min_graus_por_s"])
    deriva0_ok = bool(np.isfinite(vel0) and abs(vel0) <= c["deriva_max_omega0_graus_por_s"])
    resumo = {"ganho_graus_por_s_por_omega": ganho, "vies_graus_por_s": vies, "r2_linear": r2,
              "fracao_omegas_manteve_pico": float(np.mean([x["manteve_pico"] for x in por_omega])),
              "velocidade_omega0_graus_por_s": float(vel0), "sentido_ok": sentido_ok,
              "magnitude_ok": magnitude_ok, "deriva_omega0_ok": deriva0_ok,
              "resposta_valida": bool(sentido_ok and magnitude_ok and deriva0_ok)}
    return {"resumo": resumo, "por_omega": por_omega, "exemplos": exemplos}
