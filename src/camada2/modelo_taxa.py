"""Camada 2, sub-etapa 2.3: modelo de taxa com sinapses de função alfa (formulação de Lanz et al. 2026).

    r_i(t+dt) = clip( r_i + dt * ( -alfa*r_i + sum_j W_ij s_j + sum_k Win_ik s_in_k + I_i(t) ), 0, taxa_max )
    s' = v ;  v' = -(a+b) v + a*b*(r - s)        (o mesmo filtro para as camadas de entrada)

W = g_exc * (parte excitatória da base) + g_inh * (parte inibitória); idem para Win. Constantes em
config/simulador.yaml; g_exc, g_inh e as entradas são parâmetros livres de cada experimento.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import yaml
from scipy import sparse

from circuito import Circuito

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((RAIZ / "config" / "simulador.yaml").read_text(encoding="utf-8"))


@dataclass
class Resultado:
    t: np.ndarray        # tempos gravados (s)
    r: np.ndarray        # [tempo, neurônio] taxas gravadas


def com_ganhos(base: sparse.csr_matrix, g_exc: float, g_inh: float) -> sparse.csr_matrix:
    return (g_exc * base.multiply(base > 0) + g_inh * base.multiply(base < 0)).tocsr()


def passo_filtro(s: np.ndarray, v: np.ndarray, x: np.ndarray, a: np.ndarray, b: np.ndarray, dt: float):
    """Um passo de Euler do filtro alfa s'' = -(a+b) s' + a*b*(x - s). Devolve (s, v) novos."""
    return s + dt * v, v + dt * (-(a + b) * v + a * b * (x - s))


def _constantes(cineticas: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = np.array([CONFIG["cinetica"][c]["a_por_s"] for c in cineticas])
    b = np.array([CONFIG["cinetica"][c]["b_por_s"] for c in cineticas])
    return a, b


def simular(circ: Circuito, g_exc: float, g_inh: float, duracao_s: float,
            entrada: Callable[[float], np.ndarray],
            atividade_entradas: dict | None = None) -> Resultado:
    """entrada(t): vetor de entradas externas diretas (tamanho circ.n).
    atividade_entradas: nome da camada -> função t -> vetor de taxas dos neurônios da camada."""
    dt = CONFIG["dt_s"]
    alfa = CONFIG["vazamento_por_s"]
    rmax = CONFIG["taxa_max"]
    W = com_ganhos(circ.base, g_exc, g_inh)
    nomes = list(atividade_entradas or {})
    Win = sparse.hstack([com_ganhos(circ.entradas[n].base, g_exc, g_inh) for n in nomes]).tocsr() if nomes else None
    a, b = _constantes(np.concatenate([circ.cinetica] + [circ.entradas[n].cinetica for n in nomes]))
    n_in = sum(circ.entradas[n].base.shape[1] for n in nomes)

    def taxa_entradas(t):
        return np.concatenate([atividade_entradas[n](t) for n in nomes]) if nomes else np.zeros(0)

    passos = int(round(duracao_s / dt))
    grava = max(1, int(round(CONFIG["gravar_a_cada_s"] / dt)))
    r = np.zeros(circ.n)
    tudo = np.concatenate([r, taxa_entradas(0.0)])
    s = tudo.copy()                 # sinal sináptico filtrado (começa em equilíbrio)
    v = np.zeros(circ.n + n_in)
    t_out, r_out = [], []
    for k in range(passos):
        t = k * dt
        if k % grava == 0:
            t_out.append(t)
            r_out.append(r.copy())
        tudo = np.concatenate([r, taxa_entradas(t)])
        s_novo, v_novo = passo_filtro(s, v, tudo, a, b, dt)
        inp = W @ s[:circ.n] + entrada(t)
        if Win is not None:
            inp = inp + Win @ s[circ.n:]
        r = np.clip(r + dt * (-alfa * r + inp), 0.0, rmax)
        s, v = s_novo, v_novo
    return Resultado(np.array(t_out), np.array(r_out))


def simular_lote(circ: Circuito, g_exc: float, g_inh: float, duracao_s: float,
                 entrada_lote: Callable[[float], np.ndarray], n_lote: int,
                 atividade_entradas_lote: dict | None = None, g_no: float | None = None,
                 ruido_saida: Callable[[int, int, int], np.ndarray] | None = None) -> Resultado:
    """Mesma dinâmica de simular(), para n_lote simulações INDEPENDENTES em paralelo (mesmo circuito
    e ganhos, entradas diferentes). entrada_lote(t) -> [n_lote, circ.n]; atividade_entradas_lote:
    camada -> função t -> [n_lote, neurônios da camada]. Devolve r com forma [tempo, lote, neurônio].

    ruido_saida(k, n, n_lote) -> [n, n_lote] (H2, S7c): soma ruído à SAÍDA de cada neurônio no passo k (o que as sinapses
    e a gravação veem, cortado em [0, taxa_max]), sem mexer no estado r. None (padrão) = dinâmica de sempre.

    Se o circuito tem `compartimentos` (compartimentos.aplicar), os neurônios de dois compartimentos seguem
    dr/dt = −α r + [I_dir]₊·max(0, 1 + I_gan), com I_gan = g_no·(base_ganho·s + camadas_ganho·s) em pesos BRUTOS
    (sinal e normalização do conectoma, escala só por g_no); os demais neurônios seguem a equação de sempre."""
    dt = CONFIG["dt_s"]
    alfa = CONFIG["vazamento_por_s"]
    rmax = CONFIG["taxa_max"]
    W = com_ganhos(circ.base, g_exc, g_inh)
    nomes = list(atividade_entradas_lote or {})
    comp = getattr(circ, "compartimentos", None)
    gan = set(comp["camadas_ganho"]) if comp is not None else set()
    if comp is not None and g_no is None:
        raise ValueError("circuito de dois compartimentos exige g_no")

    def bloco(n, ganho):
        b = circ.entradas[n].base
        if (n in gan) != ganho:
            return sparse.csr_matrix(b.shape)
        return b if ganho else com_ganhos(b, g_exc, g_inh)
    Win = sparse.hstack([bloco(n, False) for n in nomes]).tocsr() if nomes else None
    if comp is not None:
        Wg_int = comp["base_ganho"].tocsr()
        Wg_in = sparse.hstack([bloco(n, True) for n in nomes]).tocsr() if nomes else None
        i2c = comp["indices"]
    a, b = _constantes(np.concatenate([circ.cinetica] + [circ.entradas[n].cinetica for n in nomes]))
    a, b = a[:, None], b[:, None]
    n_in = sum(circ.entradas[n].base.shape[1] for n in nomes)

    def taxa_entradas(t):
        if not nomes:
            return np.zeros((0, n_lote))
        return np.concatenate([np.asarray(atividade_entradas_lote[n](t)).T for n in nomes], axis=0)

    passos = int(round(duracao_s / dt))
    grava = max(1, int(round(CONFIG["gravar_a_cada_s"] / dt)))
    r = np.zeros((circ.n, n_lote))
    s = np.concatenate([r, taxa_entradas(0.0)], axis=0)
    v = np.zeros((circ.n + n_in, n_lote))
    t_out, r_out = [], []
    for k in range(passos):
        t = k * dt
        saida = r if ruido_saida is None else np.clip(r + ruido_saida(k, circ.n, n_lote), 0.0, rmax)
        if k % grava == 0:
            t_out.append(t)
            r_out.append(saida.T.copy())
        tudo = np.concatenate([saida, taxa_entradas(t)], axis=0)
        s_novo, v_novo = passo_filtro(s, v, tudo, a, b, dt)
        inp = W @ s[:circ.n] + np.asarray(entrada_lote(t)).T
        if Win is not None:
            inp = inp + Win @ s[circ.n:]
        if comp is not None:
            ig = Wg_int @ s[:circ.n]
            if Wg_in is not None:
                ig = ig + Wg_in @ s[circ.n:]
            inp[i2c] = np.maximum(inp[i2c], 0.0) * np.maximum(0.0, 1.0 + g_no * ig[i2c])
        r = np.clip(r + dt * (-alfa * r + inp), 0.0, rmax)
        s, v = s_novo, v_novo
    return Resultado(np.array(t_out), np.array(r_out))
