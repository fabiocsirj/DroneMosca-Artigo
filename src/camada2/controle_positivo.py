"""Controle positivo da etapa 2: anel idealizado no mesmo formato de Circuito (não é conectoma).

Constrói neurônios EPG, PEN (PB esquerda/direita) e Delta7 com fases uniformes e pesos dados por
funções suaves da diferença de fase (config/controle_positivo.yaml). Roda no mesmo simulador,
com os mesmos protocolos e critérios do conectoma.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse

from circuito import Circuito

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((RAIZ / "config" / "controle_positivo.yaml").read_text(encoding="utf-8"))


def _von_mises(d_rad: np.ndarray, largura_graus: float) -> np.ndarray:
    kappa = 1.0 / np.radians(largura_graus) ** 2
    return np.exp(kappa * (np.cos(d_rad) - 1.0))


def _normalizar_linhas(M: np.ndarray) -> np.ndarray:
    soma = M.sum(axis=1, keepdims=True)
    return np.divide(M, soma, out=np.zeros_like(M), where=soma > 0)


def construir() -> Circuito:
    c = CONFIG
    fases_pos = np.arange(c["posicoes"]) * 360.0 / c["posicoes"]
    linhas = []
    for f in fases_pos:
        linhas += [{"tipo": "EPG", "fase": f, "lado_pb": None}] * c["epg_por_posicao"]
        for lado in ("left", "right"):
            linhas += [{"tipo": "PEN", "fase": f, "lado_pb": lado}] * c["pen_por_posicao_e_lado"]
        linhas += [{"tipo": "Delta7", "fase": f, "lado_pb": None}] * c["delta7_por_posicao"]
    neur = pd.DataFrame(linhas)
    neur.insert(0, "root_id", np.arange(len(neur)))
    neur["side"] = neur["lado_pb"]
    neur["metodo_fase"] = "idealizado"

    fase = np.radians(neur["fase"].to_numpy())
    eh = {t: neur["tipo"].to_numpy() == t for t in ("EPG", "PEN", "Delta7")}
    desloc = np.where(neur["lado_pb"].to_numpy() == "left", -1.0, 1.0) * np.radians(c["deslocamento_pen_graus"])
    d = fase[:, None] - fase[None, :]                      # [pós, pré]: fase(pós) - fase(pré)
    n = len(neur)

    def bloco(pos_mask, pre_mask, valores):
        M = np.zeros((n, n))
        M[np.ix_(pos_mask, pre_mask)] = valores[np.ix_(pos_mask, pre_mask)]
        return M

    # Excitação: EPG -> PEN (mesma fase) e PEN -> EPG (fase do pré deslocada conforme o lado da PB)
    epg_pen = bloco(eh["PEN"], eh["EPG"], _von_mises(d, c["largura_epg_pen_graus"]))
    d_pen = fase[:, None] - (fase + desloc)[None, :]
    pen_epg = bloco(eh["EPG"], eh["PEN"], _von_mises(d_pen, c["largura_pen_epg_graus"]))
    epg_d7 = bloco(eh["Delta7"], eh["EPG"], _von_mises(d, c["largura_epg_delta7_graus"]))
    # Inibição ampla: Delta7 -> EPG e PEN
    perfil = (1.0 - np.cos(d)) / 2.0 if c["perfil_inibicao"] == "cosseno" else np.ones_like(d)
    d7_alvo = bloco(eh["EPG"] | eh["PEN"], eh["Delta7"], perfil)

    exc = _normalizar_linhas(epg_pen) + _normalizar_linhas(pen_epg) + _normalizar_linhas(epg_d7)
    inh = _normalizar_linhas(d7_alvo)
    base = sparse.csr_matrix(exc - inh)
    origem = {"circuito": "controle_positivo (idealizado, NÃO conectoma)", "config": c,
              "n_neuronios": int(n), "n_arestas": int(base.nnz)}
    return Circuito(neur, base, np.full(n, "rapida"), {}, origem)
