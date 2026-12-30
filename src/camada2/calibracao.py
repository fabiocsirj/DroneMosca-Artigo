"""Camada 2, sub-etapa 2.5: candidatos da calibração (busca justa).

A lista de candidatos é gerada UMA vez a partir da semente congelada em config/etapa2.yaml ->
calibracao e é IDÊNTICA para todos os modelos (conectoma, nulos, controle positivo). Estratos:
uma fração com ER desligados (fundo_er = 0 exato) e o resto com ER ativos, com fundo_er amostrado
independentemente de g_inh (reamostra se a atividade derivada fundo_er/g_inh passar de taxa_max).
"""

import numpy as np

from circuito import CONFIG_SIM


def _sortear(rng: np.random.Generator, faixa: dict) -> float:
    if faixa["escala"] == "log":
        return float(np.exp(rng.uniform(np.log(faixa["min"]), np.log(faixa["max"]))))
    if faixa["escala"] == "linear":
        return float(rng.uniform(faixa["min"], faixa["max"]))
    raise ValueError(f"escala desconhecida: {faixa['escala']}")


def amostrar_candidatos(cfg: dict) -> list[dict]:
    cal = cfg["calibracao"]
    rng = np.random.default_rng(cal["semente"])
    n = cal["orcamento"]
    n_desligado = int(round(cal["fracao_er_desligado"] * n))
    base = dict(cfg["parametros"])
    candidatos = []
    for i in range(n):
        er_desligado = i < n_desligado
        while True:
            c = dict(base)
            for nome, faixa in cal["espaco"].items():
                c[nome] = _sortear(rng, faixa)
            if er_desligado:
                c["fundo_er"] = 0.0
            if c["fundo_er"] / c["g_inh"] <= CONFIG_SIM["taxa_max"]:
                break
        c["estrato"] = "er_desligado" if er_desligado else "er_ativo"
        c["indice"] = i
        candidatos.append(c)
    return candidatos


def amostrar_espaco(cal: dict, base: dict | None = None) -> list[dict]:
    """Candidatos aleatórios genéricos (sem estratos): cal = {orcamento, semente, espaco}. Lista
    idêntica para todos os modelos (depende só da semente)."""
    rng = np.random.default_rng(cal["semente"])
    saida = []
    for i in range(cal["orcamento"]):
        c = dict(base or {})
        for nome, faixa in cal["espaco"].items():
            c[nome] = _sortear(rng, faixa)
        c["estrato"] = "unico"
        c["indice"] = i
        saida.append(c)
    return saida


def refinar(centros: list[dict], cfg_espaco: dict, cfg_refino: dict) -> list[dict]:
    """Perturbações locais em volta de cada centro (ordem dos centros = ranking do modelo).

    O ruído depende só de (semente, posição do centro no ranking, índice da perturbação), então é
    IDÊNTICO para todos os modelos; só os centros diferem. Estrato preservado: fundo_er = 0 continua
    0; fundo_er > 0 é perturbado e limitado para que fundo_er/g_inh <= taxa_max."""
    rng = np.random.default_rng(cfg_refino["semente"])
    nomes = list(cfg_espaco)
    ruido = rng.standard_normal((cfg_refino["top_k"], cfg_refino["por_centro"], len(nomes)))
    saida = []
    for r, centro in enumerate(centros[: cfg_refino["top_k"]]):
        for m in range(cfg_refino["por_centro"]):
            c = dict(centro)
            for k, nome in enumerate(nomes):
                f = cfg_espaco[nome]
                if nome == "fundo_er" and centro.get("fundo_er") == 0.0:
                    continue
                if f["escala"] == "log":
                    v = centro[nome] * np.exp(cfg_refino["sigma_log"] * ruido[r, m, k])
                else:
                    v = centro[nome] + cfg_refino["sigma_linear_fracao"] * (f["max"] - f["min"]) * ruido[r, m, k]
                c[nome] = float(np.clip(v, f["min"], f["max"]))
            if c.get("fundo_er", 0.0) > 0:
                c["fundo_er"] = float(min(c["fundo_er"], c["g_inh"] * CONFIG_SIM["taxa_max"]))
            c["origem"] = f"refino_centro{r}_p{m}"
            c["indice"] = 10_000 + r * cfg_refino["por_centro"] + m
            saida.append(c)
    return saida
