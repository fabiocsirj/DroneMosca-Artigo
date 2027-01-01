"""Adendo: só a exceção muda, os extremos a limitam e uma classe que depende dela não é decidida."""
import numpy as np
import pandas as pd

import limite_tonica as T
import limite_tonica_adendo as A


def _dados(k_iguais: int) -> pd.DataFrame:
    """D = 10; controles perto de 50, e k redes do FlyWire religadas por graus melhores que D."""
    rng, L = np.random.default_rng(0), []
    for g, cj, f, s in T.tarefas():
        v = 10.0 if f == "medida" else 50 + 5 * rng.random()
        if g == "flywire" and f == "religado_graus" and 19001 <= s < 19001 + k_iguais:
            v = 9.0
        for o in T.GRUPOS[g]["objetivos"]:
            L += [{"grupo": g, "objetivo": o, "teto": t, "conjunto": cj, "familia": f, "semente": s, "erro_geral": v, "erro_cruzeiro": v, "fracao": 1.0, "custo_selecao": 1.0} for t in T.TETOS]
    return pd.DataFrame(L)


def test_cenario_so_muda_a_excecao():
    d = _dados(0)
    c = A.cenario(d, d[d["teto"] == 1], 0.0)
    dif = (c[T.METRICAS] != d[T.METRICAS]).any(axis=1)
    assert A.linha(d).sum() == len(T.TETOS) and dif.sum() == len(T.TETOS) - 1 and A.linha(d)[dif].all() and (c.loc[dif, "teto"] > 1).all()


def test_classe_robusta_vale_e_classe_dependente_fica_inconclusiva():
    k = "flywire|missao|erro_geral"
    a = _dados(0)
    r = A.decidir(a, a[a["teto"] == 1])
    assert not r[k]["mudaram"] and r[k]["classes_teto_6"]["flywire|religado_graus"] == "superior" and len(r) == 10
    # p de Holm desta família = (1 + k)/201 quando é o maior dos quatro: k = 9 passa (0,0498) e k = 10 não (0,0547)
    b = _dados(9)
    r = A.decidir(b, b[b["teto"] == 1])
    assert r[k]["classes_teto_6"]["flywire|religado_graus"] == "inconclusiva_por_reproducao" and "flywire|religado_graus" in r[k]["mudaram"]
    assert not r["principal|missao|erro_geral"]["mudaram"]
