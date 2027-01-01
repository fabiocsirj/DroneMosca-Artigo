"""Limite da fração tônica: tetos aninhados, fração 1 intacta, lista de redes, decisões e trava de registro."""
import numpy as np
import pandas as pd
import pytest

import calibracao_direcional as C
import h2_substrato as h
import interface_nulos as N
import limite_tonica as T


def test_grade_e_tarefas():
    assert T.FRACOES == [0, 0.25, 0.5, 0.75, 1.0, 1.5, 3.0, 6.0] and T.TETOS[0] == 1.0 and T.TETOS[-1] == max(T.FRACOES)
    ts = T.tarefas()
    n = pd.Series([t[0] for t in ts]).value_counts()
    assert n.to_dict() == {"principal": 1606, "angular": 800, "flywire": 801} and len(set(ts)) == len(ts)
    p = T.publicados()
    esperado = {(g, o, *t) for g, *t in ts for o in T.GRUPOS[g]["objetivos"]}
    assert set(p[["grupo", "objetivo", *T.CHAVE]].itertuples(index=False, name=None)) == esperado and len(p) == len(esperado)


@pytest.fixture(scope="module")
def rede():
    """Rede com semente de custo: só estrutura e custo de calibração são conferidos."""
    cfg = h.config_conjunto("malecns")
    circ = N.circuito_de("malecns", N.fiacao("malecns", "religado_graus", 17061))
    p = h.parametros_nivel("malecns", "D", cfg)
    return circ, p, cfg, T.calibrar(circ, p, cfg, ["missao"])


def test_teto_1_e_a_calibracao_publicada(rede):
    circ, p, cfg, r = rede
    x = N.escolher(N.candidatos(circ, p, cfg, ("L3",)), "L3")
    e = r["escolhas"]["missao"]["1.0"]
    assert (e["fracao"], e["alvo"]) == (x["fracao"], x["alvo"])
    assert e["selecao"] == pytest.approx(x["J_m"], rel=1e-9) and np.allclose(e["coef"], x["coef"], rtol=1e-6)


def test_tetos_aninhados(rede):
    r = rede[3]
    custos = r["custos"]["missao"]
    assert len(r["celulas"]) == 15
    ant = np.inf
    for t in T.TETOS:
        e = r["escolhas"]["missao"][str(t)]
        m = min(v for k, v in custos.items() if float(k.split("|")[0]) <= t)
        assert e["fracao"] <= t and m <= e["selecao"] <= m + C.EMPATE["missao"] and m <= ant
        ant = m


def _sintetico(piora_no_teto_6: float) -> pd.DataFrame:
    rng, L = np.random.default_rng(0), []
    for g, cj, f, s in T.tarefas():
        base = 10.0 if f == "medida" else 50 + 5 * rng.random()
        for o in T.GRUPOS[g]["objetivos"]:
            for t in T.TETOS:
                v = base + (piora_no_teto_6 if f == "medida" and t == 6 else 0)
                L.append({"grupo": g, "objetivo": o, "teto": t, "conjunto": cj, "familia": f, "semente": s, "erro_geral": v, "erro_cruzeiro": v, "fracao": min(t, 3.0), "custo_selecao": 1.0, "sha256": f"{g}{f}{s}"})
    return pd.DataFrame(L)


def test_decisao_mantida_e_mudanca_detectada():
    a, b = T.analisar(_sintetico(0)), T.analisar(_sintetico(60))
    assert all(not v["mudaram"] for v in a.values()) and len(a) == 10
    assert all(v["mudaram"] for v in b.values())
    assert b["principal|missao|erro_geral"]["mudanca"]["hemibrain"]["religado_graus"]["classe"] == "diminui"
    t = T.tabela(a)
    assert len(t) == 4 * (6 * 8 + 2 * 4 + 2 * 6) and np.isfinite(t["ganho_pp"]).all()
    s = T.saturacao(_sintetico(0))
    assert (s["no_limite_teto_6"] == 0).all() and (s["no_limite_teto_1"] == s["redes"]).all()


def test_nao_executa_sem_registro(monkeypatch, tmp_path):
    f = tmp_path / "x.yaml"
    f.write_text("a: 1")
    monkeypatch.setattr(T, "ARQ", f)
    with pytest.raises(PermissionError):
        T.exigir_registro()
