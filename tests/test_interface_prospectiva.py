"""Regras de decisão sobre a fiação, com dados sintéticos."""
import numpy as np
import pandas as pd
import pytest

import interface_pareada as P
import interface_prospectiva as R


@pytest.mark.parametrize("ic,classe", [([1.2, 3], "superior"), ([-0.5, 0.9], "equivalente"), ([0.2, 2], "nao_inferior"), ([-3, -1.1], "inferior"), ([-2, 2], "inconclusiva"), ([-1.5, 0.5], "inconclusiva")])
def test_classes_sao_exclusivas(ic, classe):
    assert R.classificar(ic, 1.0) == classe


def test_conjuncao_guarda_so_o_que_vale_nos_dois():
    assert R.conjuncao(["superior", "superior"]) == "superior" and R.conjuncao(["superior", "equivalente"]) == "nao_inferior"
    assert R.conjuncao(["superior", "inferior"]) == "inconclusiva" and R.conjuncao(["superior", "inconclusiva"]) == "inconclusiva"


def test_holm_e_posicao():
    h = R.holm({"a": 0.01, "b": 0.02, "c": 0.03})
    assert h == pytest.approx({"a": 0.03, "b": 0.04, "c": 0.04})
    assert R.posicao(1.0, np.arange(2, 12))["p"] == pytest.approx(1 / 11) and R.posicao(1.0, np.ones(4))["fracao"] == 1.0
    assert R.posicao(0.0, np.ones(10))["ic95_fracao"] == pytest.approx([0.0, 1 - 0.025 ** 0.1])


def _df(d, nulos):
    x = [{"conjunto": c, "familia": "medida", "erro_cruzeiro": d} for c in "ab"]
    return pd.DataFrame(x + [{"conjunto": c, "familia": f, "erro_cruzeiro": e} for c in "ab" for f, v in nulos.items() for e in v])


def test_estagio1_exige_posicao_e_tamanho():
    rng = np.random.default_rng(0)
    r = R.estagio1(_df(2.0, {"longe": rng.uniform(8, 12, 200), "perto": rng.uniform(1.8, 2.4, 200), "pior": rng.uniform(0, 0.4, 200)}), ["longe", "perto", "pior"])
    assert r["decisao"] == {"longe": "superior", "perto": "equivalente", "pior": "inferior"} and R.familias_para_missoes(r) == ["longe"]
    poucos = R.estagio1(_df(2.0, {"longe": rng.uniform(8, 12, 10)}), ["longe"])
    assert poucos["decisao"]["longe"] == "nao_inferior"                                  # efeito grande, mas 10 fiações não bastam (p = 0,09)


def test_voos_nao_substituem_fiacoes():
    """Com 5 fiações, 2000 voos não estreitam o IC como 50 fiações: a variação está entre fiações."""
    rng = np.random.default_rng(1)

    def larg(n, m):
        x = R.ganho_cruzado(np.zeros(m), 5 + 3 * rng.standard_normal((n, 1)) + rng.standard_normal((n, m)), 1000)["ic95"]
        return x[1] - x[0]
    assert larg(5, 2000) > 1.5 * larg(50, 50)
    c = R.componentes(5 + 3 * rng.standard_normal((400, 1)) + 2 * rng.standard_normal((1, 60)) + rng.standard_normal((400, 60)))
    assert c["dp_entre_fiacoes"] == pytest.approx(3, rel=0.1) and c["dp_residual"] == pytest.approx(1, rel=0.05)


def test_cobertura_dos_intervalos_e_erro_do_holm():
    """Com dados sintéticos: o IC cruzado cobre o efeito verdadeiro em pelo menos 90% das vezes (nominal 95%, 200 repetições) e, com D sorteado da própria família, Holm não passa de 5% de falsos positivos."""
    rng, dentro, falsos = np.random.default_rng(3), 0, 0
    for _ in range(200):
        voo = 2 * rng.standard_normal(60)
        lo, hi = R.ganho_cruzado(voo + rng.standard_normal(60), 5 + 3 * rng.standard_normal((20, 1)) + voo + rng.standard_normal((20, 60)), 400)["ic95"]
        dentro += lo <= 5 <= hi
    for _ in range(1000):
        x = rng.standard_normal((4, 201))
        falsos += min(R.holm({i: R.posicao(v[0], v[1:])["p"] for i, v in enumerate(x)}).values()) <= 0.05
    assert dentro >= 0.90 * 200 and falsos <= 0.07 * 1000


def test_finais_bloqueadas_sem_congelamento(monkeypatch):
    monkeypatch.setitem(P.CFG, "status", "rascunho")
    for k in ("final", "nulos_final"):
        with pytest.raises(PermissionError):
            P.sementes(k)
