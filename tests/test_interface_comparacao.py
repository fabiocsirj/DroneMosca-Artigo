"""Calibração das interfaces: mesmo procedimento para A, B e D, sem sementes finais."""
import json

import numpy as np
import pytest

import filtragem_equivalente as fe
import interface_comparacao as K
import interface_soma as I

ARQ = K.SAIDA / "etapa2_calibracao.json"
precisa = pytest.mark.skipif(not ARQ.exists(), reason="calibração ainda não gerada")


def test_sementes_disjuntas_e_finais_bloqueadas():
    f = {k: set(range(v["inicio"], v["inicio"] + v["n"])) for k, v in I.CFG["sementes"].items()}
    ks = list(f)
    assert all(not f[a] & f[b] for i, a in enumerate(ks) for b in ks[i + 1:])
    if I.CFG["status"] != "congelado":
        with pytest.raises(PermissionError):
            K.sementes("final")


def test_amostras_iguais_para_todos_e_com_parada():
    ids = K.sementes("calibracao")[:10]
    a, b = K.amostras(ids), K.amostras(ids)
    assert all(np.array_equal(a[k], b[k]) for k in a) and a["cruzeiro"].sum() == 10 and (a["v"] == 0).sum() == 10
    assert (a["th"][a["cruzeiro"]] == 0).all() and a["v"].max() <= I.CRUZEIRO / I.VP


def test_custo_em_metros():
    a = {"H": np.zeros(2), "th": np.zeros(2), "v": np.array([0.8, 0.0]), "cruzeiro": np.array([True, False])}
    J = K.custo_J(np.array([12.6, 0.5]), a, -1.0)
    assert J["erro_cruzeiro_m_por_100m"] == pytest.approx(5.0) and J["J_m"] == pytest.approx(100 + 30, abs=1e-3)


def test_desempate_prefere_menor_mudanca():
    def c(J, f, a, ok=1.0):
        return {"J_m": J, "fracao": f, "alvo": a, "convergiu": ok}
    assert K.selecionar([c(10, 1.0, "pfn"), c(10.9, 0.5, "pfn"), c(10.95, 0.5, "todos"), c(1, 0.0, "todos", 0.0)])["alvo"] == "todos"
    assert K.selecionar([c(10, 1.0, "pfn"), c(12, 0.5, "todos")])["fracao"] == 1.0


@precisa
def test_mesma_grade_e_mesmo_numero_de_parametros():
    e = json.loads(ARQ.read_text(encoding="utf-8"))["escolhas"]
    assert len(e) == 2 * 3 * 3
    for k, x in e.items():
        c = np.array(x["coef"])
        assert np.count_nonzero(c) == (12 if k.endswith("leitura") else 2) and (k.endswith("leitura") or c[0, 0] == c[1, 1])


@precisa
def test_sem_bussola_nenhum_modelo_navega():
    """O outro controle (hΔB permutados) NÃO reprovou e está relatado: a leitura calibrada desfaz a permutação em A e B."""
    r = json.loads(ARQ.read_text(encoding="utf-8"))
    assert r["bussola_parada_reprova"] and not r["permutada_reprova"]


@precisa
def test_modelo_calibrado_reproduz_a_previsao_estatica():
    m, e = K.modelo("hemibrain", "D", "por_modelo_leitura"), json.loads(ARQ.read_text(encoding="utf-8"))["escolhas"]["hemibrain|D|por_modelo_leitura"]
    ids = K.sementes("calibracao")
    a = K.amostras(ids[len(ids) // 2:])
    H, vf, vd = I.entradas_corpo(a["H"], a["th"], a["v"])
    J = K.custo_J(m.rede.fixo(H, vf, vd)["z"], a, fe.sinal_lateral())
    assert J["J_m"] == pytest.approx(e["J_m"], rel=1e-6)
