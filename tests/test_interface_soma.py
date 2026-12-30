"""Diagnóstico da interface (etapa 1) e leitura calibrada (etapa 2)."""
import numpy as np
import pytest

import filtragem_equivalente as fe
import h2_substrato as h
import interface_leitura as Le
import interface_soma as I
import retorno_reto as rr

CJ = "hemibrain"
CR = I.CRUZEIRO / I.VP


@pytest.fixture(scope="module")
def hb():
    return I.circuitos(CJ)


@pytest.fixture(scope="module")
def a1(hb):
    cfg, C = hb
    return I.ponto_operacao(C["A"], h.parametros_nivel(CJ, "A", cfg), cfg, 1.0)


def test_protocolos_congelados_intactos():
    I.conferir_heranca()


def test_circuitos_sao_os_dos_ensaios_anteriores(hb):
    cfg, C = hb
    for nv in "ABD":
        o = h.carregar_nivel(CJ, nv, cfg)
        assert abs(o.base - C[nv].base).max() < 1e-15 and list(o.neuronios["fase"]) == list(C[nv].neuronios["fase"])


def test_A_sem_corte_e_exato_em_qualquer_direcao_e_rapidez(hb, a1):
    """M1: sem corte e sem saturação, z é proporcional à velocidade no mundo, inclusive de lado, para trás e parado."""
    cfg, C = hb
    rede = I.Rede(C["A"], a1, cfg)
    g = I.ganho(rede, 15.0)
    H, th, v = I.grade(30.0, [0, 45, 90, 180, 250], [0.0, 0.3, 0.8, 1.0])
    s = rede.fixo(*I.entradas_corpo(H, th, v))
    assert np.abs(g * s["z"] - I.verdade(H, th, v, cfg["sigma_lateral"])).max() < 1e-3 and s["r"].max() < 0.99


def test_ponto_de_operacao_segue_a_regra_original(hb):
    cfg, C = hb
    p = h.parametros_nivel(CJ, "B", cfg)
    a, b = rr.ponto_operacao(C["B"], p, cfg, 0.5), I.ponto_operacao(C["B"], p, cfg, 0.5)
    assert b["_convergiu"] and all(a[k] == pytest.approx(b[k], rel=0.03) for k in ("g_exc", "g_bussola", "entrada_tonica", "g_no"))


def test_ponto_fixo_igual_a_simulacao_em_D(hb):
    cfg, C = hb
    q = dict(h.parametros_nivel(CJ, "D", cfg), base_vel=1.0, ganho_vel=1.0, g_no=1 / float(np.abs(C["D"].entradas["VEL"].base.data).mean()),
             g_bussola=80.0, entrada_tonica=2.0, g_exc=20.0)
    H, th, v = I.grade(90.0, [0, 180], [0.0, 0.8])
    x = I.entradas_corpo(H, th, v)
    for alvo in ("todos", "pfn"):
        rede = I.Rede(C["D"], q, cfg, alvo)
        zf, zs = rede.fixo(*x)["z"], rede.correr(*(np.tile(y, (15, 1)) for y in x), 1.0, 1.0)["z"][-1]
        assert np.abs(zf - zs).max() < 1e-3 * np.abs(zf).max()


def test_trocas_levam_de_D_a_B(hb):
    cfg, C = hb
    c = I.trocar(C["D"], ("pesos", "sem_rec_pfn", "sem_hdb_pfn"), C["A"], C["B"], cfg)
    assert abs(c.base - C["B"].base).max() < 1e-12 and c.compartimentos["base_ganho"].count_nonzero() == 0
    assert C["D"].compartimentos["base_ganho"].count_nonzero() > 0                     # o original não muda


def test_equilibrio_iguala_totais_e_preserva_padrao(hb):
    cfg, C = hb
    ip, ih = I._indices(C["D"])
    t = C["D"].neuronios["tipo"].to_numpy()[ip]
    a, b = (x.base.toarray()[np.ix_(ih, ip)] for x in (C["D"], I.trocar(C["D"], ("equilibrio",), C["A"], C["B"], cfg)))
    assert b[:, t == "PFNd"].sum() == pytest.approx(b[:, t == "PFNv"].sum()) and a.sum() == pytest.approx(b.sum())
    k = b[:, t == "PFNv"][a[:, t == "PFNv"] > 0] / a[:, t == "PFNv"][a[:, t == "PFNv"] > 0]
    assert np.ptp(k) < 1e-9


def test_decomposicao_soma_o_erro_quadratico():
    H = np.arange(0, 360, 5.0)
    u = np.exp(1j * H * I.GRAU)
    z = 1.1 * u + 0.2 * np.exp(0.3j) + 0.1 * np.conj(u) + 0.05 * u ** 9
    x = I.decompor(z, 12 * u, 12.0)
    for k, y in (("ganho", 10), ("fixo", 20), ("espelho", 10), ("harmonicos", 5)):
        assert x[f"rms_{k}"] == pytest.approx(y)
    assert x["erro_rms"] ** 2 == pytest.approx(100 + 400 + 100 + 25)


def test_A_igual_a_convencional_com_os_mesmos_atrasos(hb, a1):
    """M5: com sensores falhando e mudança de velocidade, A = convencional filtrada; o deslocamento extra é o atraso médio vezes a velocidade."""
    cfg, C = hb
    s0 = I.CFG["sementes"]["controle"]["inicio"]
    voo = rr.gravar_voos(list(range(s0, s0 + 4)), "C4", 20.0)
    s = fe.filtrar(voo, "robusto", fe.CFG["calibracao"]["processo"])
    rede, sg = I.Rede(C["A"], a1, cfg), cfg["sigma_lateral"]
    za = I.ganho(rede, 15.0) * rede.correr(s["psi"], s["vf"] / I.VP, s["vd"] / I.VP, 0.1, 1.0)["z"]
    assert np.abs(za - I.convencional_filtrada(s["psi"], s["vf"], s["vd"], 0.1, sg))[3:].max() < 5e-3
    vf = np.where(np.arange(200)[:, None] < 100, 12.0, 0.0)
    zc = I.convencional_filtrada(np.full((200, 1), 40.0), vf, 0 * vf, 0.1, sg)
    assert np.abs(zc[10:].sum()) == pytest.approx(12.0 * I.atraso_medio_s(), rel=0.02)


# ------------------------------------------------------------------------------------------------ leitura
def test_leitura_um_ganho_reproduz_a_regra_anterior(hb, a1):
    cfg, C = hb
    rede = Le.RedeLida(C["A"], a1, cfg, "todos")
    H = np.arange(0, 360, 15.0)
    r = rede.fixo(*I.entradas_corpo(H, 0 * H, 0 * H + CR))["r"]
    coef = Le.ajustar("um_ganho", rede.atributos(r), I.verdade(H, 0 * H, 0 * H + CR, cfg["sigma_lateral"]), np.ones(len(H)))
    assert coef[0, 0] == pytest.approx(I.ganho(I.Rede(C["A"], a1, cfg), 15.0)) and coef[0, 1] == 0 and not coef[:, 2:].any()


def test_leitura_calibrada_e_uma_matriz_sobre_o_estado(hb, a1):
    cfg, C = hb
    coef = np.random.default_rng(0).normal(size=(2, 6))
    a, b = Le.RedeLida(C["B"], a1, cfg, "pfn"), Le.RedeLida(C["B"], a1, cfg, "pfn", coef)
    x = I.entradas_corpo(np.array([10.0, 200.0]), np.array([0.0, 100.0]), np.array([0.8, 0.4]))
    y = coef @ a.atributos(a.fixo(*x)["r"])
    np.testing.assert_allclose(b.fixo(*x)["z"], y[0] + 1j * y[1], rtol=1e-9)
    zs = b.correr(*(np.tile(k, (10, 1)) for k in x), 1.0, 1.0)["z"][-1]
    np.testing.assert_allclose(zs, y[0] + 1j * y[1], atol=2e-3 * np.abs(y).max())


def test_ajuste_recupera_coeficientes_conhecidos():
    rng = np.random.default_rng(1)
    F, coef = rng.normal(size=(6, 60)), rng.normal(size=(2, 6))
    v = coef @ F
    np.testing.assert_allclose(Le.ajustar("calibrada", F, v[0] + 1j * v[1], np.ones(60)), coef, atol=1e-9)
