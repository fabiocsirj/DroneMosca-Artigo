"""Fiações nulas, ponto de operação e leituras. Nenhuma semente final."""
import json

import numpy as np
import pandas as pd
import pytest

import circuito as cc
import etapa3_entradas as e3
import h2_substrato as h
import interface_leitura as Le
import interface_nulos as N
import interface_pareada as P
import interface_soma as I

CJS = N.CJS


def _pares(a):
    return list(zip(a["pre_pt_root_id"], a["post_pt_root_id"]))


@pytest.mark.parametrize("cj", CJS)
def test_nulos_da_h1a_sao_os_arquivos_exportados_e_ei_e_redundante(cj):
    pasta = cc.PROCESSED / h.config_conjunto(cj)["circuito"] / "nulos_deslocamento"
    for s in (1, 7):
        for f in ("pesos_embaralhados", "religado_graus", "religado_graus_ei"):
            a, b = N.fiacao(cj, f, s), pd.read_csv(pasta / f / f"semente_{s}" / "arestas.csv")
            assert _pares(a) == _pares(b) and (a["syn_count"].to_numpy() == b["syn_count"].to_numpy()).all()
        assert N.assinatura(N.fiacao(cj, "religado_graus", s)) == N.assinatura(N.fiacao(cj, "religado_graus_ei", s))
    assert N.arestas(cj)[0]["nt_pre"].nunique() == 1                                    # todo colinérgico: E/I não acrescenta restrição


@pytest.mark.parametrize("cj", CJS)
@pytest.mark.parametrize("fam", N.FAMILIAS + N.NUL["uniformes"])
def test_o_que_cada_nulo_preserva(cj, fam):
    a, tipo, lado = N.arestas(cj)
    n = N.fiacao(cj, fam, None if fam in N.NUL["uniformes"] else 17001)
    pre, pos = "pre_pt_root_id", "post_pt_root_id"
    par = lambda x: x["syn_count"].groupby([x[pre].map(tipo), x[pos].map(tipo)]).sum()  # noqa: E731
    assert len(set(_pares(n))) == len(a) and (n[pre] != n[pos]).all() and n["syn_count"].sum() == pytest.approx(a["syn_count"].sum())
    assert n[pre].value_counts().equals(a[pre].value_counts()) or (n[pre].value_counts().sort_index() == a[pre].value_counts().sort_index()).all()
    assert (n[pos].value_counts().sort_index() == a[pos].value_counts().sort_index()).all()
    topologia, blocos = _pares(n) == _pares(a), False
    try:
        blocos = np.allclose(par(n), par(a))
    except ValueError:                                                                  # surgem pares de tipos inexistentes
        pass
    assert topologia == (not fam.startswith("religado")) and blocos == fam.endswith("blocos")
    if fam == "religado_blocos":
        g = lambda x: x["syn_count"].groupby([x[pre], x[pos].map(tipo)]).sum()  # noqa: E731
        assert np.allclose(g(n), g(a)) and len(set(_pares(n)) & set(_pares(a))) < 0.75 * len(a)
    if fam.startswith("uniforme"):
        assert n["syn_count"].groupby([n[pre].map(tipo), n[pos].map(tipo)]).std().fillna(0).max() < 1e-9


@pytest.mark.parametrize("cj", CJS)
def test_circuito_nulo_so_muda_as_arestas_internas(cj):
    cfg, C = I.circuitos(cj)
    d = N.circuito_de(cj, N.fiacao(cj, "medida"))
    assert abs(d.base - C["D"].base).max() < 1e-15 and abs(d.compartimentos["base_ganho"] - C["D"].compartimentos["base_ganho"]).max() < 1e-15
    x = N.circuito_de(cj, N.fiacao(cj, "religado_graus", 1))
    o = e3.carregar(arestas_csv=cc.PROCESSED / cfg["circuito"] / "nulos_deslocamento/religado_graus/semente_1/arestas.csv", cfg=cfg)
    assert abs(x.base - o.base).max() < 1e-15 and abs(x.base - d.base).max() > 0
    for k in d.entradas:
        assert abs(x.entradas[k].base - d.entradas[k].base).max() < 1e-15
    assert list(x.neuronios["fase"]) == list(d.neuronios["fase"])


# ------------------------------------------------------------------------------------------------ ponto de operação
@pytest.mark.parametrize("nv", ["A", "B", "D"])
def test_ponto_de_operacao_e_o_do_pr84(nv):
    cfg, C = I.circuitos("hemibrain")
    ref = N.calibracao_84("hemibrain", nv)
    q = N.ponto_operacao(C[nv], h.parametros_nivel("hemibrain", nv, cfg), cfg, ref["fracao"], ref["alvo"])
    assert q["_metodo"] == "regra" and q["_atingiu"]
    assert all(q[k] == pytest.approx(ref["parametros"][k], rel=1e-9) for k in ("g_exc", "g_bussola", "entrada_tonica", "g_no"))


def test_bisseccao_acha_o_mesmo_ponto_que_a_regra():
    cfg, C = I.circuitos("hemibrain")
    for al in ("pfn", "todos"):
        b = N.Busca(C["D"], h.parametros_nivel("hemibrain", "D", cfg), cfg, 0.75, al)
        x, y = b.regra(), b.bisseccao()
        assert y["_atingiu"] and all(x[k] == pytest.approx(y[k], rel=0.02) for k in ("g_exc", "g_bussola"))


def test_bisseccao_resolve_nulo_em_que_a_regra_do_pr84_falha():
    """Sem o recurso, este nulo seria dado como impossível de calibrar por um defeito da busca, não da fiação."""
    cj = "malecns"
    cfg = h.config_conjunto(cj)
    b = N.Busca(N.circuito_de(cj, N.fiacao(cj, "religado_graus", 1)), h.parametros_nivel(cj, "D", cfg), cfg, 0.5, "pfn")
    q = b.regra()
    assert q["_metodo"] == "bisseccao" and q["_convergiu"] and q["_atingiu"]
    mp, mh, res = b.maximos(q["g_exc"], q["g_bussola"])
    assert max(abs(mp - 0.8), abs(mh - 0.8)) < 2e-3 and res < 1e-11


def test_alvo_inalcancavel_fica_marcado():
    """Realimentação artificial forte: os hΔB não chegam a 0,8 sem os PFN passarem do alvo. Vale o maior ponto permitido, marcado e utilizável."""
    cfg, C = I.circuitos("hemibrain")
    c = I._novo(C["D"], C["D"].base.toarray())
    ip, _ = I._indices(c)
    m = c.base.toarray()
    m[ip] *= 40.0
    c.base = I.sparse.csr_matrix(m)
    b = N.Busca(c, h.parametros_nivel("hemibrain", "D", cfg), cfg, 0.5, "pfn")
    q = b.bisseccao()
    assert q["_convergiu"] and not q["_atingiu"] and q["_max_pfn"] <= 0.8 * 1.003 and N.CAL["taxa_min_ativa"] < q["_max_hdb"] < 0.7
    for k in (0.5, 0.8, 1.25, 2.0):                                                     # nenhum g_exc vizinho dá hΔB maior sem estourar os PFN
        assert b._g_bus(q["g_exc"] * k, q["g_bussola"])[1][1] <= q["_max_hdb"] * 1.02


# ------------------------------------------------------------------------------------------------ leituras
def test_leituras_so_recebem_o_que_declaram():
    cfg, C = I.circuitos("hemibrain")
    ref = N.calibracao_84("hemibrain", "D")
    rede = Le.RedeLida(C["D"], ref["parametros"], cfg, ref["alvo"])
    r = np.random.default_rng(0).random((C["D"].n, 5))
    at = N.atributos(rede, r)
    n = {le: len(N.montar(le, at)) for le in N.LEITURAS}
    assert n == {"L0": 2, "L1": 2, "L1c": 3, "L2": 4, "L3": 6, "teto_hdb": len(rede.idx_h)}
    s = r.copy()
    s[rede.idx_h] = 0                                                                   # sem hΔB: L2 não muda, L1 zera
    b = N.atributos(rede, s)
    assert np.array_equal(N.montar("L2", at), N.montar("L2", b)) and not N.montar("L1", b).any()
    s = r.copy()
    s[np.concatenate(rede.pops)] = 0
    b = N.atributos(rede, s)
    assert np.array_equal(N.montar("L1", at), N.montar("L1", b)) and not N.montar("L2", b).any()


def test_trocar_rotulos_das_populacoes_nao_muda_a_leitura_recalibrada():
    """Por isso o controle L6 mistura neurônios em vez de trocar rótulos."""
    rng = np.random.default_rng(3)
    F, v = rng.random((6, 80)), rng.normal(size=80) + 1j * rng.normal(size=80)
    w, o = np.ones(80), np.r_[0, 1, rng.permutation(4) + 2]
    np.testing.assert_allclose(N.ajustar("L3", F, v, w) @ F, N.ajustar("L3", F[o], v, w) @ F[o], atol=1e-9)


@pytest.mark.parametrize("cj", CJS)
def test_l3_em_D_reproduz_a_calibracao_do_pr84(cj):
    cfg, C = I.circuitos(cj)
    ref = N.calibracao_84(cj, "D")
    rede = Le.RedeLida(C["D"], ref["parametros"], cfg, ref["alvo"])
    at = tuple(N.atributos(rede, N.estados(rede, a)["r"]) for a in N._dados())
    coef, J = N.ajustar_medir("L3", at, cfg["sigma_lateral"])
    np.testing.assert_allclose(coef, ref["coef"], rtol=1e-6)
    assert J["J_m"] == pytest.approx(ref["J_m"], rel=1e-9)


def test_medida_perfeita_e_leitura_nula():
    g = N.grades()
    v = I.verdade(g["H"], g["th"], g["v"], -1.0)
    m = N.medir(v, -1.0)
    assert all(abs(m[k]) < 1e-9 for k in m if k.startswith(("erro", "angulo", "repouso"))) and m["magnitude_geral"] == pytest.approx(1)
    assert N.medir(0 * v, -1.0)["erro_cruzeiro"] == pytest.approx(100) == N.linha_falha()["erro_cruzeiro"]
    assert not set(np.round(g["H"], 6)) & {round(x, 6) for a in N._dados() for x in a["H"]}   # grade fora da calibração


def test_escolha_prefere_generosa_e_relata_estrita():
    def c(J, ating, conv=1.0, fr=0.5):
        return {"leitura": "L3", "J_m": J, "atingiu": ating, "convergiu": conv, "fracao": fr, "alvo": "pfn"}
    x = [c(10, 0.0), c(30, 1.0), c(1, 1.0, 0.0)]
    assert N.escolher(x, "L3")["J_m"] == 10 and N.escolher(x, "L3", True)["J_m"] == 30 and N.escolher([c(1, 0.0, 0.0)], "L3") is None


def test_interfaces_gravadas_vem_das_sementes_exploratorias():
    arq = P.SAIDA / "etapa3_interfaces.json"
    if not arq.exists():
        pytest.skip("etapa 3 ainda não rodou")
    f = json.loads(arq.read_text(encoding="utf-8"))["fiacoes"]
    fin = P.CFG["sementes"]["nulos_final"]
    assert not {x["semente"] for x in f} & set(range(fin["inicio"], fin["inicio"] + fin["n"]))
    assert len({(x["conjunto"], x["sha256"]) for x in f}) == len(f)                       # nenhuma fiação repetida
