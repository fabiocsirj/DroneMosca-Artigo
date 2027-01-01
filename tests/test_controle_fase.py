"""Controle angular das contagens PFN → hΔB (config/controle_fase.yaml): invariantes, determinismo, fronteiras, reprodução de D, cobertura e agregação."""
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import controle_fase as C
import etapa3_deslocamento as e3d
import h2_substrato as h
import interface_nulos as N

FAMILIAS = list(C.CFG["familias"])
SEMS = [24901, 24902, 24903]                                              # sementes de custo: nenhum erro é calculado nestes testes de estrutura


# ------------------------------------------------------------------------------------------------ fronteiras e convenções
def test_faixas_semiabertas_e_fechadas_na_circunferencia():
    f = lambda d, w=30, c=0: C.faixa(np.atleast_1d(d), w, c).tolist()  # noqa: E731
    assert f([0, 14.999, 15, -15, -15.001]) == [0, 0, 1, 0, 11]
    assert f([180, -180, 165, 164.999, -165, -165.001]) == [6, 6, 6, 5, 7, 6]
    assert f([15 - 1e-12, -15 - 1e-12]) == [1, 0]                         # erro de ponto flutuante não muda a faixa (arredondamento a 1e-9°)
    assert f([0, -0.001, 29.999, 30], 30, 15) == [0, 11, 0, 1]             # grade deslocada de meia faixa: faixa 0 = [0, 30)
    assert f([359.5, 720, -360]) == [0, 0, 0]
    assert set(C.faixa(np.linspace(-180, 180, 7201), 360)) == {0}
    with pytest.raises(ValueError):
        C.faixa(np.zeros(1), 50)


@pytest.mark.parametrize("w,c", [(15, 0), (30, 0), (30, 15), (60, 0)])
def test_cada_delta_cai_dentro_dos_limites_da_sua_faixa(w, c):
    d = np.random.default_rng(0).uniform(-180, 180, 5000)
    ini, _ = C.limites(C.faixa(d, w, c), w, c)
    assert (C.wrap(d - ini) < w).all() and (C.wrap(d - ini) >= 0).all()


@pytest.mark.parametrize("cj", C.CJS)
def test_delta_igual_a_definicao_e_ao_alvo_de_B(cj):
    """Δ = wrap(φ_hΔB − φ_PFN − σ·desl); para cada PFN, o hΔB de maior peso idealizado em B é o de menor |Δ| entre todos os hΔB."""
    b, cfg = C.bloco(cj), h.config_conjunto(cj)
    assert cfg["sigma_lateral"] == -1 and len(b) == {"hemibrain": 446, "malecns": 468}[cj]
    desl = cfg["controle_positivo"]["deslocamento_graus"]
    for _, x in b.sample(20, random_state=1).iterrows():
        esperado = ((x["fase_pos"] - x["fase_pre"] - desl[x["tipo"]][x["lado"]] * -1) + 180) % 360 - 180
        assert x["delta"] == pytest.approx(esperado, abs=1e-9) and -180 <= x["delta"] < 180
    circ = C._circuito_medido(cj)
    cb = e3d.fasores_ideais(circ, cfg)
    n = circ.neuronios
    ip, ih = np.flatnonzero(n["tipo"].isin(["PFNd", "PFNv"])), np.flatnonzero(n["tipo"] == "hDeltaB")
    W = cb.base.toarray()[np.ix_(ih, ip)]
    fp, fh = n["fase"].to_numpy()[ip], n["fase"].to_numpy()[ih]
    dj = np.array([desl[t][l] * cfg["sigma_lateral"] for t, l in zip(n["tipo"].to_numpy()[ip], n["side"].to_numpy()[ip])])
    dd = np.abs(C.wrap(fh[:, None] - fp[None] - dj[None]))
    pop = n["tipo"].to_numpy()[ip] + n["side"].astype(str).to_numpy()[ip]
    for g in np.unique(pop):                                              # B normaliza por hΔB e por população: compara dentro de cada linha e população
        Wg, dg = W[:, pop == g], dd[:, pop == g]
        assert np.allclose(Wg[np.arange(len(ih)), np.argmin(dg, axis=1)], Wg.max(axis=1))


def test_lado_so_no_pfn_e_sinal_unico():
    for cj in C.CJS:
        a, tipo, lado = N.arestas(cj)
        assert lado[tipo == "hDeltaB"].isin(["nan", "None"]).all() or lado[tipo == "hDeltaB"].isna().all()
        assert set(C.bloco(cj)["lado"]) == {"left", "right"} and (a["sinal"] == 1).all()


# ------------------------------------------------------------------------------------------------ invariantes das fiações
@pytest.mark.parametrize("cj", C.CJS)
@pytest.mark.parametrize("fam", FAMILIAS)
def test_invariantes_da_permutacao(cj, fam):
    a0, b = N.arestas(cj)[0], C.bloco(cj)
    e = C.estratos_de(fam)
    rot, _ = C.rotulos(cj, e["largura_graus"], e["centro_graus"])
    fora = np.setdiff1d(np.arange(len(a0)), b.index)
    for s in SEMS:
        a = C.fiacao(cj, fam, s)
        pd.testing.assert_frame_equal(a.drop(columns="syn_count"), a0.drop(columns="syn_count"))      # topologia, ordem, tipos, sinal, nt
        assert (a["syn_count"].to_numpy()[fora] == a0["syn_count"].to_numpy()[fora]).all()            # nada fora do bloco muda
        c0, c = a0["syn_count"].to_numpy(float)[b.index], a["syn_count"].to_numpy(float)[b.index]
        for k in np.unique(rot):
            assert Counter(c[rot == k]) == Counter(c0[rot == k])                                     # multiconjunto por estrato
        g = (b["tipo"] + "|" + b["lado"]).to_numpy()
        for k in np.unique(g):
            assert Counter(c[g == k]) == Counter(c0[g == k])                                         # e por tipo × lado
        assert (c != c0).mean() > 0.5


def test_fases_e_normalizacao_nao_mudam():
    cj = "hemibrain"
    m, p = C._circuito_medido(cj), N.circuito_de(cj, C.fiacao(cj, "angular", SEMS[0]))
    pd.testing.assert_frame_equal(m.neuronios, p.neuronios)
    for k in m.entradas:
        assert (m.entradas[k].base != p.entradas[k].base).nnz == 0
    ip, ih = (np.flatnonzero(m.neuronios["tipo"].isin(t)) for t in (["PFNd", "PFNv"], ["hDeltaB"]))
    resto = np.ones((m.n, m.n), bool)
    resto[np.ix_(ih, ip)] = False
    assert np.array_equal(m.base.toarray()[resto], p.base.toarray()[resto])
    assert not np.array_equal(m.base.toarray()[np.ix_(ih, ip)], p.base.toarray()[np.ix_(ih, ip)])


def test_determinismo_e_sementes_diferentes():
    for fam in PRINCIPAIS_E_SENS():
        a, b, c = (C.fiacao("malecns", fam, s) for s in (SEMS[0], SEMS[0], SEMS[1]))
        assert N.assinatura(a) == N.assinatura(b) != N.assinatura(c)
    assert N.assinatura(C.fiacao("hemibrain", "medida")) == N.assinatura(N.arestas("hemibrain")[0])


def PRINCIPAIS_E_SENS():
    return FAMILIAS


def test_permutar_respeita_rotulos_e_ordem_dos_estratos():
    c, rot = np.arange(10.0), np.array([0, 0, 1, 1, 1, 2, 2, 2, 2, 3])
    x = C.permutar(c, rot, np.random.default_rng(5))
    rng = np.random.default_rng(5)
    y = c.copy()
    for k in range(4):
        y[rot == k] = rng.permutation(y[rot == k])
    assert np.array_equal(x, y) and x[9] == 9


def test_perfil_preservado_na_faixa_e_propriedades_de_D():
    cj = "hemibrain"
    p = C.propriedades(cj, C.fiacao(cj, "medida"))
    assert p["fracao_arestas_alteradas"] == 0 and p["correlacao_perfil_10graus"] == pytest.approx(1)
    assert all(v == pytest.approx(1) for k, v in p.items() if k.startswith("razao_amp_"))
    ea = np.mean([C.propriedades(cj, C.fiacao(cj, "angular", s))["erro_vetor_PFNd_left_h1"] for s in SEMS])
    er = np.mean([C.propriedades(cj, C.fiacao(cj, "referencia", s))["erro_vetor_PFNd_left_h1"] for s in SEMS])
    assert ea < er


def test_tabela_de_estratos_soma_o_bloco():
    for cj in C.CJS:
        for fam in FAMILIAS:
            t = C.tabela_estratos(cj, fam)
            r = C.resumo_estratos(t)
            assert r["arestas"] == len(C.bloco(cj)) and t["sinapses"].sum() == C.bloco(cj)["syn_count"].sum()
            assert 0 < r["fracao_alterada_esperada"] <= r["fracao_arestas_permutaveis"] <= 1
        assert C.resumo_estratos(C.tabela_estratos(cj, "referencia"))["estratos"] == 4


def test_fracao_alterada_esperada_confere_com_simulacao():
    t = C.tabela_estratos("malecns", "angular")
    obs = np.mean([C.propriedades("malecns", C.fiacao("malecns", "angular", s))["fracao_arestas_alteradas"] for s in range(24901, 24909)])
    assert obs == pytest.approx(C.resumo_estratos(t)["fracao_alterada_esperada"], abs=0.03)


# ------------------------------------------------------------------------------------------------ sementes, cobertura e reprodução
def test_sementes_ineditas_disjuntas_e_tarefas_completas():
    usadas = [s for k in C.CFG["sementes"] for s in C.sementes(k)]
    assert len(usadas) == len(set(usadas)) and min(usadas) >= 23001 and max(usadas) <= 24999
    raiz = Path(C.RAIZ)
    padrao = re.compile(r"\b2[34][0-9]{3}\b")
    proprios = ("controle_fase.yaml", "controle_fase.py", "limite_tonica.yaml")           # limite_tonica recalibra de propósito as mesmas redes
    for pasta in ("config", "src", "scripts"):
        for f in (raiz / pasta).rglob("*"):
            if f.suffix in (".py", ".yaml") and f.name not in proprios:
                achados = {int(x) for x in padrao.findall(f.read_text(encoding="utf-8", errors="ignore"))}
                assert not achados & set(usadas), f
    t = C.tarefas()
    assert len(t) == len(set(t)) == 2 + 2 * sum(C.CFG["familias"][f]["redes"] for f in FAMILIAS)
    for f in FAMILIAS:
        s = {x[2] for x in t if x[1] == f}
        assert s == set(C.sementes(C.CFG["familias"][f]["sementes"])) and all(sum(x[1] == f and x[2] == y for x in t) == 2 for y in s)


@pytest.mark.parametrize("cj", C.CJS)
def test_reproduz_D_publicado(cj):
    r = C._rede((cj, "medida", -1, True))
    x = next(y for y in r["linhas"] if y["comparacao"] == "B")
    ref = pd.read_csv(C.RAIZ / "resultados/interface_fiacao/final/regime.csv.gz")
    ref = ref[(ref["conjunto"] == cj) & (ref["familia"] == "medida") & (ref["comparacao"] == "B") & (ref["leitura"] == "L3")].iloc[0]
    for m in ("erro_cruzeiro", "erro_geral", "angulo_cruzeiro", "erro_tras"):
        assert x[m] == pytest.approx(ref[m], rel=1e-6)
    assert x["fracao_arestas_alteradas"] == 0


def test_piloto_nao_devolve_erros(monkeypatch):
    monkeypatch.setattr(N, "avaliar", lambda *a, **k: {"erro_cruzeiro": 1.0, "erro_geral": 2.0})
    r = C._rede(("hemibrain", "angular", SEMS[0], False))
    assert all("erro_cruzeiro" not in y and "erro_geral" not in y for y in r["linhas"])


def test_execucao_exige_registro(monkeypatch):
    monkeypatch.setitem(C.CFG, "status", "rascunho")
    with pytest.raises(PermissionError):
        C.executar(1)


def _dobro(t):
    return {"y": 2 * t[0]}


def test_lotes_retomam_e_recusam_outra_lista(tmp_path):
    assert [r["y"] for r in C.em_lotes(_dobro, [(1,), (2,), (3,)], 2, tmp_path)] == [2, 4, 6]
    (tmp_path / "00002.json").unlink()
    assert [r["y"] for r in C.em_lotes(_dobro, [(1,), (2,), (3,)], 2, tmp_path)] == [2, 4, 6]
    with pytest.raises(RuntimeError):
        C.em_lotes(_dobro, [(9,), (2,), (3,)], 1, tmp_path)


# ------------------------------------------------------------------------------------------------ agregação e decisões com dados sintéticos
def _df(d, ang, ref, cjs=("hemibrain", "malecns"), metricas=("erro_cruzeiro", "erro_geral")):
    rng, linhas = np.random.default_rng(3), []
    for cj in cjs:
        linhas.append({"conjunto": cj, "familia": "medida", "semente": -1, "comparacao": "B", **{m: d for m in metricas}})
        for fam, mu in (("angular", ang), ("referencia", ref)):
            for s in range(200):
                linhas.append({"conjunto": cj, "familia": fam, "semente": s, "comparacao": "B", **{m: mu + 0.1 * rng.standard_normal() for m in metricas}})
    return pd.DataFrame(linhas)


@pytest.mark.parametrize("ang,leitura", [(2.2, "explica_toda"), (6.0, "explica_parte"), (10.0, "nao_explica"), (12.5, "inconclusiva")])
def test_leituras_registradas(ang, leitura):
    r = C.analisar(_df(2.0, ang, 10.0))
    for m in C.AV["metricas"]:
        assert r["principal"][m]["leitura_geral"] == leitura
        x = r["principal"][m]["por_conjunto"]["hemibrain"]
        assert x["Q2_D_contra_referencia"]["classe"] == "superior"
        assert x["Q3_referencia_menos_angular"]["delta"] == pytest.approx(10.0 - ang, abs=0.05)


def test_fracao_explicada_e_ic():
    r = C.analisar(_df(2.0, 6.0, 10.0))["principal"]["erro_cruzeiro"]["por_conjunto"]["malecns"]
    f = r["Q4_fracao_explicada"]
    assert f["fracao"] == pytest.approx(0.5, abs=0.01) and f["ic95"][0] < f["fracao"] < f["ic95"][1] and f["interpretavel"]
    assert r["Q1_D_contra_angular"]["p"] == pytest.approx(1 / 201) and r["Q1_D_contra_angular"]["p_holm"] == pytest.approx(2 / 201)


def test_diferenca_familias_deterministica():
    a, b = np.linspace(1, 3, 50), np.linspace(4, 9, 60)
    x, y = C.diferenca_familias(0.5, a, b), C.diferenca_familias(0.5, a, b)
    assert x == y and x["delta"] == pytest.approx(np.median(b) - np.median(a)) and x["ic95_delta"][0] < x["delta"] < x["ic95_delta"][1]


def test_leitura_difere_entre_conjuntos():
    d = pd.concat([_df(2.0, 2.2, 10.0, ("hemibrain",)), _df(2.0, 10.0, 10.0, ("malecns",))])
    r = C.analisar(d)["principal"]["erro_cruzeiro"]
    assert r["leitura_geral"] == "difere_entre_conjuntos" and r["classes_gerais"]["Q2_D_contra_referencia"] == "superior"


def test_conferencia_acusa_cobertura_incompleta(monkeypatch):
    monkeypatch.setattr(C, "tarefas", lambda familias=None: [("hemibrain", "medida", -1, True), ("hemibrain", "angular", 1, True)])
    monkeypatch.setattr(C, "CJS", ["hemibrain"])
    ref = pd.read_csv(C.RAIZ / "resultados/interface_fiacao/final/regime.csv.gz")
    d = ref[(ref["conjunto"] == "hemibrain") & (ref["familia"] == "medida") & (ref["comparacao"] == "B") & (ref["leitura"] == "L3")].iloc[0]
    base = {"conjunto": "hemibrain", "comparacao": "B", "erro_cruzeiro": d["erro_cruzeiro"], "erro_geral": d["erro_geral"]}
    df = pd.DataFrame([{**base, "familia": "medida", "semente": -1, "sha256": "d"}, {**base, "familia": "angular", "semente": 1, "sha256": "x"}])
    assert all(C.conferir(df).values())
    assert not C.conferir(df.iloc[:1])["cobertura_completa"]
    assert not C.conferir(df.assign(sha256="d"))["nenhuma_igual_a_D"]
