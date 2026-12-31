"""Experimento 2.2: pesos, custos, separação da avaliação, orçamento, reprodução da referência, cobertura e agregação."""
import copy
import gzip
import json

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize

import calibracao_direcional as C
import h2_substrato as h
import interface_comparacao as K
import interface_execucao as X
import interface_leitura as Le
import interface_nulos as N
import interface_pareada as P
import interface_prospectiva as R
import interface_soma as I

EQ, RE = C.CFG["base"]["equilibrado"], C.CFG["base"]["relativo"]


# ------------------------------------------------------------------------------------------------ pesos e custos
@pytest.mark.parametrize("parte", [0, 1])
def test_pesos_originais_e_equilibrados(parte):
    a = N._dados()[parte]
    w, c = K.pesos(a), a["cruzeiro"]
    assert w[c][0] / w[~c][0] == pytest.approx(30.864, abs=1e-3) and w[c].sum() / w.sum() == pytest.approx(0.8853, abs=1e-4)
    for o in (EQ, RE):
        p, g = C.ponderar(a, o), C.grupos(a, 12)
        assert p.sum() == pytest.approx(1) and (p > 0).all()
        assert np.allclose(np.bincount(g, p, 13), 1 / 13)                                # 12 direções e o repouso com o mesmo total
        assert p[c].sum() < 1 / 13                                                       # o cruzeiro divide o peso da frente com as manobras dela
    p = C.ponderar(a, C.OBJETIVOS["relativo_sem_repouso"])
    assert (p[a["v"] == 0] == 0).all() and np.allclose(np.bincount(C.grupos(a, 12), p, 13)[:12], 1 / 12)
    assert np.allclose(C.ponderar(a, C.OBJETIVOS["relativo_amostras_iguais"]), 1 / 200)


def test_setores_centrados_e_so_o_repouso_exato_fica_sem_direcao():
    a = {"th": np.array([0, 14.9, 15.1, 345.1, 344.9, 180, 90, 90.0]), "v": np.array([1, 1, 1, 1, 1, 1, 1e-9, 0.0])}
    assert C.grupos(a, 12).tolist() == [0, 0, 1, 0, 11, 6, 3, 12]
    with pytest.raises(ValueError):
        C.ponderar(a, EQ)                                                                # setor vazio não passa em silêncio


def test_velocidade_quase_nula_nao_divide_por_zero():
    a = {"v": np.array([0.0, 1e-12, 1.0, 3.0, 12.0]) / I.VP}
    assert np.allclose(C.denominador(a, RE), [3, 3, 3, 3, 12]) and np.allclose(C.denominador(a, C.OBJETIVOS["relativo_v0_1.5"]), [1.5, 1.5, 1.5, 3, 12])


def test_custo_relativo_e_o_erro_multidirecional_da_avaliacao():
    """Aplicado a uma grade com as mesmas direções e rapidez, o custo relativo sem repouso é exatamente o erro do artigo; o quadrático não é."""
    g, sg, rng = N.grades(), -1.0, np.random.default_rng(0)
    m = (g["parte"] != "cruzeiro") & (g["v"] * I.VP < 12.5)
    a, v = {k: g[k][m] for k in ("H", "th", "v")}, I.verdade(g["H"], g["th"], g["v"], sg)
    est = v + rng.normal(size=len(v)) + 1j * rng.normal(size=len(v))
    assert C.custo(C.OBJETIVOS["relativo_sem_repouso"], est[m], a, sg) == pytest.approx(N.medir(est, sg)["erro_geral"])
    er = np.abs(est - v)[m]
    rel_quadratico = 100 * np.sqrt(C.ponderar(a, C.OBJETIVOS["relativo_sem_repouso"]) @ (er / C.denominador(a, RE)) ** 2)
    assert rel_quadratico > N.medir(est, sg)["erro_geral"] * 1.02                         # raiz do quadrado relativo não é média das normas relativas


# ------------------------------------------------------------------------------------------------ otimização
def _problema(s: int, ruido: float = 1.0) -> tuple:
    rng, a = np.random.default_rng(s), N._dados()[0]
    v = I.verdade(a["H"], a["th"], a["v"], -1.0)
    F = np.stack([v.real, v.imag, *rng.uniform(0.1, 0.8, (4, len(v)))]) / 20 + ruido * rng.standard_t(2, (6, len(v))) / 40
    return F, v, a


@pytest.mark.parametrize("s", range(4))
def test_media_das_normas_chega_ao_otimo_certificado(s):
    F, v, a = _problema(s)
    w = C.ponderar(a, RE) / C.denominador(a, RE)
    f = lambda c: float(w @ np.abs((np.reshape(c, (2, 6)) @ F)[0] + 1j * (np.reshape(c, (2, 6)) @ F)[1] - v))  # noqa: E731
    coef, d = C.minima_norma(F, v, w)
    assert -1e-12 < d["lacuna_dual"] < 1e-7
    assert f(coef) <= minimize(f, coef.ravel(), method="Powell", options={"maxiter": 20}).fun * (1 + 1e-6)
    ls = Le.ajustar("calibrada", F, v, C.ponderar(a, RE) / C.denominador(a, RE) ** 2)       # mínimos quadrados RELATIVOS: outro estimador
    assert f(coef) < f(ls) * (1 - 1e-4)


def test_otimizacao_recupera_a_solucao_exata_e_aceita_posto_deficiente():
    F, v, a = _problema(9, 0.0)
    coef, _ = C.minima_norma(F, v, C.ponderar(a, RE))
    assert np.abs((coef @ F)[0] + 1j * (coef @ F)[1] - v).max() < 1e-6
    F, v, a = _problema(3)
    F[5] = 0.0                                                                           # população calada
    F[4] = F[3]                                                                          # populações iguais
    coef, d = C.minima_norma(F, v, C.ponderar(a, RE))
    assert np.isfinite(coef).all() and d["lacuna_dual"] < 1e-7


@pytest.mark.parametrize("nome", ["equilibrado", "relativo", "equilibrado_sem_repouso", "relativo_amostras_iguais"])
def test_ajuste_minimiza_o_mesmo_custo_da_selecao(nome):
    F, v, a = _problema(5)
    o, rng = C.OBJETIVOS[nome], np.random.default_rng(1)
    coef, _ = C.ajustar(o, F, a, -1.0)
    med = lambda c: C.custo(o, (c @ F)[0] + 1j * (c @ F)[1], a, -1.0)  # noqa: E731
    assert all(med(coef) <= med(coef * (1 + e * rng.normal(size=(2, 6)))) for e in (1e-1, 1e-2, 1e-3) for _ in range(20))
    outro = C.ajustar(C.OBJETIVOS["missao"], F, a, -1.0)[0]
    assert med(coef) < med(outro)


# ------------------------------------------------------------------------------------------------ seleção e orçamento
def test_selecao_missao_e_a_regra_original():
    rng = np.random.default_rng(0)
    for _ in range(200):
        c = [{"fracao": f, "alvo": al, "convergiu": rng.random() > 0.1, "J_m": float(rng.uniform(50, 54))} for f in (0, .25, .5, .75, 1) for al in ("todos", "pfn")]
        c = [{**x, "selecao": x["J_m"]} for x in c]
        if any(x["convergiu"] for x in c):
            assert C.selecionar(c, C.OBJETIVOS["missao"]) == K.selecionar(c)
    assert C.EMPATE["quadratico"] == pytest.approx(1 / 226.6667) and C.EMPATE["norma_relativa"] == pytest.approx(100 / (226.6667 * 12))
    c = [{"fracao": 0.5, "alvo": "todos", "convergiu": True, "selecao": 10.02}, {"fracao": 1.0, "alvo": "pfn", "convergiu": True, "selecao": 10.0}]
    assert C.selecionar(c, RE)["fracao"] == 0.5 and C.selecionar(c, C.OBJETIVOS["relativo_sem_empate"])["fracao"] == 1.0
    assert C.selecionar([{**c[0], "convergiu": False}], RE) is None


def test_orcamento_e_fiacoes_sao_os_originais():
    ids = P.sementes("calibracao")
    assert len(ids) == 80 and [len(a["v"]) for a in N._dados()] == [200, 200]
    aj, sel = N._dados()
    assert all(np.array_equal(aj[k], K.amostras(ids[:40])[k]) and np.array_equal(sel[k], K.amostras(ids[40:])[k]) for k in aj)
    t = C.tarefas()
    o = pd.read_csv(C.ORIGINAL / "regime.csv.gz")
    assert len(t) == len(set(t)) == 1606 and {(a, b, -1 if s is None else s) for a, b, s in t} == set(o[C.CHAVE].itertuples(index=False, name=None))
    assert sum(s is not None for *_, s in t) == 1600


def test_amostras_de_calibracao_nao_estao_na_grade():
    g = N.grades()
    G = np.stack([g["H"], g["th"], g["v"]])
    for a in N._dados():
        A = np.stack([a["H"], a["th"], a["v"]])[:, a["v"] > 0]
        assert np.abs(A[:, :, None] - G[:, None]).max(0).min() > 1e-3


# ------------------------------------------------------------------------------------------------ separação da avaliação e reprodução da referência
@pytest.fixture(scope="module", params=[("hemibrain", "medida", None), ("malecns", "medida", None), ("malecns", "uniforme_blocos", None), ("hemibrain", "religado_blocos", 17101)], ids=lambda t: "-".join(map(str, t)))
def calibrada(request):
    def proibido(*_):
        raise AssertionError("a calibração consultou a grade de avaliação")
    mp = pytest.MonkeyPatch()
    for nome in ("grades", "medir", "avaliar"):
        mp.setattr(N, nome, proibido)
    try:
        return json.loads(json.dumps(C._calibrar(request.param), default=float))             # o que vai para o disco
    finally:
        mp.undo()


def test_calibracao_nao_ve_a_grade_e_da_nove_opcoes_a_cada_objetivo(calibrada):
    assert len(calibrada["celulas"]) == 9 and set(calibrada["escolhas"]) == set(C.OBJETIVOS)
    assert {len(c) for c in calibrada["custos"].values()} == {sum(x["convergiu"] for x in calibrada["celulas"].values())}
    assert calibrada["lacuna_dual_max"] <= C.OT["lacuna_dual_max"] and calibrada["gradiente_ls_max"] <= C.OT["gradiente_ls_max"]


def test_referencia_reproduz_o_arquivo_original_e_a_avaliacao_nao_muda_a_escolha(calibrada):
    antes = copy.deepcopy(calibrada)
    r = C._avaliar(calibrada)
    assert calibrada == antes and len(r["linhas"]) == len(C.OBJETIVOS)
    df = pd.DataFrame(r["linhas"])
    o = pd.read_csv(C.ORIGINAL / "regime.csv.gz")
    k = tuple(calibrada[c] for c in C.CHAVE)
    o = o[(o["comparacao"] == "B") & (o[C.CHAVE].apply(tuple, axis=1) == k)].iloc[0]
    m = df[df["objetivo"] == "missao"].iloc[0]
    assert m["fracao"] == o["fracao"] and m["alvo"] == o["alvo"] and m["custo_selecao"] == pytest.approx(o["J_m"], rel=1e-6)
    for c in ("erro_geral", "erro_cruzeiro", "erro_lateral", "erro_tras", "repouso_m_s"):
        assert m[c] == pytest.approx(o[c], rel=1e-6)
    inf = {tuple(z[c] for c in C.CHAVE): z for z in json.loads(gzip.decompress((C.ORIGINAL / "interfaces.json.gz").read_bytes()))}[k]
    assert inf["sha256"] == calibrada["sha256"] and np.allclose(inf["interfaces"]["L3"]["coef"], calibrada["escolhas"]["missao"]["coef"], rtol=1e-6)


# ------------------------------------------------------------------------------------------------ cobertura, agregação e retomada
def _original() -> pd.DataFrame:
    o = pd.read_csv(C.ORIGINAL / "regime.csv.gz")
    return o[o["comparacao"] == "B"]


def _tabela() -> pd.DataFrame:
    o = _original()
    return pd.concat([o.assign(objetivo=k) for k in C.OBJETIVOS], ignore_index=True)


def test_agregacao_do_objetivo_missao_e_a_decisao_original():
    ref = json.loads((C.ORIGINAL / "decisao_estagio1_regime.json").read_text(encoding="utf-8"))["decisoes"]
    r = C.analisar(_tabela())
    for m in C.DEC["metricas"]:
        x = r[f"missao|{m}"]
        assert x["decisao"] == ref[m]["decisao"] and x["vantagem"] == "persiste"
        for cj in C.CJS:
            for f in C.DEC["familias"]:
                a, b = x["por_conjunto"][cj][f], ref[m]["por_conjunto"][cj][f]
                assert a["nulos_ate_D"] == b["nulos_ate_D"] == 0 and a["p_holm"] == pytest.approx(4 / 201)
                assert a["ganho"] == pytest.approx(b["ganho"], rel=1e-6) and np.allclose(a["ic95"], b["ic95"], rtol=1e-6)
        assert set(r[f"relativo|{m}"]["decisao_mudanca"].values()) == {"equivalente"}         # tabelas idênticas: mudança zero


def test_decidir_de_ponta_a_ponta_com_o_arquivo_original(tmp_path, monkeypatch):
    """Interfaces e erros do original no lugar dos novos: a reprodução dá diferença zero, e uma rede alterada bloqueia a decisão."""
    o = _original()
    df = pd.concat([o.assign(objetivo=k, custo_ajuste=0.0, custo_selecao=o["J_m"]) for k in C.OBJETIVOS], ignore_index=True)
    xs = [{**{k: z[k] for k in (*C.CHAVE, "sha256")}, "celulas": list(range(9)), "lacuna_dual_max": 0.0, "gradiente_ls_max": 0.0, "escolhas": {"missao": {"coef": z["interfaces"]["L3"]["coef"]}}}
          for z in json.loads(gzip.decompress((C.ORIGINAL / "interfaces.json.gz").read_bytes()))]
    monkeypatch.setattr(C, "SAIDA", tmp_path)
    (tmp_path / "interfaces.json.gz").write_bytes(gzip.compress(json.dumps(xs).encode()))
    C._csv(df.drop(columns=["J_m", "comparacao", "leitura"]), "redes.csv.gz")
    r = C.decidir()
    assert all(r["conferencias"].values()) and max(r["reproducao"]["maior_diferenca_relativa"].values()) < 1e-8 and r["reproducao"]["redes"] == 1606
    x = pd.read_csv(tmp_path / "tabela_contrastes.csv")
    assert len(x) == len(C.OBJETIVOS) * 2 * 2 * 4 and len(pd.read_csv(tmp_path / "tabela_direcoes.csv")) == len(C.OBJETIVOS) * 2 * 7
    df.loc[(df["objetivo"] == "missao") & (df["semente"] == 17120) & (df["familia"] == "religado_graus"), "erro_geral"] *= 1.001
    C._csv(df.drop(columns=["J_m", "comparacao", "leitura"]), "redes.csv.gz")
    with pytest.raises(RuntimeError):
        C.decidir()
    assert json.loads((tmp_path / "decisao.json").read_text(encoding="utf-8"))["decisoes"] is None


def test_mudanca_e_pareada():
    rng = np.random.default_rng(0)
    x0 = rng.normal(120, 20, 200)
    r = C.mudanca(20.0, x0, 15.0, x0 - 30)
    assert r["mudanca"] == pytest.approx(-25) and np.allclose(r["ic95"], -25) and r["classe"] == "diminui"
    assert r["mudanca_mediana_controles"] == pytest.approx(-30) and r["mudanca_D"] == -5 and r["fracao_mantida"] == pytest.approx((np.median(x0) - 45) / (np.median(x0) - 20))
    assert C.mudanca(20.0, x0, 20.0, x0 + 5)["classe"] == "aumenta" and C.mudanca(20.0, x0, 20.0, x0 + 0.1)["classe"] == "equivalente"
    solto = R.ganho_fiacoes(20.0, x0)["ic95"]
    assert np.ptp(C.mudanca(20.0, x0, 20.0, x0 + rng.normal(5, 0.1, 200))["ic95"]) < 0.2 * np.ptp(solto)
    with pytest.raises(ValueError):
        C.mudanca(20.0, x0, 20.0, x0[:-1])


def test_vantagem_resume_as_quatro_familias():
    f = C.DEC["familias"]
    assert C.vantagem(dict.fromkeys(f, "superior")) == "persiste" and C.vantagem(dict.fromkeys(f, "nao_inferior")) == "nao_persiste"
    assert C.vantagem({**dict.fromkeys(f, "superior"), f[0]: "inconclusiva"}) == "parcial"


def test_conferencia_acusa_rede_faltando_ou_repetida():
    df = _tabela()
    rep = pd.DataFrame({"mesma_fiacao": [True], "pareada": True, "mesma_opcao": True, "dif_erro_geral": 0.0})
    xs = [{"conjunto": "a", "sha256": "b", "celulas": range(9), "lacuna_dual_max": 0.0, "gradiente_ls_max": 0.0}]
    assert all(C.conferir(df, xs, rep).values())
    assert not C.conferir(df.drop(index=df[df["semente"] == 17150].index[0]), xs, rep)["cobertura_completa"]
    assert not C.conferir(pd.concat([df, df[df["semente"] == 17150].head(1)]), xs, rep)["cobertura_completa"]
    assert not C.conferir(df[~((df["familia"] == "uniforme_blocos") & (df["objetivo"] == "relativo"))], xs, rep)["cobertura_completa"]
    assert not C.conferir(df, xs, rep.assign(dif_erro_geral=1e-5))["erros_do_original_reproduzidos"]
    assert not C.conferir(df, [{**xs[0], "lacuna_dual_max": 1e-3}], rep)["otimo_certificado"]


def _eco(t):
    return {"t": t, "pid": __import__("os").getpid(), "h": __import__("time").time()}


def test_lotes_retomam_sem_refazer_e_recusam_outra_configuracao(tmp_path, monkeypatch):
    a = C.em_lotes(_eco, [1, 2, 3], 2, tmp_path)
    (tmp_path / "00001.json").unlink()
    b = C.em_lotes(_eco, [1, 2, 3], 2, tmp_path)
    assert [x["t"] for x in b] == [1, 2, 3] and a[0] == b[0] and a[2] == b[2] and a[1] != b[1]
    monkeypatch.setattr(C, "impressao", lambda: {"outra": 1})
    with pytest.raises(RuntimeError):
        C.em_lotes(_eco, [1, 2, 3], 2, tmp_path)


def test_originais_intactos_e_calibracao_nao_se_repete(tmp_path, monkeypatch):
    X.exigir_congelamento()
    assert all(X._sha(C.RAIZ / a) == s for a, s in C.CFG["herda"].items())
    monkeypatch.setattr(C, "SAIDA", tmp_path)
    (tmp_path / "interfaces.json.gz").write_bytes(b"")
    with pytest.raises(FileExistsError):
        C.calibrar(1)
    assert h.config_conjunto("malecns")["sigma_lateral"] == -1
