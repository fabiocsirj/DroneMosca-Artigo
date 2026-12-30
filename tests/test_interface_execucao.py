"""Execução em estágios da etapa 5: bloqueio, retomada e decisões com dados sintéticos."""
import numpy as np
import pandas as pd
import pytest

import interface_execucao as X
import interface_pareada as P


def _dobro(t):
    return {"y": 2 * t[0]}


def test_final_bloqueada_em_todos_os_estagios(tmp_path, monkeypatch):
    """O status é forçado: sem isso, a própria suíte dispararia a avaliação final depois do congelamento."""
    monkeypatch.setitem(P.CFG, "status", "rascunho")
    for e in ("regime", "missoes", "fiacoes"):
        with pytest.raises(PermissionError):
            X.final(e, 1, tmp_path)
    assert not list(tmp_path.iterdir())


def test_lotes_retomam_e_recusam_outra_lista(tmp_path):
    assert [r["y"] for r in X.em_lotes(_dobro, [(1,), (2,), (3,)], 2, tmp_path)] == [2, 4, 6]
    antes = (tmp_path / "00000.json").stat().st_mtime_ns
    (tmp_path / "00002.json").unlink()
    assert [r["y"] for r in X.em_lotes(_dobro, [(1,), (2,), (3,)], 2, tmp_path)] == [2, 4, 6] and (tmp_path / "00000.json").stat().st_mtime_ns == antes
    with pytest.raises(RuntimeError):
        X.em_lotes(_dobro, [(9,), (2,), (3,)], 1, tmp_path)


def test_lotes_recusam_outro_codigo_ou_configuracao(tmp_path, monkeypatch):
    X.em_lotes(_dobro, [(1,)], 1, tmp_path)
    monkeypatch.setattr(X, "impressao", lambda: {"config": "outra"})
    with pytest.raises(RuntimeError):
        X.em_lotes(_dobro, [(1,)], 1, tmp_path)


def test_congelamento_exige_arquivos_intactos(monkeypatch):
    monkeypatch.setitem(P.CFG, "status", "congelado")
    monkeypatch.setitem(X.E5, "congelado", {"src/camada2/interface_execucao.py": "0" * 64})
    with pytest.raises(PermissionError, match="mudou depois"):
        X.exigir_congelamento()


def test_estagios_em_ordem_e_sem_repeticao(tmp_path):
    with pytest.raises(RuntimeError, match="ainda não tem"):
        X.anteriores("missoes", tmp_path)
    (tmp_path / X.DECISAO["regime"]).write_text('{"decisoes": {"a": 1}}')
    assert X.anteriores("missoes", tmp_path)["regime"]["decisoes"] == {"a": 1}
    with pytest.raises(RuntimeError, match="missoes ainda"):                              # o estágio 3 exige também a decisão do 2
        X.anteriores("fiacoes", tmp_path)
    with pytest.raises(FileExistsError):
        X.anteriores("regime", tmp_path)
    (tmp_path / X.DECISAO["regime"]).write_text('{"decisoes": null}')
    with pytest.raises(RuntimeError, match="reprovado"):
        X.anteriores("missoes", tmp_path)


def test_estagios_do_yaml_sao_os_do_protocolo():
    e = X.E5
    assert (e["estagio1"]["realizacoes"], len(e["estagio1"]["familias"]), e["estagio1"]["metricas"]) == (200, 4, ["erro_cruzeiro", "erro_geral"])
    assert e["estagio2"]["voos"] == {"C0": 200, "C1": 800, "C4": 800}
    assert e["estagio3"] == {"realizacoes": 20, "voos": 100, "condicoes": ["C1", "C4"], "decidem": ["erro", "permanencia"]}
    assert e["margens"] == X.V.E3["margens"] and X.V.E3["parcela_min"] == 0.5 and X.F == X.V.F0 == 1.3 and e["lote_voos"] == 50 and e["processos"] == 4


def test_celulas_principais():
    c = X.celulas_principais()
    assert len(c) == 17 and sum(x["estrategia"] == "so_pfn" for x in c) == 2


def _voos(modelo, fam, sem, erro, taxa, rng, n=200):
    out = []
    for cj in X.CJS:
        ok = np.arange(n) < taxa * n
        out.append(pd.DataFrame({"conjunto": cj, "modelo": modelo, "estrategia": "por_modelo_leitura", "familia": fam, "semente_fiacao": sem, "semente": range(n), "condicao": "C4",
                                 "erro_vetor": erro + rng.standard_normal(n), f"entrou_{X.F}": ok, f"permaneceu_{X.F}": ok}))
    return pd.concat(out)


def test_decisao_das_fiacoes_tem_o_sentido_certo():
    rng = np.random.default_rng(0)
    d = _voos("D", "", -1, 4.0, 0.6, rng)
    nu = pd.concat([_voos("nulo", "ruim", s, 20 + rng.standard_normal(), 0.1, rng) for s in range(8)] + [_voos("nulo", "igual", s, 4.0, 0.6, rng) for s in range(8)] + [_voos("nulo", "uniforme", -1, 9.0, 0.2, rng)])
    r = {k: v["decisao"] for k, v in X.decidir_fiacoes(d, nu).items()}
    assert {r[f"ruim|C4|{m}"] for m in X.METR} == {"superior"} and {r[f"igual|C4|{m}"] for m in X.METR} == {"equivalente"} and r["uniforme|C4|erro"] == r["uniforme|C4|permanencia"] == "superior"
    with pytest.raises(ValueError):
        X.decidir_fiacoes(d, nu.iloc[1:])


@pytest.mark.skipif(not (P.SAIDA / "etapa3_interfaces.json").exists(), reason="sem interfaces")
def test_missao_de_nulo_igual_a_da_etapa3():
    import interface_ensaios as E
    ids = P.sementes("desenvolvimento")[:2]
    rot = {"conjunto": "hemibrain", "familia": "religado_graus", "semente_fiacao": 17001, "leitura": "L3"}
    a = E._missao((rot, ids, "C4"))[0]
    b = X._missao(X.tarefas_missoes([X._rot("hemibrain", "nulo", "por_modelo_leitura", "religado_graus", 17001)], E._json("etapa3_interfaces.json")["fiacoes"], ids, "C4")[0])["voos"]
    assert [x["erro_vetor"] for x in b] == list(a["erro_vetor"])


def test_regime_decide_as_duas_metricas():
    """Um nulo igual em cruzeiro e pior no geral não perde a primeira decisão nem ganha a segunda; fiação sem calibração entra na sensibilidade com 100."""
    fam, rng = X.E5["estagio1"]["familias"], np.random.default_rng(2)
    x = [{"conjunto": c, "familia": f, "semente": s, "comparacao": "B", "leitura": "L3", "erro_cruzeiro": 2.0 + rng.uniform(-0.3, 0.3) * (s >= 0), "erro_geral": 20.0 if s < 0 else rng.uniform(80, 120)}
         for c in X.CJS for f, s in [("medida", -1)] + [(f, s) for f in fam for s in range(200)]]
    dec = pd.DataFrame([{k: i[k] for k in (*X.CHAVE, "erro_cruzeiro", "erro_geral")} | {"decodificador": "linear_otimo", "ruido_rel": q} for i in x if i["semente"] != 7 for q in (0.0, 0.01)])
    r = X.decidir_regime(pd.DataFrame(x), dec)
    assert set(r["erro_cruzeiro"]["decisao"].values()) == {"equivalente"} and set(r["erro_geral"]["decisao"].values()) == {"superior"}
    assert r["sensibilidade_relato"]["erro_geral"]["por_conjunto"]["hemibrain"][fam[0]]["n"] == 200
    m = r["sensibilidade_relato"]["erro_geral"]["por_conjunto"]["hemibrain"]
    assert all(m[f]["nulos_ate_D"] == 0 for f in fam)                                    # a fiação sem calibração (100) conta como pior que D


def test_uniforme_sem_voos_discordantes_nao_tem_ic_nulo():
    """Taxas pareadas com fiação única: Bonett–Price, como em G1 a G3. O bootstrap daria um IC de largura zero."""
    rng = np.random.default_rng(0)
    r = X.decidir_fiacoes(_voos("D", "", -1, 4.0, 0.0, rng, 20), _voos("nulo", "uniforme", -1, 4.0, 0.0, rng, 20))["uniforme|C4|permanencia"]
    ic = r["por_conjunto"]["hemibrain"]["ic95"]
    assert ic[1] - ic[0] > 0.1 and r["decisao"] == "inconclusiva"


def _regime_sintetico(n=3):
    fam = X.E5["estagio1"]["familias"]
    x = [{"conjunto": c, "familia": f, "semente": s, "comparacao": k, "leitura": "L3", "erro_cruzeiro": 2.0, "erro_geral": 3.0}
         for c in X.CJS for f, s in [("medida", -1)] + [(f, s) for f in fam for s in range(n)] for k in "AB"]
    i = [{"conjunto": y["conjunto"], "familia": y["familia"], "semente": y["semente"], "sha256": f"{y['familia']}{y['semente']}", "igual_ao_nulo_ei": True} for y in x if y["comparacao"] == "B"]
    return pd.DataFrame(x), i


def test_conferencia_do_regime():
    d, i = _regime_sintetico()
    assert all(X.conferir_regime(d, i, 3, {"outra"}).values())
    assert not X.conferir_regime(d, i, 4, set())["completa"] and not X.conferir_regime(d, i, 3, {"religado_graus1"})["nenhuma_fiacao_exploratoria"]
    e = d.copy()
    e.loc[(e["familia"] == "medida") & (e["comparacao"] == "B"), "erro_geral"] = 3.1
    assert not X.conferir_regime(e, i, 3, set())["D_recalibrado_igual_a_interface_do_estagio2"]
    assert not X.conferir_regime(d, [{**y, "igual_ao_nulo_ei": y["semente"] != 1} for y in i], 3, set())["graus_e_graus_ei_identicos"]
    assert not X.conferir_regime(d, [{**y, "sha256": "x"} for y in i], 3, set())["fiacoes_distintas"]


def test_conferencia_das_missoes_compara_sinais_entre_estagios():
    k = {f"{a}_{f}": True for a in ("entrou", "parou", "permaneceu") for f in P.rr.FOLGAS}
    df = pd.DataFrame([{**X._rot("hemibrain", "nulo", "x", fam, 1), "condicao": "C4", "semente": s, "erro_vetor": 1.0, **k} for fam in "ab" for s in range(4)])
    inf = pd.DataFrame([{"condicao": "C4", "primeira_semente": p, "calibrou": fam == "a", "sinais_sha256": f"s{p}" if fam == "a" else ""} for fam in "ab" for p in (0, 2)])
    ref = pd.DataFrame([{"condicao": "C4", "primeira_semente": p, "calibrou": True, "sinais_sha256": f"s{p}"} for p in (0, 2, 4)])
    assert all(X.conferir_missoes(df, inf, 2, {"C4": 4}, ref).values())                  # sem calibração não tem sinal e não reprova
    assert not X.conferir_missoes(df, inf, 2, {"C4": 4}, ref.assign(sinais_sha256="z"))["sinais_identicos"]
    assert not X.conferir_missoes(df.iloc[1:], inf, 2, {"C4": 4}, ref)["completa"]
    df.loc[0, f"entrou_{X.F}"] = False
    assert not X.conferir_missoes(df, inf, 2, {"C4": 4}, ref)["permaneceu_implica_parou_implica_entrou"]
