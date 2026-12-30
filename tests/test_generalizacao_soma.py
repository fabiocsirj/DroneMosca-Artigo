"""Generalização da soma vetorial (config/generalizacao_soma.yaml): fiações, leituras, regras de decisão e bloqueios, sem simular o protocolo."""
import numpy as np
import pandas as pd
import pytest

import generalizacao_soma as G
import interface_leitura as Le
import interface_nulos as N
import interface_soma as I


def _faixas(nomes):
    return [range(G.CFG["sementes"][k]["inicio"], G.CFG["sementes"][k]["inicio"] + G.CFG["sementes"][k]["n"]) for k in nomes]


def test_sementes_novas_disjuntas_e_fora_das_reservadas():
    novas = ["nulos", "perturbacao_030", "perturbacao_015", "perturbacao_050", "perturbacao_blocos_030", "mecanismo_blocos", "mecanismo_transplante", "ruido", "voos"]
    todas = [s for r in _faixas(novas) for s in r]
    assert len(todas) == len(set(todas))
    reservadas = set(range(15501, 16301)) | set(range(17101, 17301))
    assert not set(todas) & reservadas and min(todas) >= 19001 and max(todas) <= 21400
    assert not set(todas) & {s for r in _faixas(["calibracao", "ensaio_voos", "ensaio_nulos"]) for s in r}


def test_perturbacao_multiplicativa_dentro_da_faixa():
    a = N.arestas("hemibrain")[0]
    for forma, distintos in (("aresta", len(a)), ("bloco", N.blocos("hemibrain", False).max() + 1)):
        p = G.fiacao(G.tarefa("hemibrain", "perturbada", 19301, amplitude=0.3, forma=forma))
        u = p["syn_count"].to_numpy() / a["syn_count"].to_numpy()
        assert u.min() >= 0.7 and u.max() <= 1.3 and len(np.unique(np.round(u, 12))) == distintos
        assert (p[["pre_pt_root_id", "post_pt_root_id"]].to_numpy() == a[["pre_pt_root_id", "post_pt_root_id"]].to_numpy()).all()
    g = N.blocos("hemibrain", False)
    p = G.fiacao(G.tarefa("hemibrain", "perturbada", 19551, amplitude=0.3, forma="bloco"))
    u = p["syn_count"].to_numpy() / a["syn_count"].to_numpy()
    assert all(np.ptp(u[g == k]) < 1e-12 for k in np.unique(g))


def test_manipulacao_por_bloco_so_mexe_no_grupo():
    a = N.arestas("malecns")[0]["syn_count"].to_numpy()
    for b in G.GRUPOS:
        m = G.mascara_grupo("malecns", b)
        for acao in ("embaralhar", "uniformizar"):
            x = G.fiacao(G.tarefa("malecns", f"{acao}_{b}", 19601))["syn_count"].to_numpy()
            assert (x[~m] == a[~m]).all() and x[m].sum() == pytest.approx(a[m].sum())
    assert sum(G.mascara_grupo("malecns", b).sum() for b in G.GRUPOS) == len(a)            # os quatro grupos cobrem todas as arestas


def test_transplante_devolve_o_bloco_medido():
    tipo = N.arestas("hemibrain")[1]
    x = G.fiacao(G.tarefa("hemibrain", "transplante_PFN_hdb", 19621))
    m = x["pre_pt_root_id"].map(tipo).isin(["PFNd", "PFNv"]) & (x["post_pt_root_id"].map(tipo) == "hDeltaB")
    med = N.arestas("hemibrain")[0][G.mascara_grupo("hemibrain", "PFN_hdb")]
    assert N.assinatura(x[m]) == N.assinatura(med)
    nulo = N.fiacao("hemibrain", "religado_graus", 19621)
    assert N.assinatura(x[~m]) == N.assinatura(nulo[~(nulo["pre_pt_root_id"].map(tipo).isin(["PFNd", "PFNv"]) & (nulo["post_pt_root_id"].map(tipo) == "hDeltaB"))])


def test_totais_iguais_por_hdb():
    t = G.tarefa("flywire", "totais_hdb_iguais", 19621)
    c = G.circuito(t, G.fiacao(t))
    ip, ih = I._indices(c)
    s = c.base.toarray()[np.ix_(ih, ip)].sum(axis=1)
    assert s.std() / s.mean() < 1e-12


def test_fase_da_fiacao_e_leitura_LW():
    """Com a fase anatômica no lugar da fase da fiação, LW é exatamente L3; em D, a fase da fiação acompanha a anatômica."""
    cj = "hemibrain"
    t = G.tarefa(cj, "medida")
    circ, cfg = G.circuito(t, G.fiacao(t)), N.h.config_conjunto(cj)
    x = N.calibracao_84(cj, "D")
    rede = Le.RedeLida(circ, x["parametros"], cfg, x["alvo"])
    assert (rede.c.neuronios["root_id"].to_numpy() == circ.neuronios["root_id"].to_numpy()).all()
    r = N.estados(rede, N._dados()[0])["r"]
    assert np.abs(G.atributos("LW", rede, r, circ.neuronios["fase"].to_numpy(float)) - G.atributos("L3", rede, r, None)).max() < 1e-12
    _, ih = I._indices(circ)
    assert G.propriedades(t, circ, None)["alinhamento_fase_fiacao"] > 0.9 and np.isnan(G.fase_fiacao(circ)).sum() == circ.n - len(ih)


@pytest.mark.parametrize("ic,classe", [([1.2, 3], "superior"), ([-0.5, 0.9], "equivalente"), ([0.2, 2], "nao_inferior"), ([-3, -1.1], "inferior"), ([-2, 2], "inconclusiva")])
def test_classes_iguais_as_do_pr89(ic, classe):
    import interface_prospectiva as R
    assert G.classificar(ic, 1.0) == classe == R.classificar(ic, 1.0)


def _df(d, nulos, cjs=("hemibrain", "malecns")):
    x = [{"conjunto": c, "familia": "medida", "erro_cruzeiro": d} for c in cjs]
    return pd.DataFrame(x + [{"conjunto": c, "familia": f, "erro_cruzeiro": e} for c in cjs for f, v in nulos.items() for e in v])


def test_estagio1_superior_e_posicao():
    rng = np.random.default_rng(0)
    bom = G.estagio1(_df(2.0, {f: rng.uniform(15, 30, 100) for f in G.FAMILIAS}), "erro_cruzeiro", ["hemibrain", "malecns"])
    assert set(bom["decisao"].values()) == {"superior"}
    ruim = G.estagio1(_df(20.0, {f: rng.uniform(15, 30, 100) for f in G.FAMILIAS}), "erro_cruzeiro", ["hemibrain", "malecns"])
    assert "superior" not in ruim["decisao"].values()
    um = G.estagio1(_df(2.0, {f: np.r_[1.0, 1.5, rng.uniform(15, 30, 98)] for f in G.FAMILIAS}), "erro_cruzeiro", ["hemibrain"])   # IC passa, posição não
    assert set(um["decisao"].values()) == {"nao_inferior"}


def test_p1_exige_separacao_e_p2_mede_estabilidade():
    rng = np.random.default_rng(1)
    nul = rng.uniform(15, 30, 100)
    assert G.p1(rng.uniform(2, 4, 100), nul)["classe"] == "superior"
    sobreposto = G.p1(np.r_[rng.uniform(2, 4, 90), rng.uniform(20, 40, 10)], nul)        # mediana boa, mas 10% dos perturbados piores que os nulos
    assert sobreposto["ic95"][0] > 1 and sobreposto["ic95_auc"][0] <= 0.95 and sobreposto["classe"] == "nao_inferior"
    assert G.auc([1, 2], [3, 4]) == 1.0 and G.auc([1, 3], [3, 4]) == pytest.approx(0.875)
    assert G.p2(3.0, rng.uniform(2.9, 3.2, 100))["classe"] == "equivalente"


def test_p2_usa_o_sinal_preregistrado():
    """P2 = mediana(D perturbado) − D (config P.P2_estabilidade): positivo favorece o D original. Errata do sinal até 9b4b8e9."""
    assert G.CFG["P"]["P2_estabilidade"].lstrip().startswith("mediana(D perturbado) − D")
    rng = np.random.default_rng(3)
    piora = G.p2(3.0, rng.uniform(8, 9, 100))                         # a perturbação piora D: D original melhor
    assert piora["ganho"] == pytest.approx(piora["mediana_perturbados"] - 3.0)
    assert piora["ganho"] > 4 and piora["ic95"][0] > 1 and piora["classe"] == "superior"
    melhora = G.p2(9.0, rng.uniform(2, 3, 100))                       # a perturbação melhora D: D original pior
    assert melhora["ganho"] < -5 and melhora["ic95"][1] < -1 and melhora["classe"] == "inferior"
    leve = G.p2(3.0, rng.uniform(3.5, 4.5, 100))                      # piora entre 0 e 2 com IC além da margem: não inferior, não equivalente
    assert 0 < leve["ic95"][0] < 1 < leve["ic95"][1] and leve["classe"] == "nao_inferior"


def test_ganho_cruzado_positivo_quando_D_melhor():
    d = np.full(50, 3.0)
    x = np.full((20, 50), 10.0) + np.random.default_rng(2).normal(0, 1, (20, 50))
    r = G.ganho_cruzado(d, x)
    assert r["ganho"] == pytest.approx(7, abs=0.5) and r["ic95"][0] > 6


def test_execucao_final_bloqueada_em_rascunho(monkeypatch):
    monkeypatch.setitem(G.CFG, "status", "rascunho")
    with pytest.raises(PermissionError):
        G.final("regime", 1)


def test_ensaio_recusa_a_pasta_de_resultados():
    with pytest.raises(ValueError):
        G.ensaio(1, G.SAIDA / "x")


def test_lista_de_tarefas_fixa_e_completa():
    T = G.tarefas_regime(G.sementes_finais())
    assert T == G.tarefas_regime(G.sementes_finais())
    c = pd.DataFrame(T)
    fam = c[c["familia"].isin(G.FAMILIAS) & ~c.get("mecanismo", pd.Series(False, index=c.index)).fillna(False).astype(bool) & c.get("controle").isna()]
    n = fam.groupby(["conjunto", "familia"]).size()
    assert (n.loc["flywire"] == 200).all() and (n.loc["hemibrain"] == 100).all() and (n.loc["malecns"] == 100).all()
    assert not set(fam["semente"]) & set(range(17101, 17301))
    assert ((c["semente"] == G.REPRODUCAO_SEMENTE) == (c.get("controle") == "reproducao") & (c["familia"] != "medida")).all()


def test_conferencia_independente_das_metricas():
    """O script de conferência, sem importar src/camada2, recalcula as métricas das estimativas gravadas (semente de exploração já vista)."""
    import sys
    sys.path.insert(0, str(G.RAIZ / "scripts"))
    import generalizacao_soma_conferencia as C
    i = G._uma(G.tarefa("hemibrain", "medida", guardar=True))["info"]
    assert set(i["metricas_exatas"]) == {"L3", "LW"}
    for le, m in i["metricas_exatas"].items():
        e = np.array(i["estimativas"][le])
        x = C.metricas(e[0], e[1], C.sinal("hemibrain"))
        assert max(abs(x[k] - m[k]) for k in m) < 1e-9
    assert C.classe(1.2, 3, 1) == G.classificar([1.2, 3], 1) and C.holm_passos({"a": 0.01, "b": 0.02}) == G.holm({"a": 0.01, "b": 0.02})
    assert C.auc_mw([1, 3], [3, 4]) == pytest.approx(G.auc([1, 3], [3, 4]))


def _json(f):
    import json
    return json.loads((G.SAIDA / f).read_bytes())


def test_registro_da_errata_p2_guarda_o_original():
    """Integridade dos arquivos publicados: errata_p2.P2_antes é o P2 do JSON original pré-errata (byte a byte o registrado) e não o corrigido."""
    pre, dec = _json("decisao_regime_pre_errata.json"), _json("decisao_regime.json")
    e = dec["errata_p2"]
    assert G._sha(G.SAIDA / "decisao_regime_pre_errata.json") == e["decisao_antes_das_missoes"]["sha256"]
    assert e["P2_antes"] == pre["decisoes"]["P"]["P2"]
    assert e["P2_antes"] != dec["decisoes"]["P"]["P2"]
    assert G._p2_espelhado(e["P2_antes"], dec["decisoes"]["P"]["P2"]) < 1e-6          # o corrigido é o original com o sinal trocado
    assert {k: v for k, v in pre["decisoes"].items() if k != "P"} == {k: v for k, v in dec["decisoes"].items() if k != "P"}
    assert pre["decisoes"]["P"]["P1"] == dec["decisoes"]["P"]["P1"]
    assert e["P2_antes"]["erro_geral"]["decisao"] == "inconclusiva" and dec["decisoes"]["P"]["P2"]["erro_geral"]["decisao"] == "nao_inferior"


def test_errata_p2_nao_aponta_para_o_dicionario_alterado(tmp_path, monkeypatch):
    """Reaplica errata_p2() numa cópia do estado pré-errata, sem simular: P2_antes tem de ser o original, não o novo (alias até 11c8cdb)."""
    import shutil, subprocess
    shutil.copyfile(G.SAIDA / "decisao_regime_pre_errata.json", tmp_path / "decisao_regime.json")
    shutil.copyfile(G.SAIDA / "regime.csv.gz", tmp_path / "regime.csv.gz")
    monkeypatch.setattr(G.subprocess, "run", lambda *a, **k: subprocess.CompletedProcess(a, 0, "", ""))     # sem exigir árvore git limpa
    e = G.errata_p2(tmp_path)
    pre, novo = _json("decisao_regime_pre_errata.json"), G.json.loads((tmp_path / "decisao_regime.json").read_bytes())
    assert (tmp_path / "decisao_regime_pre_errata.json").read_bytes() == (G.SAIDA / "decisao_regime_pre_errata.json").read_bytes()
    assert e["P2_antes"] == pre["decisoes"]["P"]["P2"] != novo["decisoes"]["P"]["P2"]
    assert novo["decisoes"]["P"]["P2"] == _json("decisao_regime.json")["decisoes"]["P"]["P2"]
