"""Reprodução das tabelas do artigo (scripts/tabelas_artigo.py) a partir dos dados arquivados, sem simular nada.

Confere que as Tabelas 7 a 9 recalculadas coincidem com os CSVs de artigo/tabelas, que os valores citados no artigo e no suplemento (S9 a S11)
saem delas e que as tabelas anteriores continuam iguais às publicadas.
"""
import importlib.util
import io
from pathlib import Path

import pandas as pd
import pytest

RAIZ = Path(__file__).resolve().parents[1]
TAB = RAIZ / "artigo" / "tabelas"


@pytest.fixture(scope="module")
def ta():
    spec = importlib.util.spec_from_file_location("tabelas_artigo", RAIZ / "scripts" / "tabelas_artigo.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def igual_ao_publicado(t: pd.DataFrame, nome: str) -> None:
    """Compara com o CSV publicado depois do mesmo arredondamento de gravação (6 algarismos)."""
    pub = pd.read_csv(TAB / f"{nome}.csv")
    rec = pd.read_csv(io.StringIO(t.to_csv(index=False, float_format="%.6g")))
    pd.testing.assert_frame_equal(rec, pub, check_dtype=False)


@pytest.fixture(scope="module")
def t7(ta):
    return ta.calibracao()


@pytest.fixture(scope="module")
def t8(ta):
    return ta.controle_angular()


def test_tabela7_igual_ao_csv_publicado(t7):
    igual_ao_publicado(t7, "tabela7_calibracao")


def test_tabela8_igual_ao_csv_publicado(t8):
    igual_ao_publicado(t8, "tabela8_controle_angular")


def test_tabela7_cobre_objetivos_metricas_conjuntos_e_familias(t7):
    assert len(t7) == 3 * 2 * 2 * 4
    assert not t7.duplicated(["objetivo", "metrica", "conjunto", "rede"]).any()
    novos = t7["objetivo"] != "Original"
    assert t7.loc[novos, "mudanca"].notna().all() and t7.loc[~novos, "mudanca"].isna().all()


def test_tabela7_valores_citados_no_suplemento(t7):
    x = t7.set_index(["objetivo", "metrica", "conjunto", "rede"])
    eq = x.loc[("Equilibrado", "Grade multidirecional", "Hemibrain", "Embaralhamento global")]
    assert (round(eq["D"], 1), round(eq["ganho"], 1), round(eq["ic_inf"], 1), round(eq["ic_sup"], 1)) == (16.5, 42.7, 40.4, 44.7)
    assert (round(eq["mudanca"], 1), round(100 * eq["parcela"])) == (-75.5, 36)
    assert (t7["classe"] == "superior").all()                                     # D superior às quatro famílias em todos os objetivos
    grade = t7[(t7["objetivo"] != "Original") & (t7["metrica"] == "Grade multidirecional")]
    assert (grade["classe_mudanca"] == "diminui").all()
    assert sorted(t7.loc[t7["iguais_ou_menores"] > 0, "rede"]) == ["Religação em blocos", "Religação por graus"]


def test_tabela8_valores_citados_no_suplemento(t8):
    x = t8.set_index(["metrica", "conjunto"])
    g = x.loc[("Grade multidirecional", "Hemibrain")]
    assert (round(g["Q1"], 1), round(g["Q1_ic_inf"], 3), g["Q1_iguais_ou_menores"], g["Q1_classe"]) == (2.9, 2.472, 42, "nao_inferior")
    assert g["leitura"] == "inconclusiva" and g["leitura_geral"] == "difere_entre_conjuntos"
    f = x.loc[("Cruzeiro frontal", "Male CNS")]
    assert (round(f["Q1"], 1), f["Q1_iguais_ou_menores"], round(100 * f["Q4"])) == (2.3, 7, 91)
    assert (x.xs("Cruzeiro frontal")["leitura"] == "explica_parte").all()


def test_limite_inferior_principal_da_grade_abaixo_de_2_5(t8):
    """Errata do relatório docs/controle_fase_resultados.md (README): o limite inferior de Q1 na grade do Hemibrain é 2,472, não acima de 2,5."""
    q1 = t8.set_index(["metrica", "conjunto"]).loc[("Grade multidirecional", "Hemibrain"), "Q1_ic_inf"]
    assert 2 < q1 < 2.5


def test_conferencia_recusa_valor_divergente(ta):
    ta.conferir(1.0000004, 1.0, "tolerância")
    with pytest.raises(AssertionError):
        ta.conferir(1.01, 1.0, "divergente")


@pytest.mark.parametrize("nome,funcao", [("tabela2_composicao", "composicao"), ("tabela4_decodificador", "decodificador"),
                                         ("tabela6_intervencoes", "intervencoes")])
def test_tabelas_anteriores_sem_argumento_continuam_iguais(ta, nome, funcao):
    igual_ao_publicado(getattr(ta, funcao)(), nome)


@pytest.mark.parametrize("nome,funcao", [("tabela3_erros", "erros"), ("tabela5_rapidez", "rapidez"), ("tabelaS3_limite", "limite")])
def test_tabelas_anteriores_do_regime_continuam_iguais(ta, nome, funcao):
    igual_ao_publicado(getattr(ta, funcao)(ta.principal()), nome)


@pytest.fixture(scope="module")
def t9(ta):
    return ta.limite_tonica()


def test_tabela9_igual_ao_csv_publicado(t9):
    igual_ao_publicado(t9.assign(cenario=t9["cenario"].replace("", None)), "tabela9_limite_tonica")


def test_tabela9_cobre_as_comparacoes_sem_mudanca_de_classe(t9):
    assert len(t9) == 2 * (3 * 2 * 4 + 2 * 4 + 2)                                 # métricas × (objetivos e animais, extremos do FlyWire, controle angular)
    assert not t9.duplicated(["medida", "objetivo", "metrica", "conjunto", "rede", "cenario"]).any()
    assert (t9["classe_ate_1"] == t9["classe_ate_6"]).all()


@pytest.mark.parametrize("objetivo,conjunto,grade_1,grade_6,cruzeiro_1,cruzeiro_6", [
    ("Original", "Hemibrain", (94.7, 118.2), (94.6, 114.6), (16.2, 25.2), (14.7, 25.2)),
    ("Original", "Male CNS", (105.6, 127.7), (104.2, 127.7), (18.5, 23.6), (18.2, 23.4)),
    ("Equilibrado", "Hemibrain", (33.9, 71.1), (34.9, 72.2), (56.4, 62.4), (58.2, 63.9)),
    ("Equilibrado", "Male CNS", (39.1, 76.8), (39.4, 77.3), (62.1, 66.2), (61.9, 66.0)),
    ("Relativo", "Hemibrain", (31.8, 71.3), (33.3, 73.2), (54.9, 67.4), (55.9, 68.0)),
    ("Relativo", "Male CNS", (37.7, 77.6), (37.7, 77.7), (66.0, 74.3), (66.0, 73.8)),
    ("Original", "FlyWire", (93.4, 107.6), (92.8, 107.6), (6.1, 15.8), (6.1, 15.8))])
def test_tabela9_faixas_do_artigo(t9, objetivo, conjunto, grade_1, grade_6, cruzeiro_1, cruzeiro_6):
    x = t9[(t9["medida"] == "ganho") & (t9["objetivo"] == objetivo) & (t9["conjunto"] == conjunto)].groupby("metrica")[["diferenca_ate_1", "diferenca_ate_6"]].agg(["min", "max"]).round(1)
    for metrica, um, seis in (("Grade multidirecional", grade_1, grade_6), ("Cruzeiro frontal", cruzeiro_1, cruzeiro_6)):
        assert tuple(x.loc[metrica, "diferenca_ate_1"]) == um and tuple(x.loc[metrica, "diferenca_ate_6"]) == seis


def test_tabela9_residuo_angular_do_artigo(t9):
    x = t9[t9["medida"] == "residuo_angular"].set_index(["metrica", "conjunto"])
    for onde, um, seis in ((("Grade multidirecional", "Hemibrain"), (2.9, 2.5, 3.5), (1.2, 0.5, 2.0)), (("Grade multidirecional", "Male CNS"), (9.3, 8.1, 10.4), (9.2, 7.9, 10.3)),
                           (("Cruzeiro frontal", "Hemibrain"), (3.4, 3.2, 3.6), (3.5, 3.3, 3.7)), (("Cruzeiro frontal", "Male CNS"), (2.3, 2.1, 2.5), (2.3, 2.2, 2.6))):
        for teto, v in (("ate_1", um), ("ate_6", seis)):
            assert tuple(round(x.loc[onde, f"{k}_{teto}"], 1) for k in ("diferenca", "ic_inf", "ic_sup")) == v
    h = x.loc[("Grade multidirecional", "Hemibrain")]
    assert (h["iguais_ou_menores_ate_1"], h["iguais_ou_menores_ate_6"]) == (42, 78)
    assert (round(100 * h["parcela_ate_1"]), round(100 * h["parcela_ate_6"])) == (97, 99)
