"""Reprodução das tabelas do artigo (scripts/tabelas_artigo.py) a partir dos dados arquivados, sem simular nada.

Confere que as Tabelas 7 e 8 recalculadas coincidem com os CSVs de artigo/tabelas, que os valores citados no suplemento (S9 e S10)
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
