"""Regras de decisão da etapa 3 em dados sintéticos; a execução final está bloqueada."""
import numpy as np
import pandas as pd
import pytest

import interface_avaliacao as V
import interface_soma as I

L, N = V.E3["estrategia_principal"], 200


def tabela(erro: dict, sucesso: dict) -> pd.DataFrame:
    """erro e sucesso por (modelo, estratégia); os sorteios do voo são comuns a todos (pareado)."""
    rng, linhas = np.random.default_rng(0), []
    voo, u = rng.normal(0, 1, N), rng.random(N)
    for cond in V.E3["voos"]:
        for cj, nv, e_ in V.celulas():
            ch = (nv, e_)
            ok = u < sucesso.get(ch, 0.8)
            linhas.append(pd.DataFrame({"semente": range(N), "conjunto": cj, "modelo": nv, "estrategia": e_, "condicao": cond,
                                        "erro_vetor": erro.get(ch, 4.0) + voo + rng.normal(0, 0.1, N), **{f"{k}_{f}": ok for k in ("entrou", "parou", "permaneceu") for f in V.rr.FOLGAS}}))
    return pd.concat(linhas, ignore_index=True)


@pytest.mark.skipif(I.CFG["status"] == "congelado", reason="já congelado")
def test_final_bloqueada():
    with pytest.raises(PermissionError):
        V.final(1)
    assert not (I.SAIDA / "decisao.json").exists()


def test_iguais_sao_nao_inferiores_e_correcao_recupera():
    d = V.decidir(tabela({("D", "comum"): 14.0}, {("D", "comum"): 0.4}))
    for c in ("C1", "C4"):
        for g in ("G1_A_convencional", "G2_B_A", "G3_D_B"):
            assert set(d[g][c]["decisao"].values()) == {"nao_inferior"}
        assert d["G4_correcao_em_D"][c]["decisao"] == "recupera" and d["G5_parcela_da_interface"][c]["decisao"] == "maior_parte_da_interface"


def test_pior_que_a_margem_e_inferior_e_no_limite_e_inconclusiva():
    d = V.decidir(tabela({("D", L): 6.0, ("B", L): 4.0, ("D", "comum"): 6.2}, {("D", L): 0.6}))
    g = d["G3_D_B"]["C4"]["decisao"]
    assert g == {"erro": "inferior", "entrada": "inferior", "permanencia": "inferior"}
    assert d["G4_correcao_em_D"]["C4"]["decisao"] == "nao_recupera" and d["G5_parcela_da_interface"]["C4"]["decisao"] == "menor_parte_da_interface"
    assert V.decidir(tabela({("B", L): 5.0}, {}))["G2_B_A"]["C4"]["decisao"]["erro"] == "inconclusiva"


def test_g5_nao_avaliavel_sem_diferenca_a_explicar():
    x = V.decidir(tabela({("D", "comum"): 3.0, ("D", L): 3.0}, {}))["G5_parcela_da_interface"]["C4"]
    assert x["decisao"] == "inconclusiva" and not any(y["avaliavel"] for y in x["por_conjunto"].values())


def test_conferencia_acusa_celula_incompleta_e_sinal_diferente():
    df = tabela({}, {})
    info = pd.DataFrame([{"conjunto": a, "modelo": b, "estrategia": e, "condicao": c, "sinais_sha256": c} for c in V.E3["voos"] for a, b, e in V.celulas()])
    n = {c: N for c in V.E3["voos"]}
    assert all(V.conferir(df, info, n).values())
    assert not V.conferir(df.iloc[1:], info, n)["completa"]
    info.loc[3, "sinais_sha256"] = "outro"
    assert not V.conferir(df, info, n)["sinais_identicos"]
