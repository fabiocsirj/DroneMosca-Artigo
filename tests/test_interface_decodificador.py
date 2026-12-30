"""Decodificadores do diagnóstico pós-hoc."""
import json

import numpy as np
import pytest

import h2_substrato as h
import interface_decodificador as Q
import interface_nulos as N
import interface_pareada as P


def test_fase_funcional_recupera_a_fase():
    H, f = np.random.default_rng(0).uniform(0, 360, 200), np.array([10.0, 130.0, -80.0])
    r = 5 + 3 * np.cos((H - f[:, None]) * np.pi / 180) + 0.5 * np.cos(2 * H * np.pi / 180)
    assert Q.fases_funcionais(r, H) / np.pi * 180 == pytest.approx(f, abs=3)


def test_otimo_linear_e_o_melhor_sob_o_ruido_declarado():
    rng = np.random.default_rng(1)
    v = np.exp(1j * rng.uniform(0, 6.28, 400))
    F = np.stack([v.real, v.imag, 0.01 * v.real, np.ones(400)])
    dp, w = np.array([0.5, 0.5, 0.0001, 0.0]), np.ones(400)

    def esperado(c):
        return np.mean(np.abs((c @ F)[0] + 1j * (c @ F)[1] - v) ** 2) + (c ** 2 @ dp ** 2).sum()
    a, b = Q.otimo_linear(F, v, w, dp, 1e-12), Q.otimo_linear(F, v, w, 0 * dp, 1e-9)
    assert esperado(a) < esperado(b) and all(esperado(a) <= esperado(a + 0.01 * rng.standard_normal(a.shape)) for _ in range(20))
    assert abs(a[0, 2]) > abs(a[0, 0])                                     # prefere o canal fraco e limpo


@pytest.mark.skipif(not (P.SAIDA / "etapa3_interfaces.json").exists(), reason="sem interfaces")
def test_sem_ruido_reproduz_l3_da_etapa3():
    import pandas as pd
    fs = json.loads((P.SAIDA / "etapa3_interfaces.json").read_text(encoding="utf-8"))["fiacoes"]
    f = next(x for x in fs if x["conjunto"] == "hemibrain" and x["familia"] == "medida")
    y = next(z for z in Q._uma(f) if z["decodificador"] == "L3" and z["ruido_rel"] == 0)
    d = pd.read_csv(P.SAIDA / "etapa3_nulos.csv.gz").query("conjunto=='hemibrain' and familia=='medida' and leitura=='L3' and comparacao=='B'").iloc[0]
    assert y["erro_cruzeiro"] == pytest.approx(d["erro_cruzeiro"], rel=1e-4) and y["erro_geral"] == pytest.approx(d["erro_geral"], rel=1e-4)
