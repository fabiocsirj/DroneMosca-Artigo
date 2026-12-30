"""Trajetórias de vários segmentos e medidas de atraso, ângulo e magnitude. Nenhuma semente final."""
import numpy as np
import pytest

import interface_ensaios as X
import interface_pareada as P
import interface_soma as I

S0 = P.sementes("trajetorias")[0]


@pytest.mark.parametrize("tipo", X.E4["trajetorias"]["tipos"])
def test_trajetorias_respeitam_limites_e_o_que_varia(tipo):
    a = X.trajetoria(S0, tipo)
    u = a["vf"] + 1j * a["vd"]
    assert len(u) == 1250 and np.abs(np.diff(a["psi"])).max() <= 4.5 + 1e-9 and np.abs(np.diff(u)).max() <= 0.2 + 1e-9 and np.abs(u).max() <= I.CRUZEIRO + 1e-9
    assert (np.ptp(a["psi"]) > 0) == (tipo in ("rumo", "completo"))
    assert (np.abs(a["vd"]).max() > 1e-6) == (tipo in ("corpo", "completo"))
    assert (np.abs(u).min() < 1e-9) == (tipo == "parada")
    assert np.array_equal(u, (lambda b: b["vf"] + 1j * b["vd"])(X.trajetoria(S0, tipo)))


def test_metricas_recuperam_atraso_rotacao_e_escala():
    a = X.trajetoria(S0, "completo")
    ref = (a["vf"] + 1j * a["vd"]) * np.exp(1j * a["psi"] * I.GRAU)
    t = np.arange(len(ref)) * 0.1
    est = 0.9 * np.exp(1j * 5 * I.GRAU) * (np.interp(t - 0.7, t, ref.real) + 1j * np.interp(t - 0.7, t, ref.imag))
    m = X.metricas_trajetoria(est, ref, 0.1)
    assert m["atraso_s"] == pytest.approx(0.7, abs=0.03) and m["angulo_graus"] == pytest.approx(5.0, abs=0.05) and m["magnitude"] == pytest.approx(0.9, abs=2e-3)
    z = X.metricas_trajetoria(ref, ref, 0.1)
    assert z["erro_vetor"] == 0 and z["atraso_s"] == 0 and z["erro_sem_atraso_m_s"] < 1e-12


def test_leitura_parado_so_conta_depois_da_parada():
    a = X.trajetoria(S0, "parada")
    ref = a["vf"] * np.exp(1j * a["psi"] * I.GRAU)
    assert X.metricas_trajetoria(ref + 0.3, ref, 0.1)["leitura_parado_m_s"] == pytest.approx(0.3)
    assert np.isnan(X.metricas_trajetoria(ref[:100] * 0 + 5, ref[:100] * 0 + 5, 0.1)["leitura_parado_m_s"])
