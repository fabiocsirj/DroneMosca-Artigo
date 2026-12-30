"""Registro comum de sensores e permanência com reserva. Só sementes de desenvolvimento."""
import numpy as np
import pandas as pd
import pytest

import filtragem_equivalente as fe
import interface_missao as M
import interface_pareada as P
import interface_soma as I
import retorno_reto as rr

IDS = P.sementes("desenvolvimento")[:10]
SG, DT, D = fe.sinal_lateral(), rr.CFG["sensores"]["passo_s"], 600.0
F0 = P.CFG["etapa1"]["folga_principal"]
T0 = P.DIST / rr.MISSAO["velocidade_cruzeiro_m_s"]


class Ouvinte(fe.Convencional):
    """Navegação convencional que guarda os sinais que recebeu."""

    def __init__(self, extra=0.0):
        super().__init__(1.0, SG)
        self.x, self.visto = extra, []

    def trecho(self, rumo, vf, vd, passo_s):
        self.visto.append((np.array(rumo), np.array(vf), np.array(vd)))
        return super().trecho(rumo, vf, vd, passo_s) + self.x


def test_heranca_e_sementes(monkeypatch):
    P.conferir_heranca()
    monkeypatch.setitem(P.CFG, "status", "rascunho")
    for k in ("final", "nulos_final"):
        with pytest.raises(PermissionError):
            P.sementes(k)
    f = {k: set(range(v["inicio"], v["inicio"] + v["n"])) for k, v in P.CFG["sementes"].items()}
    assert all(not f[a] & f[b] for a in f for b in f if a < b)


def test_o_problema_existia():
    """Regressão: registros de durações diferentes divergem em C4, embora as sementes sejam iguais. Em C1 não."""
    n = int(100 / DT)
    for cond, igual in (("C1", True), ("C4", False)):
        a, b = (rr.gravar_voos(IDS, cond, x) for x in (224.0, 283.0))
        assert all(np.array_equal(a[k][:n], b[k][:n], equal_nan=k == "ref") for k in ("giro", "vf", "vd", "ok", "ref")) == igual


@pytest.mark.parametrize("cond", ["C1", "C4"])
def test_recorte_e_o_mesmo_registro(cond):
    c = P.registro(IDS, cond, D)
    v = P.recortar(c["voo"], 500)
    assert all(np.array_equal(v[k], c["voo"][k][:500], equal_nan=k == "ref") for k in P.SERIES)
    a, b = fe.filtrar(v, P.FILTRO, P.PROC), fe.filtrar(c["voo"], P.FILTRO, P.PROC)
    assert all(np.array_equal(a[k], b[k][:500]) for k in ("psi", "vf", "vd"))                     # filtros causais
    with pytest.raises(ValueError):
        P.recortar(c["voo"], 10 ** 6)


@pytest.mark.parametrize("cond", ["C0", "C1", "C4"])
def test_sinais_identicos_enquanto_os_comandos_sao_iguais(cond):
    """As duas modalidades recebem rumo e velocidade iguais, a menos de arredondamento (1e-9), até a primeira desaceleração de cada voo."""
    c = P.registro(IDS, cond, D)
    voo = P.recortar(c["voo"], int(rr.duracao_voo(D) / DT))
    a, b = Ouvinte(), Ouvinte()
    M.voar(a, c, P.FILTRO, P.PROC, D, SG)
    P.separada(b, voo, c, IDS, cond, D)
    resto, livre, comparados = D * np.exp(1j * voo["H"] * rr.GRAU), np.ones(len(IDS), bool), 0
    for (ra, fa, da), (rb, fb, db) in zip(a.visto, b.visto):
        livre &= np.abs(resto) > 12.0 ** 2 / 4 + 12.0                                                # antes de travar o rumo e frear
        if not livre.any():
            break
        assert np.abs(rr.dobra(ra - rb))[livre].max() < 1e-9 and np.abs(fa - fb)[:, livre].max() < 1e-9 and np.abs(da - db)[:, livre].max() < 1e-9
        resto = resto - fe.Convencional(1.0, SG).trecho(ra, fa, da, DT) * len(fa) * DT
        comparados += int(livre.sum())
    assert comparados > 60 * len(IDS)


def test_parada_pareada_usa_as_amostras_da_chegada():
    c = P.registro(IDS, "C4", D)
    k0 = np.arange(len(IDS)) * 7 + 300
    x = P.janela_parada(c, k0)
    assert x["comando"][99] == 12.0 and x["comando"][100] == 0.0 and len(x["vf"]) == 700
    for j, k in enumerate(k0):
        assert np.array_equal(x["ok"][:, j], c["voo"]["ok"][k - 100:k + 600, j]) and np.array_equal(x["giro"][:, j], c["voo"]["giro"][k - 100:k + 600, j])
        np.testing.assert_allclose(x["vf"][:100, j], c["voo"]["vf"][k - 100:k, j], atol=1e-9)        # 10 s de cruzeiro: o próprio registro
        a, b = M.fluxo(c, k + 50, np.zeros(len(IDS)), np.zeros(len(IDS)))
        assert x["vf"][150, j] == pytest.approx(a[j]) and x["vd"][150, j] == pytest.approx(b[j])


def test_parada_original_reproduz_o_pr83():
    m = fe.Convencional(1.0, SG)
    voo = {**rr.gravar_voos(IDS, "C4", rr.duracao_voo(D)), "condicao": "C4"}
    a, b = fe.avaliar_voo(m, voo, P.FILTRO, P.PROC, D)[0], P.separada(m, voo, None, IDS, "C4", D)["outra_semente"]
    assert all(np.array_equal(a[k].to_numpy(), b[k]) for k in b)


# ------------------------------------------------------------------------------------------------ energia
def _tabela(chegada, permaneceu=True, parou=True):
    return pd.DataFrame({"chegada_s": [chegada], f"parou_{F0}": [parou], f"permaneceu_{F0}": [permaneceu]})


def test_limite_exato_de_energia():
    lim = F0 * T0 - 60.0
    assert P.reserva(_tabela(lim))[f"permaneceu_reserva_{F0}"].item() and P.reserva(_tabela(lim))["sobra_ao_fim_s"].item() == pytest.approx(0.0, abs=1e-9)
    assert not P.reserva(_tabela(lim + 1e-6))[f"permaneceu_reserva_{F0}"].item()
    assert P.reserva(_tabela(lim + 1e-6))["permaneceu_reserva_1.5"].item()                          # folga maior
    x = P.reserva(_tabela(1.4 * T0 - 48.0))
    assert x["permaneceu_reserva_1.4_consumo0.8"].item() and not x["permaneceu_reserva_1.4"].item()


def test_permanencia_interrompida_nao_vira_reserva():
    x = P.reserva(_tabela(100.0, permaneceu=False))
    assert not x[f"permaneceu_reserva_{F0}"].item() and np.isnan(x["sobra_ao_fim_s"].item()) and np.isfinite(x["sobra_ao_parar_s"].item())
    y = P.reserva(_tabela(np.inf, False, False))
    assert np.isnan(y["sobra_ao_parar_s"].item()) and not y["permaneceu_reserva_1.5"].item()


class Empurra(Ouvinte):
    """Depois de parar, acusa uma velocidade falsa por um tempo: a aeronave sai de R e, se ela troca de sinal, volta."""

    def __init__(self, ida, volta):
        super().__init__()
        self.ida, self.volta, self.parado = ida, volta, 0

    def trecho(self, rumo, vf, vd, p):
        y = super().trecho(rumo, vf, vd, p)
        if np.abs(vf).max() < 6.0 or self.parado:
            self.parado += 1
        t = self.parado * 0.5
        return y + (self.ida if 15 < t <= 35 else self.volta if 35 < t <= 55 else 0.0)


def test_saida_e_reentrada_no_raio():
    """Sai de R e volta dentro dos 60 s: entrou e parou, mas não permaneceu. Um deslocamento menor que R não interrompe."""
    r = M.voar(Empurra(8.0, -8.0), P.registro(IDS[:1], "C0", D), P.FILTRO, P.PROC, D, SG, historia=True)
    assert r[f"entrou_{F0}"].all() and r[f"parou_{F0}"].all() and not r[f"permaneceu_{F0}"].any()
    assert r["distancia_max_parada_m"][0] > 100 and np.abs(r["pos"][-1, 0]) < 40
    q = M.voar(Empurra(2.0, -2.0), P.registro(IDS[:1], "C0", D), P.FILTRO, P.PROC, D, SG)
    assert q[f"permaneceu_{F0}"].all() and q["distancia_max_parada_m"][0] < 100


def test_quatro_metricas_encaixadas():
    m = fe.Convencional(1.0, SG)
    df, _ = P.avaliar(m, IDS, "C4")
    for f in P.CFG["etapa1"]["folgas_energia"]:
        assert (df[f"permaneceu_reserva_{f}"] <= df[f"permaneceu_{F0}"]).all()
    assert (df[f"permaneceu_{F0}"] <= df[f"parou_{F0}"]).all() and (df[f"parou_{F0}"] <= df[f"entrou_{F0}"]).all()
    ok = df[f"parou_{F0}"].astype(bool)
    assert (df.loc[ok, "sobra_ao_parar_s"] <= df.loc[ok, f"sobra_ao_entrar_s_{F0}"] + 1e-9).all()
