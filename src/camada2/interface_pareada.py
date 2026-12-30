"""Etapa 1 de config/interface_fiacao.yaml: um registro de sensores por voo, comum às modalidades de missão, e permanência com reserva.

Problema (revisão do Agente A no PR #84): rr.gravar_voos sorteia vários processos do mesmo gerador em sequência, com um número de sorteios que
depende da duração. Registros de 224 e 283 s com a mesma semente divergem nas falhas e nas referências. Aqui há um registro, com a duração máxima, e
recortes dele. Os módulos dos PRs #76, #83 e #84 não mudam.

  python src/camada2/interface_pareada.py missoes --condicao C4 --processos 4
"""
import argparse
import hashlib
import json
import resource
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import yaml

import filtragem_equivalente as fe
import interface_comparacao as K
import interface_missao as M
import interface_soma as I
import retorno_reto as rr

ARQ = I.RAIZ / "config" / "interface_fiacao.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA = I.RAIZ / CFG["saida"]
DIST, PROC, FILTRO, MISSAO = K.DIST, K.PROC, I.CFG["filtro"], rr.MISSAO
SERIES = ("giro", "vf", "vd", "ok", "ref", "comando")
SEP = ("original", "voo_pareado", "pareada")                       # três versões da parada separada


def conferir_heranca() -> None:
    I.conferir_heranca()
    for arq, sha in CFG["herda"].items():
        if hashlib.sha256((I.RAIZ / arq).read_bytes()).hexdigest() != sha:
            raise RuntimeError(f"{arq} mudou: protocolos e resultados anteriores não podem ser alterados")


def sementes(parte: str) -> list:
    if parte in ("final", "nulos_final") and CFG["status"] != "congelado":
        raise PermissionError("sementes finais bloqueadas até o congelamento aprovado por Fabio")
    s = CFG["sementes"][parte]
    return list(range(s["inicio"], s["inicio"] + s["n"]))


# ------------------------------------------------------------------------------------------------ registro comum
def registro(ids: list, cond: str, dist: float = DIST) -> dict:
    """Componentes de ruído, disponibilidade, falhas, valores espúrios e referências para a missão mais longa. Única fonte de sorteios."""
    return M.componentes(ids, cond, M.duracao(dist))


def recortar(voo: dict, n: int) -> dict:
    """As primeiras n amostras do mesmo registro."""
    if n > len(voo["vf"]):
        raise ValueError("recorte maior que o registro")
    return {**voo, **{k: voo[k][:n] for k in SERIES}}


def janela_parada(c: dict, k0: np.ndarray) -> dict:
    """Parada instantânea na amostra k0[voo]: 10 s de cruzeiro antes e 60 s parado depois, com as amostras do registro comum."""
    voo, v = c["voo"], c["voo"]["v"]
    n1, n2 = int(round(10.0 / voo["dt"])), int(round(MISSAO["pairar_s"] / voo["dt"]))
    B = len(voo["H"])
    i = np.asarray(k0)[None] + np.arange(-n1, n2)[:, None]
    if i.min() < 0 or i.max() >= len(voo["vf"]):
        raise ValueError("janela fora do registro")
    j = np.arange(B)[None]
    w = {"voo": voo, "escala": c["escala"], "ruido": c["ruido"], **{k: c[k][i, j] for k in ("n", "espurio", "falso")}}
    cmd = np.r_[np.full(n1, v), np.zeros(n2)]
    vf, vd = (np.array(x) for x in zip(*(M.fluxo(w, k, np.full(B, cmd[k]), np.zeros(B)) for k in range(n1 + n2))))
    return {**voo, "giro": voo["giro"][i, j], "vf": vf, "vd": vd, "ok": voo["ok"][i, j], "ref": np.full((n1 + n2, B), np.nan), "comando": cmd}


# ------------------------------------------------------------------------------------------------ parada separada (modalidade dos PRs #76 e #83)
def separada(m, voo: dict, c: dict | None, ids: list, cond: str, dist: float) -> dict:
    """malha fechada até a chegada + permanência em malha aberta. {versão da parada: resultado}. Com c = None, a parada usa a outra semente (original)."""
    s, T, dt = fe.filtrar(voo, FILTRO, PROC), len(voo["vf"]), voo["dt"]
    n = int(round(MISSAO["acomodacao_s"] / dt))
    m.iniciar(s, n)
    vh, resto, chegou = [], dist * np.exp(1j * voo["H"] * rr.GRAU), np.full(len(ids), -1)

    def trecho(rumo, a, b):
        nonlocal resto
        x = m.trecho(rumo, s["vf"][a:b], s["vd"][a:b], dt)
        vh.append(x)
        resto = np.where(chegou < 0, resto - x * (b - a) * dt, resto)
        chegou[(chegou < 0) & (np.abs(resto) <= MISSAO["chegada_m"])] = b
        return x
    rr.malha_fechada(voo, dist, trecho, s["psi"], rr.FOLGAS)
    out = {}

    def refazer(deriva):                                            # mesma trajetória; só a permanência muda
        it = iter(vh)
        return rr.malha_fechada(voo, dist, lambda *_: next(it), s["psi"], rr.FOLGAS, deriva)
    out["outra_semente"] = refazer(rr.pairar(ids, cond, lambda x: m.aberta(fe.filtrar(x, FILTRO, PROC))))
    if c is not None:
        x = janela_parada(c, np.where(chegou < 0, T - 1 - int(round(2.0 / dt)), chegou))
        x["rumo0"] = voo["rumo0"]
        out["pareada"] = refazer(np.cumsum(m.aberta(fe.filtrar(x, FILTRO, PROC))[10:], axis=0))
    return out


# ------------------------------------------------------------------------------------------------ permanência com reserva
def reserva(df: pd.DataFrame, dist: float = DIST) -> pd.DataFrame:
    """Quarta métrica e energia restante. `permaneceu` (definição do PR #84) exige parar com energia; aqui os 60 s também precisam caber nela.
    Tempo restante em segundos até a reserva de 10%, com consumo constante. Negativo: já dentro da reserva."""
    T, p, f0, df = dist / MISSAO["velocidade_cruzeiro_m_s"], MISSAO["pairar_s"], CFG["etapa1"]["folga_principal"], df.copy()
    parou = df[f"parou_{f0}"].astype(bool)
    df["sobra_ao_parar_s"] = np.where(parou, f0 * T - df["chegada_s"], np.nan)
    df["sobra_ao_fim_s"] = np.where(df[f"permaneceu_{f0}"].astype(bool), f0 * T - df["chegada_s"] - p, np.nan)
    for f in CFG["etapa1"]["folgas_energia"]:
        for k in CFG["etapa1"]["consumo_pairado_rel"]:
            nome = f"permaneceu_reserva_{f}" + ("" if k == 1 else f"_consumo{k}")
            df[nome] = df[f"permaneceu_{f0}"].astype(bool) & (df["chegada_s"] + k * p <= f * T + 1e-9)
    return df


# ------------------------------------------------------------------------------------------------ missão completa
def avaliar(m, ids: list, cond: str, separadas: bool = False, dist: float = DIST) -> tuple:
    """Erro do vetor, missão contínua e, se pedido, as três versões da parada separada, todas sobre o mesmo registro (exceto a original)."""
    c = registro(ids, cond, dist)
    voo = recortar(c["voo"], int(round(rr.duracao_voo(dist) / c["voo"]["dt"])))
    s = fe.filtrar(voo, FILTRO, PROC)
    tab = rr.tabela(m.aberta(s), voo, [dist], lambda _: M.voar(m, c, FILTRO, PROC, dist, fe.sinal_lateral())).reset_index(drop=True)
    if separadas:
        a = separada(m, {**rr.gravar_voos(ids, cond, rr.duracao_voo(dist)), "condicao": cond}, None, ids, cond, dist)
        b = separada(m, voo, c, ids, cond, dist)
        for nome, x in zip(SEP, (a["outra_semente"], b["outra_semente"], b["pareada"])):
            for f in rr.FOLGAS:
                for k in fe.METRICAS:
                    tab[f"sep_{nome}_{k}_{f}"] = x[f"{k}_{f}"]
    return reserva(tab, dist), fe.assinatura(s)


def _celula(t) -> tuple:
    (cj, nv, e_), cond, ids, sep = t
    t0 = time.perf_counter()
    df, sha = avaliar(K.modelo(cj, nv, e_), ids, cond, sep)
    rot = {"conjunto": cj, "modelo": nv, "estrategia": e_, "condicao": cond}
    return df.assign(**rot), {**rot, "voos": len(ids), "sinais_sha256": sha, "duracao_s": time.perf_counter() - t0, "memoria_max_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}


def gravar(df: pd.DataFrame, nome: str) -> None:
    SAIDA.mkdir(parents=True, exist_ok=True)
    df.to_csv(SAIDA / nome, index=False, float_format="%.6g", compression={"method": "gzip", "mtime": 0} if nome.endswith("gz") else None)


def missoes(cond: str, processos: int) -> None:
    conferir_heranca()
    ids, sep = sementes("desenvolvimento")[:CFG["etapa1"]["voos"]], cond in CFG["etapa1"]["modalidade_separada"]
    with ProcessPoolExecutor(processos) as ex:
        r = list(ex.map(_celula, [(x, cond, ids[i:i + 50], sep) for x in K.celulas() for i in range(0, len(ids), 50)]))
    gravar(pd.concat([x[0] for x in r], ignore_index=True), f"etapa1_{cond}.csv.gz")
    gravar(pd.DataFrame([x[1] for x in r]), f"etapa1_{cond}_info.csv")
    (SAIDA / f"etapa1_{cond}_metadados.json").write_text(json.dumps(rr._meta(rr.datetime.now(rr.timezone.utc)) | {"config": CFG}, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["missoes"])
    ap.add_argument("--condicao", required=True)
    ap.add_argument("--processos", type=int, default=4)
    a_ = ap.parse_args()
    missoes(a_.condicao, a_.processos)
