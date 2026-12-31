"""Experimento 2.2 do artigo 1: a vantagem de D depende de a calibração priorizar o cruzeiro frontal? (config/calibracao_direcional.yaml)

Repete a calibração individual de D, dos 1.600 controles finais e dos uniformes com três funções de custo. O circuito, os dados, as 9 opções de entrada e a
grade de avaliação são os da avaliação confirmatória (interface_nulos, sem alteração). Só mudam o custo do ajuste e o da seleção, sempre o mesmo entre si.

  export OMP_NUM_THREADS=1
  python src/camada2/calibracao_direcional.py custo      # tempo, com sementes de custo; nenhum erro é gravado
  python src/camada2/calibracao_direcional.py calibrar   # fase 1: só amostras de calibração. Grava as interfaces escolhidas
  python src/camada2/calibracao_direcional.py avaliar    # fase 2: lê as interfaces gravadas e calcula os erros nas grades
  python src/camada2/calibracao_direcional.py decidir    # conferências, decisões e tabelas

As fases 1 e 2 gravam um arquivo por fiação e continuam de onde pararam.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                                        # um fio por processo, antes de carregar o numpy

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from datetime import datetime, timezone  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

import h2_substrato as h  # noqa: E402
import interface_comparacao as K  # noqa: E402
import interface_execucao as X  # noqa: E402
import interface_leitura as Le  # noqa: E402
import interface_nulos as N  # noqa: E402
import interface_pareada as P  # noqa: E402
import interface_prospectiva as R  # noqa: E402
import interface_soma as I  # noqa: E402

RAIZ = I.RAIZ
ARQ = RAIZ / "config" / "calibracao_direcional.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA, ORIGINAL = RAIZ / CFG["saida"], P.SAIDA / "final"
DEC, OT, CJS, L = CFG["decisao"], CFG["otimizacao"], CFG["conjuntos"], CFG["leitura"]
OBJETIVOS = {**CFG["base"], **CFG["sensibilidade"]}
CHAVE = ["conjunto", "familia", "semente"]
TEMPO = K.E2["tempo_cruzeiro_s"] + K.E2["tempo_manobra_s"]
EMPATE = {"missao": CFG["empate_m"], "quadratico": CFG["empate_m"] / TEMPO, "norma_relativa": 100 * CFG["empate_m"] / (TEMPO * I.CRUZEIRO)}


# ------------------------------------------------------------------------------------------------ pesos e custos
def grupos(a: dict, setores: int) -> np.ndarray:
    """Setor da direção de movimento no corpo (0 = centrado na frente) de cada amostra; repouso = setores. Só |v| = 0 exato não tem direção."""
    g = np.round(a["th"] / (360.0 / setores)).astype(int) % setores
    return np.where(a["v"] == 0, setores, g)


def ponderar(a: dict, o: dict) -> np.ndarray:
    """Peso de cada amostra na média (soma 1). setores: cada direção tem o mesmo total, e o repouso, o de uma direção (ou zero). amostras: iguais."""
    if o["grupos"] == "amostras":
        return np.full(len(a["v"]), 1.0 / len(a["v"]))
    n = o.get("setores", CFG["setores"])
    g = grupos(a, n)
    c = np.bincount(g, minlength=n + 1).astype(float)
    if (c == 0).any():
        raise ValueError("grupo sem amostras")
    u = np.ones(n + 1)
    if o["repouso"] == "fora":
        u[n] = 0.0
    elif o["repouso"] != "grupo":
        raise ValueError(o["repouso"])
    return (u / u.sum() / c)[g]


def denominador(a: dict, o: dict) -> np.ndarray:
    """max(|v|, v0) [m/s]: sem divisão por zero, e abaixo de v0 o erro conta em proporção a v0."""
    return np.maximum(a["v"] * I.VP, o.get("velocidade_minima_m_s", CFG["velocidade_minima_m_s"]))


def custo(o: dict, est: np.ndarray, a: dict, sg: float) -> float:
    """O que o objetivo minimiza, na unidade de relato: J [m], raiz do erro quadrático médio [m/s] ou média das normas relativas [%]."""
    if o["custo"] == "missao":
        return K.custo_J(est, a, sg)["J_m"]
    er, p = np.abs(est - I.verdade(a["H"], a["th"], a["v"], sg)), ponderar(a, o)
    if o["custo"] == "quadratico":
        return float(np.sqrt(p @ er ** 2))
    if o["custo"] == "norma_relativa":
        return float(100 * p @ (er / denominador(a, o)))
    raise ValueError(o["custo"])


# ------------------------------------------------------------------------------------------------ ajuste
def minima_norma(F: np.ndarray, v: np.ndarray, a: np.ndarray) -> tuple:
    """coef [2, 6] que minimiza Σ aᵢ·|coef·Fᵢ − vᵢ| (soma das NORMAS, não dos quadrados) e a lacuna dual relativa, que limita a distância ao ótimo.

    Newton no custo suavizado Σ aᵢ·sqrt(|eᵢ|² + eps²), com eps decrescente. Dual: max −Σ uᵢ·vᵢ com |uᵢ| ≤ aᵢ e Σ uᵢFᵢᵀ = 0."""
    k = a > 0
    esc = np.maximum(np.abs(F).max(axis=1), 1e-12)
    Xo, V, a = (F / esc[:, None])[:, k].T, np.stack([v.real, v.imag], axis=1)[k], a[k]
    s, Vt = np.linalg.svd(Xo * np.sqrt(a)[:, None], full_matrices=False)[1:]
    m = s > OT["rcond"] * s[0]
    T = Vt[m].T / s[m]
    Q = Xo @ T                                                            # base em que a matriz ponderada é ortonormal
    b, q = Q.T @ (a[:, None] * V), Q.shape[1]                            # partida: mínimos quadrados com pesos a
    QtQ = np.linalg.inv(Q.T @ Q)
    f = lambda b_, eps: float(a @ np.sqrt(((Q @ b_ - V) ** 2).sum(1) + eps ** 2))  # noqa: E731
    melhor, passos = (np.inf, b, np.inf), 0
    for eps in OT["eps_m_s"]:
        for _ in range(OT["iteracoes"]):
            e = Q @ b - V
            ro = np.sqrt((e ** 2).sum(1) + eps ** 2)
            g = Q.T @ ((a / ro)[:, None] * e)
            M = (np.eye(2)[None] - e[:, :, None] * e[:, None, :] / (ro ** 2)[:, None, None]) * (a / ro)[:, None, None]
            Hs = np.einsum("ni,nj,nkl->ikjl", Q, Q, M).reshape(2 * q, 2 * q)
            d = -np.linalg.lstsq(Hs, g.ravel(), rcond=1e-14)[0].reshape(q, 2)
            dec, f0, t = -float((g * d).sum()), f(b, eps), 1.0
            passos += 1
            if not dec > OT["tolerancia_decremento"] * f0:
                break
            while f(b + t * d, eps) > f0 * (1 + 1e-15) - 1e-4 * t * dec and t > 1e-12:      # folga do arredondamento
                t /= 2
            if t <= 1e-12:                                                # precisão da máquina: não há mais descida
                break
            b = b + t * d
        e = Q @ b - V
        u = (a / np.sqrt((e ** 2).sum(1) + eps ** 2))[:, None] * e
        D = Q * np.maximum(a ** 2 - (u ** 2).sum(1), 1e-12 * a ** 2)[:, None]      # corrige o resíduo dual onde há folga até |uᵢ| = aᵢ
        u = u - D @ np.linalg.lstsq(Q.T @ D, Q.T @ u, rcond=1e-14)[0]
        u = u - Q @ (QtQ @ (Q.T @ u))
        u = u * min(1.0, float((a / np.maximum(np.sqrt((u ** 2).sum(1)), 1e-300)).min()))
        primal = f(b, 0.0)
        lacuna = (primal + float((u * V).sum())) / max(primal, 1e-300)
        if lacuna < melhor[0]:
            melhor = (lacuna, b, primal)
    return (T @ melhor[1]).T / esc, {"lacuna_dual": float(melhor[0]), "passos": passos}


def ajustar(o: dict, F: np.ndarray, a: dict, sg: float) -> tuple:
    """(coef [2, 6], diagnóstico) com o custo do objetivo nas amostras de ajuste."""
    v = I.verdade(a["H"], a["th"], a["v"], sg)
    if o["custo"] == "norma_relativa":
        return minima_norma(F, v, ponderar(a, o) / denominador(a, o))
    p = K.pesos(a) if o["custo"] == "missao" else ponderar(a, o)
    coef = Le.ajustar("calibrada", F, v, p)                               # mínimos quadrados ponderados, a função congelada
    w, esc = np.sqrt(p), np.maximum(np.abs(F).max(axis=1), 1e-12)
    A, y = (F / esc[:, None] * w).T, (np.stack([v.real, v.imag]) * w).T
    r = A @ (coef * esc).T - y
    return coef, {"gradiente_ls": float(np.abs(A.T @ r).max() / (np.linalg.norm(A) * np.linalg.norm(y)))}


def selecionar(cel: list, o: dict) -> dict | None:
    """A regra original (interface_comparacao.selecionar) com a tolerância na unidade do custo. Sem empate: o menor custo."""
    c = [x for x in cel if x["convergiu"] and np.isfinite(x["selecao"])]
    if not c:
        return None
    if not o.get("empate", True):
        return min(c, key=lambda x: (x["selecao"], x["alvo"] != "todos"))
    lim = min(x["selecao"] for x in c) + EMPATE[o["custo"]]
    return min((x for x in c if x["selecao"] <= lim), key=lambda x: (abs(x["fracao"] - 0.5), x["alvo"] != "todos", x["selecao"]))


# ------------------------------------------------------------------------------------------------ fase 1: calibração
def _cel(x: dict) -> str:
    return f"{x['fracao']}|{x['alvo']}"


def calibrar_rede(circ, p: dict, cfg: dict) -> dict:
    """As 9 opções de entrada (a mesma sequência de interface_nulos.candidatos) e, em cada uma, o ajuste e a seleção de todos os objetivos."""
    sg, (aj, sel), op, cand = cfg["sigma_lateral"], N._dados(), {}, {k: [] for k in OBJETIVOS}
    for fr in I.CFG["etapa2"]["grade"]["fracao"]:
        for al in I.CFG["etapa2"]["grade"]["alvo"]:
            if fr == 0 and al == "pfn":                                   # sem tônica os alvos coincidem: nove opções distintas
                continue
            q = N.ponto_operacao(circ, p, cfg, fr, al)
            b = {"fracao": fr, "alvo": al, "convergiu": bool(q["_convergiu"])}
            op[_cel(b)] = {"parametros": q, "atingiu": bool(q["_atingiu"]), "metodo": q["_metodo"], "convergiu": b["convergiu"]}
            if not b["convergiu"]:
                continue
            rede = Le.RedeLida(circ, q, cfg, al)
            s = [N.estados(rede, a) for a in (aj, sel)]
            F = [N.montar(L, N.atributos(rede, x["r"])) for x in s]
            op[_cel(b)] |= {"residuo": max(x["residuo"] for x in s), "saturados": float(max((x["r"] >= 0.99 * N.RMAX).mean() for x in s))}
            for nome, o in OBJETIVOS.items():
                coef, diag = ajustar(o, F[0], aj, sg)
                y = [coef @ f for f in F]
                cand[nome].append({**b, "coef": coef.tolist(), "ajuste": custo(o, y[0][0] + 1j * y[0][1], aj, sg),
                                   "selecao": custo(o, y[1][0] + 1j * y[1][1], sel, sg), **diag})
    esc = {k: selecionar(c, OBJETIVOS[k]) for k, c in cand.items()}
    return {"celulas": op, "custos": {k: {_cel(x): [x["ajuste"], x["selecao"]] for x in c} for k, c in cand.items() if k in CFG["base"]},
            "lacuna_dual_max": max((x.get("lacuna_dual", 0.0) for c in cand.values() for x in c), default=0.0),
            "gradiente_ls_max": max((x.get("gradiente_ls", 0.0) for c in cand.values() for x in c), default=0.0), "escolhas": esc}


def _calibrar(t) -> dict:
    cj, fam, sem = t
    t0, cfg, ar = time.perf_counter(), h.config_conjunto(cj), N.fiacao(cj, fam, sem)
    r = calibrar_rede(N.circuito_de(cj, ar), h.parametros_nivel(cj, "D", cfg), cfg)
    return {"conjunto": cj, "familia": fam, "semente": -1 if sem is None else sem, "sha256": N.assinatura(ar), **r, "duracao_s": time.perf_counter() - t0}


# ------------------------------------------------------------------------------------------------ fase 2: avaliação
def _avaliar(x: dict) -> dict:
    """Erros nas grades, com as interfaces já gravadas. Os estados são calculados uma vez por opção de entrada escolhida."""
    t0, cj, sem = time.perf_counter(), x["conjunto"], x["semente"]
    cfg, ar, rot = h.config_conjunto(cj), N.fiacao(cj, x["familia"], None if sem < 0 else sem), {k: x[k] for k in CHAVE}
    if N.assinatura(ar) != x["sha256"]:
        raise RuntimeError("fiação diferente da calibrada")
    circ, g, est, linhas = N.circuito_de(cj, ar), N.grades(), {}, []
    for nome, e in x["escolhas"].items():
        if e is None:
            linhas.append({**rot, "objetivo": nome, **N.linha_falha()})
            continue
        k, op = _cel(e), x["celulas"][_cel(e)]
        if k not in est:
            rede = Le.RedeLida(circ, op["parametros"], cfg, e["alvo"])
            s, c = N.estados(rede, g), g["parte"] == "cruzeiro"
            alto = rede.fixo(*I.entradas_corpo(g["H"][c], g["th"][c], g["v"][c]), np.full((circ.n, c.sum()), N.RMAX))["r"]      # mais de um regime?
            est[k] = N.montar(L, N.atributos(rede, s["r"])), {"saturados_grade": float((s["r"] >= 0.99 * N.RMAX).mean()), "residuo_grade": s["residuo"],
                                                             "biestavel": bool(np.abs(alto - s["r"][:, c]).max() > 1e-3)}
        y = np.asarray(e["coef"]) @ est[k][0]
        linhas.append({**rot, "objetivo": nome, "calibrou": True, "fracao": e["fracao"], "alvo": e["alvo"], "custo_ajuste": e["ajuste"], "custo_selecao": e["selecao"],
                       "metodo": op["metodo"], "atingiu_folga": op["atingiu"], "saturados": op["saturados"], **N.medir(y[0] + 1j * y[1], cfg["sigma_lateral"]), **est[k][1]})
    return {"linhas": linhas, "duracao_s": time.perf_counter() - t0}


# ------------------------------------------------------------------------------------------------ execução retomável
def conferir_heranca() -> None:
    """Protocolos, código e resultados originais intactos."""
    X.exigir_congelamento()
    for arq, sha in CFG["herda"].items():
        if X._sha(RAIZ / arq) != sha:
            raise RuntimeError(f"{arq} mudou: a avaliação original não pode ser alterada")


def impressao() -> dict:
    return {"config": X._sha(ARQ), "modulo": X._sha(Path(__file__)), "original": X.impressao()}


def tarefas() -> list:
    """D, 4 uniformes e as 200 fiações por família, com as sementes da avaliação confirmatória."""
    sems = P.sementes("nulos_final")[:DEC["realizacoes"]]
    return [t for t in N.tarefas_nulos(sems) if t[1] in (*DEC["familias"], "medida", *N.NUL["uniformes"])]


def em_lotes(funcao, ts: list, processos: int, pasta: Path) -> list:
    """Um arquivo por tarefa, gravado assim que termina. Recusa misturar lotes de outra configuração ou de outro código."""
    pasta.mkdir(parents=True, exist_ok=True)
    marca, agora = pasta / "impressao.json", impressao()
    if marca.exists() and json.loads(marca.read_text(encoding="utf-8")) != agora:
        raise RuntimeError("os lotes gravados são de outra configuração ou de outro código")
    marca.write_text(json.dumps(agora, indent=1), encoding="utf-8")
    arq = [pasta / f"{i:05d}.json" for i in range(len(ts))]
    falta = [i for i in range(len(ts)) if not arq[i].exists()]
    t0 = time.perf_counter()
    with ProcessPoolExecutor(processos) as ex:
        fut = {ex.submit(funcao, ts[i]): i for i in falta}
        try:
            for k, f in enumerate(as_completed(fut), 1):
                tmp = arq[fut[f]].with_suffix(".tmp")
                tmp.write_text(json.dumps(f.result(), default=float), encoding="utf-8")
                tmp.rename(arq[fut[f]])
                if k % 50 == 0 or k == len(falta):
                    resta = (time.perf_counter() - t0) / k * (len(falta) - k) / 60
                    print(f"{datetime.now():%d/%m %H:%M} {pasta.name}: {len(ts) - len(falta) + k}/{len(ts)}, faltam cerca de {resta:.0f} min", flush=True)
        except BaseException:
            ex.shutdown(cancel_futures=True)
            raise
    return [json.loads(a.read_text(encoding="utf-8")) for a in arq]


def _json(nome: str, x) -> None:
    SAIDA.mkdir(parents=True, exist_ok=True)
    (SAIDA / nome).write_text(json.dumps(x, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


def _csv(df: pd.DataFrame, nome: str) -> None:
    df.to_csv(SAIDA / nome, index=False, float_format="%.9g", **({"compression": {"method": "gzip", "mtime": 0}} if nome.endswith(".gz") else {}))


def ler_interfaces() -> list:
    return json.loads(gzip.decompress((SAIDA / "interfaces.json.gz").read_bytes()))


def calibrar(processos: int) -> None:
    if (SAIDA / "interfaces.json.gz").exists():
        raise FileExistsError("as interfaces já foram escolhidas: a calibração não se repete")
    ini = datetime.now(timezone.utc)
    r = em_lotes(_calibrar, tarefas(), processos, SAIDA / "lotes" / "calibracao")
    (SAIDA / "interfaces.json.gz").write_bytes(gzip.compress(json.dumps(r).encode(), mtime=0))
    _json("metadados_calibracao.json", P.rr._meta(ini) | {"config": CFG, "impressao": impressao(), "sha256": X._sha(SAIDA / "interfaces.json.gz"),
                                                          "cpu_s_por_rede": pd.Series([x["duracao_s"] for x in r]).describe().to_dict()})


def avaliar(processos: int) -> None:
    ini, xs = datetime.now(timezone.utc), ler_interfaces()
    if X._sha(SAIDA / "interfaces.json.gz") != json.loads((SAIDA / "metadados_calibracao.json").read_text(encoding="utf-8"))["sha256"]:
        raise RuntimeError("as interfaces mudaram depois da calibração")
    r = em_lotes(_avaliar, xs, processos, SAIDA / "lotes" / "avaliacao")
    _csv(pd.DataFrame([y for x in r for y in x["linhas"]]), "redes.csv.gz")
    _json("metadados_avaliacao.json", P.rr._meta(ini) | {"impressao": impressao(), "sha256": X._sha(SAIDA / "redes.csv.gz")})


# ------------------------------------------------------------------------------------------------ reprodução, conferências e decisões
def comparar_original(df: pd.DataFrame, xs: list) -> pd.DataFrame:
    """Objetivo missao × arquivo original, rede a rede: fiação, opção de entrada, coeficientes, custo e erros. Diferenças relativas."""
    o = pd.read_csv(ORIGINAL / "regime.csv.gz")
    o = o[(o["comparacao"] == "B") & (o["leitura"] == L)]
    inf = {tuple(x[k] for k in CHAVE): x for x in json.loads(gzip.decompress((ORIGINAL / "interfaces.json.gz").read_bytes()))}
    m = df[df["objetivo"] == "missao"].merge(o, on=CHAVE, suffixes=("", "_o"), how="outer", validate="one_to_one", indicator=True)
    novo, out = {tuple(x[k] for k in CHAVE): x for x in xs}, m[CHAVE].copy()
    out["pareada"] = m["_merge"] == "both"
    out["mesma_opcao"] = (m["fracao"] == m["fracao_o"]) & (m["alvo"] == m["alvo_o"])
    for c in ("erro_geral", "erro_cruzeiro", *[f"erro_{t}" for t in ("frente", "obliquo", "lateral", "obliquo_tras", "tras")]):
        out[f"dif_{c}"] = np.abs(m[c] / m[f"{c}_o"] - 1)
    out["dif_repouso_m_s"] = np.abs(m["repouso_m_s"] - m["repouso_m_s_o"]) / I.CRUZEIRO      # há redes com repouso exatamente zero
    out["dif_J"] = np.abs(m["custo_selecao"] / m["J_m"] - 1)
    ks = [tuple(k) for k in m[CHAVE].itertuples(index=False)]
    out["mesma_fiacao"] = [k in novo and k in inf and novo[k]["sha256"] == inf[k]["sha256"] for k in ks]

    def coef(k):
        a, b = (np.array(z) for z in (novo[k]["escolhas"]["missao"]["coef"], inf[k]["interfaces"][L]["coef"]))
        return float(np.abs(a - b).max() / np.abs(b).max())
    out["dif_coef"] = [coef(k) for k in ks]
    return out


def conferir(df: pd.DataFrame, xs: list, rep: pd.DataFrame) -> dict:
    b = df[df["familia"].isin(DEC["familias"])].groupby(["objetivo", "conjunto", "familia"])["semente"].agg(["size", "nunique"])
    det = df[df["semente"] < 0].groupby(["objetivo", "conjunto"])["familia"].nunique()
    dif = rep[[c for c in rep if c.startswith("dif_")]]
    return {"cobertura_completa": len(b) == len(OBJETIVOS) * len(CJS) * len(DEC["familias"]) and bool((b == DEC["realizacoes"]).all().all()) and
            len(det) == len(OBJETIVOS) * len(CJS) and bool((det == 1 + len(N.NUL["uniformes"])).all()),
            "erro_finito": bool(np.isfinite(df[DEC["metricas"]]).all().all()), "fiacoes_distintas": len({(x["conjunto"], x["sha256"]) for x in xs}) == len(xs),
            "nove_opcoes_por_rede": all(len(x["celulas"]) == 9 for x in xs),
            "mesmas_fiacoes_do_original": bool(rep["mesma_fiacao"].all() and rep["pareada"].all()), "mesma_opcao_do_original": bool(rep["mesma_opcao"].all()),
            "erros_do_original_reproduzidos": bool((dif <= CFG["reproducao_rtol"]).all().all()),
            "otimo_certificado": max(x["lacuna_dual_max"] for x in xs) <= OT["lacuna_dual_max"], "minimos_quadrados_resolvidos": max(x["gradiente_ls_max"] for x in xs) <= OT["gradiente_ls_max"]}


def mudanca(d0: float, x0: np.ndarray, d1: float, x1: np.ndarray, n_boot: int | None = None) -> dict:
    """Ganho no objetivo 1 menos ganho no objetivo 0, pareado por rede: cada reamostragem usa as mesmas redes nos dois."""
    x0, x1 = np.asarray(x0, float), np.asarray(x1, float)
    if x0.shape != x1.shape:
        raise ValueError("pares incompletos")
    i = R._rng().integers(0, len(x0), (n_boot or R.E5["bootstrap"], len(x0)))      # os mesmos sorteios de ganho_fiacoes
    g0, g1 = np.median(x0[i], axis=1) - d0, np.median(x1[i], axis=1) - d1
    a, b = float(np.median(x0) - d0), float(np.median(x1) - d1)
    ic = [float(v) for v in np.quantile(g1 - g0, [0.025, 0.975])]
    c = R.classificar(ic, DEC["margem_pp"])
    return {"mudanca": b - a, "ic95": ic, "classe": {"superior": "aumenta", "inferior": "diminui", "equivalente": "equivalente"}.get(c, "inconclusiva"),
            "mudanca_mediana_controles": float(np.median(x1) - np.median(x0)), "mudanca_D": float(d1 - d0), "fracao_mantida": b / a,
            "ic95_fracao": [float(v) for v in np.quantile(g1 / g0, [0.025, 0.975])]}


def vantagem(decisao: dict) -> str:
    n = sum(c == "superior" for c in decisao.values())
    return "persiste" if n == len(decisao) else "parcial" if n else "nao_persiste"


def analisar(df: pd.DataFrame) -> dict:
    """Decisões por objetivo e métrica (regra original) e mudanças pareadas contra o objetivo missao."""
    def x(o, cj, f, m):
        return df[(df["objetivo"] == o) & (df["conjunto"] == cj) & (df["familia"] == f)].set_index("semente")[m].sort_index()
    out = {}
    for o in OBJETIVOS:
        for m in DEC["metricas"]:
            r = R.estagio1(df[df["objetivo"] == o], DEC["familias"], m)
            s = {"decide": o in CFG["base"], "vantagem": vantagem(r["decisao"]), **r}
            if o != "missao":
                s["mudanca"] = {cj: {f: mudanca(x("missao", cj, "medida", m).iloc[0], x("missao", cj, f, m), x(o, cj, "medida", m).iloc[0], x(o, cj, f, m)) for f in DEC["familias"]} for cj in CJS}
                cl = {f: {s["mudanca"][cj][f]["classe"] for cj in CJS} for f in DEC["familias"]}
                s["decisao_mudanca"] = {f: c.pop() if len(c) == 1 else "inconclusiva" for f, c in cl.items()}
            out[f"{o}|{m}"] = s
    return out


def tabelas(df: pd.DataFrame, dec: dict) -> None:
    L1, L2 = [], []
    for k, s in dec.items():
        o, m = k.split("|")
        for cj in CJS:
            for f, y in s["por_conjunto"][cj].items():
                z = s.get("mudanca", {}).get(cj, {}).get(f, {})
                L1.append({"objetivo": o, "metrica": m, "conjunto": cj, "familia": f, "erro_D": y["D"], "mediana_controles": y["mediana_nulos"], "ganho_pp": y["ganho"],
                           "ic95_inf": y["ic95"][0], "ic95_sup": y["ic95"][1], "k": y["nulos_ate_D"], "n": y["n"], "p": y["p"], "p_holm": y["p_holm"], "classe": y["classe"],
                           **({"mudanca_pp": z["mudanca"], "mudanca_inf": z["ic95"][0], "mudanca_sup": z["ic95"][1], "classe_mudanca": z["classe"], "mudanca_D": z["mudanca_D"],
                               "mudanca_mediana_controles": z["mudanca_mediana_controles"], "fracao_mantida": z["fracao_mantida"],
                               "fracao_inf": z["ic95_fracao"][0], "fracao_sup": z["ic95_fracao"][1]} if z else {})})
    _csv(pd.DataFrame(L1), "tabela_contrastes.csv")
    ms = ["erro_geral", "erro_cruzeiro", *[f"erro_{t}" for t in ("frente", "obliquo", "lateral", "obliquo_tras", "tras")], "erro_15", "repouso_m_s", "magnitude_geral", "angulo_geral"]
    for (o, cj, f), g in df.groupby(["objetivo", "conjunto", "familia"], sort=False):
        L2.append({"objetivo": o, "conjunto": cj, "familia": f, "n": len(g), **g[ms].median().to_dict(), "fracao_geral_acima_de_100": float((g["erro_geral"] > 100).mean()),
                   "sem_folga": int((~g["atingiu_folga"].astype(bool)).sum()), "biestaveis": int(g["biestavel"].astype(bool).sum())})
    _csv(pd.DataFrame(L2), "tabela_direcoes.csv")
    _csv(df[df["objetivo"].isin(CFG["base"])].groupby(["objetivo", "conjunto", "familia", "fracao", "alvo"]).size().rename("redes").reset_index(), "tabela_opcoes.csv")


def decidir() -> dict:
    ini, xs, df = datetime.now(timezone.utc), ler_interfaces(), pd.read_csv(SAIDA / "redes.csv.gz")
    rep = comparar_original(df, xs)
    _csv(rep, "reproducao.csv.gz")
    conf = conferir(df, xs, rep)
    dec = analisar(df) if all(conf.values()) else None
    dif = rep[[c for c in rep if c.startswith("dif_")]]
    r = {"conferencias": conf, "reproducao": {"redes": len(rep), "maior_diferenca_relativa": dif.max().to_dict()},
         "otimizacao": {"maior_lacuna_dual": max(x["lacuna_dual_max"] for x in xs), "maior_gradiente_ls": max(x["gradiente_ls_max"] for x in xs)},
         "decisoes": dec, "metadados": P.rr._meta(ini) | {"config": CFG, "impressao": impressao()}, "sha256_saidas": {f.name: X._sha(f) for f in sorted(SAIDA.glob("*.gz"))}}
    _json("decisao.json", r)
    if dec is None:
        raise RuntimeError(f"conferência falhou, sem decisão: {[k for k, v in conf.items() if not v]}")
    tabelas(df, dec)
    return r


def medir_custo(processos: int) -> dict:
    """Tempo das duas fases em 4 sementes de custo por família e conectoma, com a fila cheia. Os erros são descartados sem leitura."""
    ts = [(cj, f, s) for s in P.sementes(CFG["custo"]["sementes"]) for f in CFG["custo"]["familias"] for cj in CJS]
    with ProcessPoolExecutor(processos) as ex:
        t0 = time.perf_counter()
        a = list(ex.map(_calibrar, ts))
        t1 = time.perf_counter()
        b = [x["duracao_s"] for x in ex.map(_avaliar, a)]
        t2 = time.perf_counter()
    d, n = pd.DataFrame(a), len(tarefas())
    c = {"redes": len(ts), "processos": processos, "calibrar_cpu_s": d["duracao_s"].describe().to_dict(), "avaliar_cpu_s": pd.Series(b).describe().to_dict(),
         "calibrar_cpu_s_por_familia": {f"{i[0]}|{i[1]}": float(v) for i, v in d.groupby(["conjunto", "familia"])["duracao_s"].mean().items()},
         "parede_calibrar_s": t1 - t0, "parede_avaliar_s": t2 - t1, "maior_lacuna_dual": float(d["lacuna_dual_max"].max()), "maior_gradiente_ls": float(d["gradiente_ls_max"].max()),
         "estimativa_h": {"calibrar": d["duracao_s"].mean() * n / processos / 3600, "avaliar": float(np.mean(b)) * n / processos / 3600}, "plataforma": P.rr.platform.platform()}
    _json("custo.json", c)
    return c


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("acao", choices=["custo", "calibrar", "avaliar", "decidir"])
    ap.add_argument("--processos", type=int, default=CFG["processos"])
    a_ = ap.parse_args()
    conferir_heranca()
    if a_.acao == "decidir":
        print(json.dumps(decidir()["conferencias"], indent=1))
    elif a_.acao == "custo":
        print(json.dumps(medir_custo(a_.processos), indent=1))
    else:
        {"calibrar": calibrar, "avaliar": avaliar}[a_.acao](a_.processos)
