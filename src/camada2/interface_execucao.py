"""Execução da etapa 5 em estágios (config/interface_fiacao.yaml -> etapa5). `final` recusa enquanto status != congelado ou se algo congelado mudou.

  python src/camada2/interface_execucao.py custo                          # sementes de custo, mede tempo e memória
  python src/camada2/interface_execucao.py ensaio                         # os três estágios em miniatura, com sementes já vistas; não decide nada
  python src/camada2/interface_execucao.py final --estagio regime|missoes|fiacoes

Estágio 1 = regime, estágio 2 = missoes, estágio 3 = fiacoes. Cada um grava um arquivo por lote e continua de onde parou. Um estágio só começa com a decisão
do anterior gravada e válida, e um resultado nunca é refeito.
"""
import argparse
import gzip
import hashlib
import json
import resource
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import filtragem_equivalente as fe
import interface_avaliacao as V
import interface_decodificador as Q
import interface_ensaios as E
import interface_nulos as N
import interface_pareada as P
import interface_prospectiva as R

E5, CJS, F, L = R.E5, P.CFG["conjuntos"], P.CFG["etapa1"]["folga_principal"], "L3"
METR = {"erro": ("erro_vetor", 1), "entrada": (f"entrou_{F}", -1), "permanencia": (f"permaneceu_{F}", -1)}      # sinal: +1 quando maior é pior
DECISAO = {"regime": "decisao_estagio1_regime.json", "missoes": "decisao_estagio2_missoes.json", "fiacoes": "decisao_estagio3_fiacoes.json"}
CHAVE = ["conjunto", "familia", "semente"]


def _sha(f: Path) -> str:
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def impressao() -> dict:
    """O que determina um resultado: configuração e código. Lotes gravados com outra impressão não podem ser misturados."""
    return {"config": _sha(P.ARQ), "codigo": {f: _sha(P.I.RAIZ / f) for f in E5["congelado"]}}


def exigir_congelamento() -> None:
    if P.CFG["status"] != "congelado":
        raise PermissionError(f"status = {P.CFG['status']}: a avaliação final exige congelamento aprovado por Fabio")
    P.conferir_heranca()
    for arq, sha in E5["congelado"].items():
        if _sha(P.I.RAIZ / arq) != sha:
            raise PermissionError(f"{arq} mudou depois do congelamento")
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(P.ARQ), *E5["congelado"]], cwd=P.I.RAIZ).returncode:
        raise PermissionError("há mudança não commitada em arquivo congelado")


def em_lotes(funcao, tarefas: list, processos: int, pasta: Path) -> list:
    """funcao(tarefa) devolve algo que vira JSON. Lotes já gravados não rodam de novo. Cada lote é gravado assim que termina."""
    pasta.mkdir(parents=True, exist_ok=True)
    marca, agora = pasta / "impressao.json", impressao()
    if marca.exists() and json.loads(marca.read_text(encoding="utf-8")) != agora:
        raise RuntimeError("os lotes gravados são de outra configuração ou de outro código")
    marca.write_text(json.dumps(agora, indent=1), encoding="utf-8")
    falta = [(i, t) for i, t in enumerate(tarefas) if not (pasta / f"{i:05d}.json").exists()]
    with ProcessPoolExecutor(processos) as ex:
        fut = {ex.submit(funcao, t): (i, t) for i, t in falta}
        try:
            for k, f in enumerate(as_completed(fut), 1):
                i, t = fut[f]
                tmp = pasta / f"{i:05d}.tmp"
                tmp.write_text(json.dumps({"tarefa": t, "r": f.result()}, default=float), encoding="utf-8")
                tmp.rename(pasta / f"{i:05d}.json")
                if k % 50 == 0 or k == len(falta):
                    print(f"{datetime.now():%d/%m %H:%M} {pasta.name}: {len(tarefas) - len(falta) + k}/{len(tarefas)}", flush=True)
        except BaseException:
            ex.shutdown(cancel_futures=True)                              # um lote com erro interrompe a fila; os já gravados ficam
            raise
    out = [json.loads((pasta / f"{i:05d}.json").read_text(encoding="utf-8")) for i in range(len(tarefas))]
    if [x["tarefa"] for x in out] != json.loads(json.dumps(tarefas)):
        raise RuntimeError("os lotes gravados são de outra lista de tarefas")
    return [x["r"] for x in out]


def _mem() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def _regime(t) -> dict:
    linhas, info = N._nulo((*t, (L,)))
    if t[1] == "religado_graus":                                          # a mesma fiação responde pelo nulo que preserva graus e E/I: conferido por semente
        info["igual_ao_nulo_ei"] = N.assinatura(N.fiacao(t[0], "religado_graus_ei", t[2])) == info["sha256"]
    return {"linhas": linhas, "info": info, "mem_mb": _mem()}


def _modelo(rot: dict, info: dict | None):
    """rot: conjunto, modelo, estrategia, familia, semente_fiacao."""
    cj = rot["conjunto"]
    if rot["familia"] == "":
        return E.modelo(cj, rot["modelo"], "L2") if rot["estrategia"] == "so_pfn" else P.K.modelo(cj, rot["modelo"], rot["estrategia"])
    if L not in info["interfaces"]:
        return None
    ar = N.fiacao(cj, rot["familia"], None if rot["semente_fiacao"] < 0 else rot["semente_fiacao"])
    if N.assinatura(ar) != info["sha256"]:
        raise RuntimeError("fiação diferente da calibrada")
    return fe.Circuito(E.rede_de(N.circuito_de(cj, ar), N.h.config_conjunto(cj), info["interfaces"][L]), 1.0)


def _missao(t) -> dict:
    rot, info, ids, cond = t
    t0, m = time.perf_counter(), _modelo(rot, info)
    if m is None:                                                         # sem calibração: falha em todos os voos
        df, sha = pd.DataFrame({"semente": ids, "erro_vetor": N.NUL["erro_sem_calibracao"], **{f"{k}_{x}": False for k in fe.METRICAS for x in P.rr.FOLGAS}}), ""
    else:
        df, sha = P.avaliar(m, ids, cond)
    return {"voos": df.assign(**rot, condicao=cond).to_dict("records"), "info": {**rot, "condicao": cond, "primeira_semente": ids[0], "calibrou": m is not None, "sinais_sha256": sha, "duracao_s": time.perf_counter() - t0, "memoria_max_mb": _mem()}}


def _rot(cj, nv, e_, fam="", sem=-1) -> dict:
    return {"conjunto": cj, "modelo": nv, "estrategia": e_, "familia": fam, "semente_fiacao": sem}


def celulas_principais() -> list:
    """As 13 células do PR #84 e, em D, as leituras de um ganho (L0) e só dos PFN (L2)."""
    return [_rot(*c) for c in V.celulas()] + [_rot(cj, "D", e_) for cj in CJS for e_ in ("por_modelo", "so_pfn")]


def tarefas_missoes(rots: list, infos: list, ids: list, cond: str, lote: int = E5["lote_voos"]) -> list:
    inf = {(x["conjunto"], x["familia"], x["semente"]): x for x in infos}
    return [(r, inf.get((r["conjunto"], r["familia"], r["semente_fiacao"])), ids[i:i + lote], cond) for r in rots for i in range(0, len(ids), lote)]


def juntar(r: list) -> tuple:
    return pd.concat([pd.DataFrame(x["voos"]) for x in r], ignore_index=True), pd.DataFrame([x["info"] for x in r])


def decidir_regime(d: pd.DataFrame, dec: pd.DataFrame) -> dict:
    """Uma decisão por métrica com L3 e a sensibilidade com o decodificador linear ótimo sob ruído, só relato. dec: linhas de interface_decodificador."""
    c, x = E5["estagio1"], d[(d["comparacao"] == "B") & (d["leitura"] == L)]
    s = c["sensibilidade"]
    y = dec[(dec["decodificador"] == s["decodificador"]) & (dec["ruido_rel"] == s["ruido_rel"])]
    y = x[CHAVE].merge(y[[*CHAVE, *c["metricas"]]], how="left", on=CHAVE, validate="one_to_one").fillna({m: N.NUL["erro_sem_calibracao"] for m in c["metricas"]})      # sem calibração: 100
    return {m: R.estagio1(x, metrica=m) for m in c["metricas"]} | {"sensibilidade_relato": {m: R.estagio1(y, metrica=m) for m in c["metricas"]}}


# ------------------------------------------------------------------------------------------------ decisões sobre missões
def decidir_leituras(df: pd.DataFrame) -> dict:
    """Em D: leitura calibrada (12 parâmetros) contra um ganho e contra só os PFN. Ganho positivo = a calibrada erra menos."""
    out = {}
    for cond in V.E3["condicoes_decisao"]:
        for nome, e_ in (("L3_contra_L0", "por_modelo"), ("L3_contra_so_PFN", "so_pfn")):
            r = {cj: R.ganho_pareado(V._x(df, cj, "D", V.E3["estrategia_principal"], cond)["erro_vetor"], V._x(df, cj, "D", e_, cond)["erro_vetor"], E5["margens"]["erro"]) for cj in CJS}
            out[f"{nome}|{cond}"] = {"decisao": R.conjuncao([x["classe"] for x in r.values()]), "por_conjunto": r}
    return out


def decidir_fiacoes(df: pd.DataFrame, nulos: pd.DataFrame) -> dict:
    """D contra cada família nos mesmos voos. Várias fiações: reamostra fiações e voos. Uma só (uniformes): pareado por voo e válido só para ela."""
    out = {}
    for (cond, fam), g in nulos.groupby(["condicao", "familia"]):
        for m, (col, sinal) in METR.items():
            r = {}
            for cj in CJS:
                x = g[g["conjunto"] == cj].pivot(index="semente_fiacao", columns="semente", values=col).astype(float)
                if x.isna().any().any():
                    raise ValueError("voos incompletos")
                d = V._x(df, cj, "D", V.E3["estrategia_principal"], cond).loc[x.columns, col].to_numpy(float)
                if len(x) > 1:
                    y = R.ganho_cruzado(sinal * d, sinal * x.to_numpy())
                    y["classe"] = R.classificar(y["ic95"], E5["margens"][m])
                elif m == "erro":
                    y = R.ganho_pareado(d, x.to_numpy()[0], E5["margens"][m])
                else:                                                     # taxas pareadas: Bonett–Price, como em G1 a G3; o bootstrap colapsa sem voos discordantes
                    z = fe.ic_taxa(d, x.to_numpy()[0])
                    y = {"ganho": z["media"], "ic95": z["ic95"], "classe": R.classificar(z["ic95"], E5["margens"][m])}
                r[cj] = {**y, "fiacoes": len(x), "voos": x.shape[1]}
            out[f"{fam}|{cond}|{m}"] = {"decide": m in E5["estagio3"]["decidem"], "decisao": R.conjuncao([x["classe"] for x in r.values()]), "por_conjunto": r}
    return out


# ------------------------------------------------------------------------------------------------ conferências: se uma falha, o estágio não emite decisão
def conferir_regime(d: pd.DataFrame, infos: list, n: int, vistas: set) -> dict:
    """n: fiações por família. vistas: assinaturas das fiações exploratórias."""
    x, fam = d[(d["comparacao"] == "B") & (d["leitura"] == L)], E5["estagio1"]["familias"]
    q = x[x["familia"].isin(fam)].groupby(["conjunto", "familia"])["semente"].agg(["size", "nunique"])
    med = d[d["familia"] == "medida"].pivot_table(index="conjunto", columns="comparacao", values=E5["estagio1"]["metricas"])
    sha = [(i["conjunto"], i["sha256"]) for i in infos]
    return {"completa": len(q) == len(CJS) * len(fam) and bool((q == n).all().all()), "erro_finito": bool(np.isfinite(x[E5["estagio1"]["metricas"]]).all().all()),
            "D_recalibrado_igual_a_interface_do_estagio2": all(bool(np.allclose(med[m]["A"], med[m]["B"], rtol=1e-6)) for m in E5["estagio1"]["metricas"]),
            "fiacoes_distintas": len(set(sha)) == len(sha), "nenhuma_fiacao_exploratoria": not {s for (_, s), i in zip(sha, infos) if i["familia"] in fam} & vistas,
            "graus_e_graus_ei_identicos": all(i["igual_ao_nulo_ei"] for i in infos if i["familia"] == "religado_graus")}


def _encaixadas(df: pd.DataFrame) -> dict:
    fs = sorted(P.rr.FOLGAS)
    c = {k: df[k].astype(bool) for f in fs for k in (f"entrou_{f}", f"parou_{f}", f"permaneceu_{f}")}
    return {"erro_finito": bool(np.isfinite(df["erro_vetor"]).all()), "permaneceu_implica_parou_implica_entrou": all(bool((c[f"permaneceu_{f}"] <= c[f"parou_{f}"]).all() and (c[f"parou_{f}"] <= c[f"entrou_{f}"]).all()) for f in fs),
            "mais_energia_nao_reduz_entrada": all(bool((c[f"entrou_{a}"] <= c[f"entrou_{b}"]).all()) for a, b in zip(fs, fs[1:]))}


def _completa(df: pd.DataFrame, celulas: int, n: dict) -> bool:
    """n = {condição: voos}: toda célula tem exatamente as n primeiras sementes da condição."""
    k = ["conjunto", "modelo", "estrategia", "familia", "semente_fiacao"]
    return set(df["condicao"]) == set(n) and all(len(g := x.groupby(k)["semente"].agg(["size", "nunique"])) == celulas and bool((g == v).all().all()) for c, v in n.items() for x in [df[df["condicao"] == c]])


def conferir_missoes(df: pd.DataFrame, info: pd.DataFrame, celulas: int, n: dict, ref: pd.DataFrame | None = None) -> dict:
    """ref: lotes do estágio 2. Os sinais filtrados do voo gravado precisam ser os mesmos para todos os modelos, inclusive entre estágios."""
    k = ["condicao", "primeira_semente"]
    s = pd.concat([info[info["calibrou"].astype(bool)], *([] if ref is None else [ref.merge(info[k].drop_duplicates(), on=k)])])
    return {"completa": _completa(df, celulas, n), **_encaixadas(df), "sinais_identicos": bool((s.groupby(k)["sinais_sha256"].nunique() == 1).all())}


# ------------------------------------------------------------------------------------------------ estágios
def _csv(df: pd.DataFrame, f: Path) -> None:
    df.to_csv(f, index=False, float_format="%.9g", compression={"method": "gzip", "mtime": 0})


def _gravar(pasta: Path, estagio: str, inicio: datetime, conf: dict, decisoes, **extra) -> dict:
    f = pasta / DECISAO[estagio]
    if f.exists():
        raise FileExistsError(f"{f.name} já existe: a avaliação não se repete")
    r = {"conferencias": conf, "decisoes": decisoes() if all(conf.values()) else None, **extra,
         "metadados": P.rr._meta(inicio) | {"config": P.CFG, "impressao": impressao(), "nota": "duracao_s conta só a última retomada; o tempo por lote está em lotes_*.csv"},
         "sha256_saidas": {x.name: _sha(x) for x in sorted(pasta.glob("*.gz"))}}
    f.write_text(json.dumps(r, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    if not all(conf.values()):
        raise RuntimeError(f"conferência falhou, sem decisão: {[k for k, v in conf.items() if not v]}")
    return r


def anteriores(estagio: str, pasta: Path) -> dict:
    """Decisões dos estágios já concluídos. Recusa pular um estágio, seguir depois de uma conferência reprovada e repetir um estágio."""
    if (pasta / DECISAO[estagio]).exists():
        raise FileExistsError(f"{DECISAO[estagio]} já existe: a avaliação não se repete")
    out = {}
    for e in list(DECISAO)[:list(DECISAO).index(estagio)]:
        if not (pasta / DECISAO[e]).exists():
            raise RuntimeError(f"o estágio {e} ainda não tem decisão")
        out[e] = json.loads((pasta / DECISAO[e]).read_text(encoding="utf-8"))
        if out[e]["decisoes"] is None:
            raise RuntimeError(f"o estágio {e} foi reprovado nas conferências")
    return out


def regime(sems: list, processos: int, pasta: Path) -> tuple:
    fam = E5["estagio1"]["familias"]
    r = em_lotes(_regime, [t for t in N.tarefas_nulos(sems) if t[1] in (*fam, "medida", *N.NUL["uniformes"])], processos, pasta / "regime")
    return pd.DataFrame([y for x in r for y in x["linhas"]]), [x["info"] for x in r]


def executar(estagio: str, processos: int, pasta: Path, voos: list, sems: list, n_missoes: dict, n_fiacoes: int, n_voos: int, familias: list | None = None) -> dict:
    ant, inicio = anteriores(estagio, pasta), datetime.now(timezone.utc)
    d, infos = regime(sems, processos, pasta)
    if estagio == "regime":
        dec = pd.DataFrame([y for x in em_lotes(Q._uma, infos, processos, pasta / "decodificador") for y in x])
        _csv(d, pasta / "regime.csv.gz")
        _csv(dec, pasta / "decodificador.csv.gz")
        (pasta / "interfaces.json.gz").write_bytes(gzip.compress(json.dumps(infos, default=float).encode(), mtime=0))
        vistas = {x["sha256"] for x in json.loads((P.SAIDA / "etapa3_interfaces.json").read_text(encoding="utf-8"))["fiacoes"] if x["semente"] not in sems}
        return _gravar(pasta, estagio, inicio, conferir_regime(d, infos, len(sems), vistas), lambda: decidir_regime(d, dec))
    df, info = juntar(em_lotes(_missao, [t for c, n in n_missoes.items() for t in tarefas_missoes(celulas_principais(), [], voos[:n], c)], processos, pasta / "missoes"))
    if estagio == "missoes":
        _csv(df, pasta / "missoes.csv.gz")
        info.to_csv(pasta / "lotes_missoes.csv", index=False)
        return _gravar(pasta, estagio, inicio, conferir_missoes(df, info, len(celulas_principais()), n_missoes), lambda: V.decidir(df[df["estrategia"].isin([*V.E3["estrategias"], "-"])]) | decidir_leituras(df))
    fam = R.familias_para_missoes(ant["regime"]["decisoes"]["erro_cruzeiro"]) if familias is None else familias        # as missões são em voo frontal
    rots = [_rot(cj, "nulo", "por_modelo_leitura", f, s) for f in fam for s in sems[:n_fiacoes] for cj in CJS] + [_rot(cj, "nulo", "por_modelo_leitura", f) for f in N.NUL["uniformes"] for cj in CJS]
    conds = E5["estagio3"]["condicoes"]
    nu, inf = juntar(em_lotes(_missao, [t for k in conds for t in tarefas_missoes(rots, infos, voos[:n_voos], k)], processos, pasta / "fiacoes"))
    _csv(nu, pasta / "fiacoes.csv.gz")
    inf.to_csv(pasta / "lotes_fiacoes.csv", index=False)
    return _gravar(pasta, estagio, inicio, conferir_missoes(nu, inf, len(rots), {k: n_voos for k in conds}, info), lambda: decidir_fiacoes(df, nu), familias=fam)


def final(estagio: str, processos: int, pasta: Path = P.SAIDA / "final") -> dict:
    voos, sems = P.sementes("final"), P.sementes("nulos_final")           # PermissionError enquanto não houver congelamento
    exigir_congelamento()
    c = E5["estagio3"]
    return executar(estagio, processos, pasta, voos, sems[:E5["estagio1"]["realizacoes"]], E5["estagio2"]["voos"], c["realizacoes"], c["voos"])


def ensaio(processos: int, pasta: Path, voos: int = 2) -> dict:
    """Percorre os três estágios com uma fiação exploratória por família e voos de desenvolvimento. Confere o caminho; os números não decidem nada."""
    a = (pasta, P.sementes("desenvolvimento")[:voos], P.sementes("nulos_exploracao")[:1], {c: voos for c in E5["estagio2"]["voos"]}, 1, voos, E5["estagio1"]["familias"])
    return {e: executar(e, processos, *a)["conferencias"] for e in DECISAO}


def estimar(cal_s: float, lote_s: float, processos: int) -> dict:
    """Horas de parede de cada estágio, do tempo por fiação calibrada e por lote de 50 voos."""
    a, c = E5["estagio1"], E5["estagio3"]
    n = {"regime": a["realizacoes"] * len(a["familias"]) * len(CJS) * cal_s, "missoes": len(celulas_principais()) * sum(E5["estagio2"]["voos"].values()) / E5["lote_voos"] * lote_s,
         "fiacoes_se_todas_as_familias_passarem": (c["realizacoes"] * len(a["familias"]) + len(N.NUL["uniformes"])) * len(CJS) * len(c["condicoes"]) * c["voos"] / E5["lote_voos"] * lote_s}
    return {k: v / processos / 3600 for k, v in n.items()}


def custo(processos: int) -> dict:
    """Tempo e memória com sementes de custo. Nenhum erro é impresso nem gravado."""
    t0, ids = time.perf_counter(), P.sementes("custo")[:50]
    tr = [(cj, f, s) for f, s, cj in zip(("pesos_embaralhados", "religado_graus", "embaralhado_blocos", "religado_blocos") * 2, [x for x in P.sementes("nulos_custo") for _ in "ab"], ("hemibrain", "malecns", "malecns", "hemibrain") * 2)]
    with ProcessPoolExecutor(processos) as ex:
        a = list(ex.map(_regime, tr))
        t1 = time.perf_counter()
        inf = [x["info"] for x in a]
        rots = [_rot("hemibrain", "D", "por_modelo_leitura"), _rot("malecns", "D", "so_pfn")] + [_rot(i["conjunto"], "nulo", "por_modelo_leitura", i["familia"], i["semente"]) for i in inf[:2]]
        b = list(ex.map(_missao, [t for r in rots for t in tarefas_missoes([r], inf, ids, "C4")]))
        t2 = time.perf_counter()
        gde = list(ex.map(_missao, [t for r in rots for t in tarefas_missoes([r], inf, P.sementes("custo"), "C4", 200)]))      # lote de 200: há custo fixo por lote
    cal, mis = np.array([x["info"]["duracao_s"] for x in a]), np.array([x["info"]["duracao_s"] for x in b])
    r = {"processos": processos, "calibracao_por_fiacao_s": {"media": cal.mean(), "min": cal.min(), "max": cal.max()}, "missao_por_lote_de_50_s": {"media": mis.mean(), "min": mis.min(), "max": mis.max()},
         "memoria_max_por_processo_mb": max([x["mem_mb"] for x in a] + [x["info"]["memoria_max_mb"] for x in b]), "parede_regime_s": t1 - t0, "parede_missoes_s": t2 - t1,
         "missao_por_lote_de_200_s": {"media": np.mean([x["info"]["duracao_s"] for x in gde]), "max": max(x["info"]["duracao_s"] for x in gde)}, "memoria_max_lote_200_mb": max(x["info"]["memoria_max_mb"] for x in gde),
        
         "estimativa_h": estimar(cal.mean(), mis.mean(), processos), "plataforma": P.rr.platform.platform()}
    (P.SAIDA / "etapa5_custo.json").write_text(json.dumps(r, indent=1, default=float) + "\n", encoding="utf-8")
    return r


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["custo", "ensaio", "final"])
    ap.add_argument("--estagio", choices=["regime", "missoes", "fiacoes"], default="regime")
    ap.add_argument("--processos", type=int, default=E5["processos"])
    ap.add_argument("--pasta", type=Path, help="só para o ensaio")
    a_ = ap.parse_args()
    if a_.acao == "final":
        r_ = final(a_.estagio, a_.processos)
        print(json.dumps(r_["conferencias"], indent=1))
    elif a_.acao == "ensaio":
        if a_.pasta is None or P.SAIDA in a_.pasta.resolve().parents:
            sys.exit("o ensaio precisa de uma --pasta fora dos resultados")
        print(json.dumps(ensaio(a_.processos, a_.pasta), indent=1))
    else:
        print(json.dumps(custo(a_.processos), indent=1, default=float))
