"""Controle angular das contagens PFN → hΔB (experimento 2.3 do artigo 1; config/controle_fase.yaml; docs/controle_fase_protocolo.md).

Permuta as contagens de sinapses só entre arestas PFN → hΔB presentes em D, dentro de estratos definidos pelo par ordenado de tipos, pelo lado do
PFN e pela faixa da diferença de fase anatômica circular entre origem e destino. A referência usa os mesmos estratos sem a faixa angular.
Cada rede é recalibrada com a leitura L3 e avaliada nas duas grades da análise principal, com o código de interface_nulos sem alteração.

  python src/camada2/controle_fase.py estratos                 # tamanhos dos estratos e frações permutáveis (não simula)
  python src/camada2/controle_fase.py custo --processos 4      # piloto de tempo e memória com as sementes de custo; não grava erros
  python src/camada2/controle_fase.py executar --processos 4   # todas as famílias; retoma de onde parou
  python src/camada2/controle_fase.py analisar                 # decisões, tabelas e resumo a partir de redes.csv.gz
"""
import argparse
import hashlib
import json
import math
import resource
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h2_substrato as h  # noqa: E402
import interface_nulos as N  # noqa: E402
import interface_prospectiva as R  # noqa: E402
import retorno_reto as rr  # noqa: E402

RAIZ = Path(__file__).resolve().parents[2]
ARQ = RAIZ / "config" / "controle_fase.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA = RAIZ / CFG["saida"]
CJS, AV, DEC = CFG["conjuntos"], CFG["avaliacao"], CFG["decisao"]
MODULO = "src/camada2/controle_fase.py"
GRAU = np.pi / 180.0
PRINCIPAIS = ("angular", "referencia")
BIN_PERFIL = 10.0                                                         # graus: resolução fina para medir a preservação do perfil angular


def _sha(f: Path) -> str:
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def conferir_heranca() -> None:
    for arq, sha in CFG["herda"].items():
        if _sha(RAIZ / arq) != sha:
            raise RuntimeError(f"{arq} mudou: o protocolo herdado não pode ser alterado")


def sementes(nome: str) -> list:
    s = CFG["sementes"][nome]
    return list(range(s["inicio"], s["inicio"] + s["n"]))


def estratos_de(familia: str) -> dict:
    """{largura_graus, centro_graus} da família."""
    e = CFG["familias"][familia]["estratos"]
    return CFG["estratos"][e] if e in CFG["estratos"] else CFG["estratos"]["sensibilidade"][e]


# ------------------------------------------------------------------------------------------------ fases e faixas
def wrap(x: np.ndarray) -> np.ndarray:
    """Ângulo em [−180, 180)."""
    return (np.asarray(x, float) + 180.0) % 360.0 - 180.0


def faixa(delta: np.ndarray, largura: float, centro: float = 0.0) -> np.ndarray:
    """Índice da faixa semiaberta [início, fim) de largura `largura` com a faixa 0 centrada em `centro`; a circunferência fecha (mod 360/largura)."""
    if 360.0 % largura:
        raise ValueError("a largura precisa dividir 360")
    k = int(round(360.0 / largura))
    d = np.round(wrap(np.asarray(delta, float) - centro), int(-math.log10(CFG["fase"]["arredondar_graus"])))
    return (np.floor((d + largura / 2.0) / largura).astype(int)) % k


def limites(k: np.ndarray, largura: float, centro: float = 0.0) -> tuple:
    """(início, fim) em graus de cada faixa k, já com o centro, em [−180, 180)."""
    ini = wrap(centro + np.asarray(k) * largura - largura / 2.0)
    return ini, wrap(ini + largura)


@lru_cache(maxsize=None)
def _circuito_medido(cj: str):
    return N.circuito_de(cj, N.fiacao(cj, "medida"))


@lru_cache(maxsize=None)
def bloco(cj: str) -> pd.DataFrame:
    """Arestas PFN → hΔB de D. Índice = posição em interface_nulos.arestas(cj)[0]. Colunas: tipo e lado do PFN, fases, δ e Δ."""
    a, tipo, lado = N.arestas(cj)
    cfg, n = h.config_conjunto(cj), _circuito_medido(cj).neuronios.set_index("root_id")
    tp, tq = a["pre_pt_root_id"].map(tipo), a["post_pt_root_id"].map(tipo)
    m = tp.str.match(CFG["bloco"]["origem"]) & tq.str.match(CFG["bloco"]["destino"])
    b = a[m].copy()
    b["tipo"], b["lado"] = tp[m], a.loc[m, "pre_pt_root_id"].map(lado)
    if b["lado"].isna().any() or not set(b["lado"]) <= {"left", "right"}:
        raise ValueError("PFN sem lado")
    desl = cfg["controle_positivo"]["deslocamento_graus"]
    b["fase_pre"] = n.loc[b["pre_pt_root_id"], "fase"].to_numpy(float)
    b["fase_pos"] = n.loc[b["post_pt_root_id"], "fase"].to_numpy(float)
    b["delta_j"] = [desl[t][l] * cfg["sigma_lateral"] for t, l in zip(b["tipo"], b["lado"])]
    b["delta"] = wrap(b["fase_pos"] - b["fase_pre"] - b["delta_j"])
    if not np.isfinite(b[["fase_pre", "fase_pos"]]).all().all():
        raise ValueError("fase ausente no bloco")
    return b


def rotulos(cj: str, largura: float, centro: float = 0.0) -> tuple:
    """(rótulo inteiro por aresta do bloco, nomes "tipo|lado|faixa" em ordem crescente do rótulo)."""
    b = bloco(cj)
    nomes = (b["tipo"] + "|" + b["lado"] + "|" + pd.Series(faixa(b["delta"], largura, centro), index=b.index).astype(str)).to_numpy(str)
    u, inv = np.unique(nomes, return_inverse=True)
    return inv, u


# ------------------------------------------------------------------------------------------------ fiações
def permutar(c: np.ndarray, rot: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Permuta c dentro de cada rótulo, estratos em ordem crescente."""
    out = np.asarray(c, float).copy()
    for k in np.unique(rot):
        i = np.flatnonzero(rot == k)
        out[i] = rng.permutation(out[i])
    return out


def fiacao(cj: str, familia: str, semente: int | None = None) -> pd.DataFrame:
    """Todas as arestas internas de D, com as contagens do bloco PFN → hΔB permutadas por estrato. familia = medida devolve D."""
    a = N.arestas(cj)[0]
    if familia == "medida":
        return a.copy()
    e, b = estratos_de(familia), bloco(cj)
    rot, _ = rotulos(cj, e["largura_graus"], e["centro_graus"])
    c = a["syn_count"].to_numpy(float).copy()
    c[b.index.to_numpy()] = permutar(c[b.index.to_numpy()], rot, np.random.default_rng(semente))
    return a.assign(syn_count=c)


def tabela_estratos(cj: str, familia: str) -> pd.DataFrame:
    """Um estrato por linha: tamanho, contagens distintas, sinapses, se admite permutação, fração esperada de arestas alteradas e log10 do
    número de arranjos distintos (multinomial)."""
    e, b = estratos_de(familia), bloco(cj)
    rot, nomes = rotulos(cj, e["largura_graus"], e["centro_graus"])
    linhas = []
    for k, nome in enumerate(nomes):
        c = b["syn_count"].to_numpy(float)[rot == k]
        _, mult = np.unique(c, return_counts=True)
        tipo, lado, fx = nome.split("|")
        ini, fim = limites(int(fx), e["largura_graus"], e["centro_graus"])
        s = len(c)
        linhas.append({"conjunto": cj, "familia": familia, "estrato": nome, "tipo": tipo, "lado": lado, "faixa": int(fx), "inicio_graus": float(ini), "fim_graus": float(fim),
                       "arestas": s, "contagens_distintas": len(mult), "sinapses": float(c.sum()), "permutavel": bool(s >= 2 and len(mult) >= 2),
                       "arestas_alteradas_esperadas": float(s - (mult ** 2).sum() / s),   # Σ_e (1 − m_{c_e}/s) numa permutação uniforme
                       "log10_arranjos": float((math.lgamma(s + 1) - sum(math.lgamma(m + 1) for m in mult)) / math.log(10))})
    return pd.DataFrame(linhas)


def resumo_estratos(t: pd.DataFrame) -> dict:
    a = t["arestas"]
    return {"estratos": len(t), "arestas": int(a.sum()), "unitarios": int((a == 1).sum()), "arestas_em_unitarios": int(a[a == 1].sum()),
            "estratos_2_a_4": int(a.between(2, 4).sum()), "estratos_5_a_9": int(a.between(5, 9).sum()), "estratos_10_ou_mais": int((a >= 10).sum()),
            "estratos_so_empates": int(((a >= 2) & (t["contagens_distintas"] == 1)).sum()),
            "fracao_arestas_permutaveis": float(a[t["permutavel"]].sum() / a.sum()), "fracao_sinapses_permutaveis": float(t.loc[t["permutavel"], "sinapses"].sum() / t["sinapses"].sum()),
            "fracao_alterada_esperada": float(t["arestas_alteradas_esperadas"].sum() / a.sum()), "mediana_arestas": float(a.median()),
            "log10_arranjos_total": float(t["log10_arranjos"].sum())}


# ------------------------------------------------------------------------------------------------ preservação do perfil angular
def _perfil_fino(b: pd.DataFrame, c: np.ndarray) -> np.ndarray:
    k = faixa(b["delta"], BIN_PERFIL)
    g = np.unique(b["tipo"] + "|" + b["lado"], return_inverse=True)[1]
    out = np.zeros((g.max() + 1, int(360 / BIN_PERFIL)))
    np.add.at(out, (g, k), c)
    return out.ravel()


def propriedades(cj: str, ar: pd.DataFrame) -> dict:
    """Quanto a fiação difere de D no bloco e quanto do perfil angular preserva. Grupos = tipo|lado do PFN."""
    b, a0 = bloco(cj), N.arestas(cj)[0]
    i = b.index.to_numpy()
    c0, c = a0["syn_count"].to_numpy(float)[i], ar["syn_count"].to_numpy(float)[i]
    d = b["delta"].to_numpy() * GRAU
    out = {"fracao_arestas_alteradas": float((c != c0).mean()), "fracao_sinapses_deslocadas": float(np.abs(c - c0).sum() / (2 * c0.sum())),
           "correlacao_perfil_10graus": float(np.corrcoef(_perfil_fino(b, c0), _perfil_fino(b, c))[0, 1])}
    for g, x in b.groupby(["tipo", "lado"]):
        j = b.index.get_indexer(x.index)
        for harm in (1, 2):
            v0, v = (np.sum(y[j] * np.exp(1j * harm * d[j])) / y[j].sum() for y in (c0, c))
            nome = f"{g[0]}_{g[1]}_h{harm}"
            out |= {f"amp_{nome}": float(abs(v)), f"razao_amp_{nome}": float(abs(v) / abs(v0)), f"erro_vetor_{nome}": float(abs(v - v0) / abs(v0))}
    return out


# ------------------------------------------------------------------------------------------------ uma rede
def _mem() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def _rede(t) -> dict:
    """t = (conjunto, família, semente, gravar_erros). Mesmo caminho de interface_nulos._nulo: candidatos L3, escolha e avaliação nas grades."""
    cj, fam, sem, gravar = t
    t0 = time.perf_counter()
    cfg, ar = h.config_conjunto(cj), fiacao(cj, fam, None if sem < 0 else sem)
    if (ar["sinal"] != 1).any():
        raise ValueError("o bloco supõe conexões internas excitatórias")
    circ, p = N.circuito_de(cj, ar), h.parametros_nivel(cj, "D", cfg)
    cands = N.candidatos(circ, p, cfg, (AV["leitura"],))
    cel = [x for x in cands if x["leitura"] == AV["leitura"]]
    rot = {"conjunto": cj, "familia": fam, "semente": sem, "sha256": N.assinatura(ar)}
    comum = {"celulas_regra": sum(x["metodo"] == "regra" for x in cel), "celulas_bisseccao": sum(x["metodo"] == "bisseccao" for x in cel),
             "celulas_sem_folga": sum(not x["atingiu"] for x in cel), "celulas_inuteis": sum(not x["convergiu"] for x in cel), **N.estrutura(circ), **propriedades(cj, ar)}
    linhas = []
    for comp, estrita in [(AV["comparacao"], False)] + [("B_estrita", True)] * ("B_estrita" in AV["relato"]):
        x = N.escolher(cands, AV["leitura"], estrita)
        y = N.linha_falha() if x is None else {"calibrou": True, **N.info(x), **N.avaliar(circ, cfg, x["parametros"], x["alvo"], AV["leitura"], x["coef"])}
        if not gravar:                                                    # piloto de custo: nenhum erro sai do processo
            y = {k: v for k, v in y.items() if k in ("calibrou", "fracao", "alvo", "metodo")}
        linhas.append({**rot, "comparacao": comp, "leitura": AV["leitura"], **y, **comum})
    return {"linhas": linhas, "duracao_s": time.perf_counter() - t0, "mem_mb": _mem()}


def tarefas(familias: list | None = None) -> list:
    """D uma vez por conjunto e, para cada família, as sementes registradas nos dois conjuntos, na ordem semente → conjunto."""
    fams = list(CFG["familias"]) if familias is None else familias
    out = [(cj, "medida", -1, True) for cj in CJS]
    for f in fams:
        out += [(cj, f, s, True) for s in sementes(CFG["familias"][f]["sementes"])[:CFG["familias"][f]["redes"]] for cj in CJS]
    return out


# ------------------------------------------------------------------------------------------------ execução em lotes
def impressao() -> dict:
    return {"config": _sha(ARQ), "modulo": _sha(RAIZ / MODULO), "herda": CFG["herda"]}


def exigir_registro() -> None:
    """Executar exige o protocolo registrado e commitado: configuração e módulo sem mudança local."""
    if CFG["status"] not in ("registrado", "executado"):
        raise PermissionError(f"status = {CFG['status']}")
    conferir_heranca()
    if subprocess.run(["git", "diff", "--quiet", "HEAD", "--", str(ARQ), str(RAIZ / MODULO)], cwd=RAIZ).returncode:
        raise PermissionError("protocolo ou módulo com mudança não commitada")


def em_lotes(funcao, ts: list, processos: int, pasta: Path) -> list:
    """Um arquivo por tarefa; tarefas já gravadas não rodam de novo. Recusa misturar outra configuração, outro código ou outra lista."""
    pasta.mkdir(parents=True, exist_ok=True)
    marca, agora = pasta / "impressao.json", impressao()
    if marca.exists() and json.loads(marca.read_text(encoding="utf-8")) != agora:
        raise RuntimeError("os lotes gravados são de outra configuração ou de outro código")
    marca.write_text(json.dumps(agora, indent=1), encoding="utf-8")
    falta = [(i, t) for i, t in enumerate(ts) if not (pasta / f"{i:05d}.json").exists()]
    with ProcessPoolExecutor(processos) as ex:
        fut = {ex.submit(funcao, t): (i, t) for i, t in falta}
        try:
            for k, f in enumerate(as_completed(fut), 1):
                i, t = fut[f]
                tmp = pasta / f"{i:05d}.tmp"
                tmp.write_text(json.dumps({"tarefa": list(t), "r": f.result()}, default=float), encoding="utf-8")
                tmp.rename(pasta / f"{i:05d}.json")
                if k % 25 == 0 or k == len(falta):
                    print(f"{datetime.now():%d/%m %H:%M} {pasta.name}: {len(ts) - len(falta) + k}/{len(ts)}", flush=True)
        except BaseException:
            ex.shutdown(cancel_futures=True)
            raise
    out = [json.loads((pasta / f"{i:05d}.json").read_text(encoding="utf-8")) for i in range(len(ts))]
    if [x["tarefa"] for x in out] != [list(t) for t in ts]:
        raise RuntimeError("os lotes gravados são de outra lista de tarefas")
    return [x["r"] for x in out]


def custo(processos: int) -> dict:
    """Piloto: 4 redes por conjunto (2 angulares, 2 de referência) com as sementes de custo. Grava só tempo, memória e a previsão."""
    s = sementes("custo")
    ts = [(cj, f, x, False) for f, x in zip(("angular", "angular", "referencia", "referencia"), s[:4]) for cj in CJS]
    t0 = time.perf_counter()
    with ProcessPoolExecutor(processos) as ex:
        r = list(ex.map(_rede, ts))
    parede = time.perf_counter() - t0
    dur = np.array([x["duracao_s"] for x in r])
    n = len(tarefas())
    out = {"processos": processos, "redes_piloto": len(ts), "duracao_por_rede_s": {"media": dur.mean(), "min": dur.min(), "max": dur.max()},
           "parede_piloto_s": parede, "memoria_max_por_processo_mb": max(x["mem_mb"] for x in r), "redes_no_lote": n,
           "previsao_parede_h": {"media": n * dur.mean() / processos / 3600, "pessimista_max": n * dur.max() / processos / 3600},
           "plataforma": rr.platform.platform(), "python": sys.version.split()[0], "numpy": np.__version__,
           "cpus": __import__("os").cpu_count(), "nota": "erros não gravados nem lidos (gravar_erros=False)", "data": datetime.now(timezone.utc).isoformat()}
    SAIDA.mkdir(parents=True, exist_ok=True)
    (SAIDA / "custo.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    return out


def _csv(df: pd.DataFrame, f: Path) -> None:
    df.to_csv(f, index=False, float_format="%.9g", compression={"method": "gzip", "mtime": 0} if f.suffix == ".gz" else None)


def executar(processos: int, pasta: Path | None = None, familias: list | None = None) -> pd.DataFrame:
    exigir_registro()
    pasta = pasta or SAIDA / "lotes"
    t0 = datetime.now(timezone.utc)
    r = em_lotes(_rede, tarefas(familias), processos, pasta)
    df = pd.DataFrame([y | {"duracao_s": x["duracao_s"], "mem_mb": x["mem_mb"]} for x in r for y in x["linhas"]])
    _csv(df, SAIDA / "redes.csv.gz")
    meta = rr._meta(t0) | {"config": CFG, "impressao": impressao(), "processos": processos, "redes": int((df["comparacao"] == AV["comparacao"]).sum()),
                           "parede_ultima_retomada_s": (datetime.now(timezone.utc) - t0).total_seconds(), "duracao_total_cpu_s": float(sum(x["duracao_s"] for x in r))}
    (SAIDA / "execucao.json").write_text(json.dumps(meta, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    return df


# ------------------------------------------------------------------------------------------------ conferências
def conferir(df: pd.DataFrame) -> dict:
    """Cobertura, reprodução de D, distinção das fiações e completude das métricas. Se alguma falha, não há decisão."""
    x = df[df["comparacao"] == AV["comparacao"]]
    ref = pd.read_csv(RAIZ / "resultados/interface_fiacao/final/regime.csv.gz")
    ref = ref[(ref["familia"] == "medida") & (ref["comparacao"] == AV["comparacao"]) & (ref["leitura"] == AV["leitura"])].set_index("conjunto")
    esperado = {(t[0], t[1], t[2]) for t in tarefas()}
    obtido = list(zip(x["conjunto"], x["familia"], x["semente"]))
    tol = AV["reproducao_D"]["tolerancia_rel"]
    d = x[x["familia"] == "medida"].set_index("conjunto")
    sha_d = {cj: d.loc[cj, "sha256"] for cj in CJS}
    perm = x[x["familia"] != "medida"]
    return {"cobertura_completa": set(obtido) == esperado and len(obtido) == len(esperado),
            "D_reproduz_publicado": all(bool(np.isclose(d.loc[cj, m], ref.loc[cj, m], rtol=tol, atol=0)) for cj in CJS for m in AV["metricas"]),
            "metricas_finitas": bool(np.isfinite(x[AV["metricas"]].to_numpy(float)).all()),
            "fiacoes_distintas_por_familia": bool(perm.groupby(["conjunto", "familia"])["sha256"].agg(lambda s: s.nunique() == len(s)).all()),
            "nenhuma_igual_a_D": bool((perm["sha256"] != perm["conjunto"].map(sha_d)).all())}


# ------------------------------------------------------------------------------------------------ análise
def _rng() -> np.random.Generator:
    return np.random.default_rng(DEC["semente_bootstrap"])


def diferenca_familias(d: float, ang: np.ndarray, ref: np.ndarray, n_boot: int | None = None) -> dict:
    """Δ = mediana(ref) − mediana(ang) e F = Δ / (mediana(ref) − D), reamostrando as duas famílias de forma independente (D fixo)."""
    a, r, rng, B = np.asarray(ang, float), np.asarray(ref, float), _rng(), n_boot or DEC["bootstrap"]
    ma = np.median(a[rng.integers(0, len(a), (B, len(a)))], axis=1)
    mr = np.median(r[rng.integers(0, len(r), (B, len(r)))], axis=1)
    dif, den = mr - ma, mr - d
    with np.errstate(divide="ignore", invalid="ignore"):
        f = dif / den
    q = lambda v: [float(y) for y in np.quantile(v, [0.025, 0.975])]  # noqa: E731
    return {"delta": float(np.median(r) - np.median(a)), "ic95_delta": q(dif), "fracao": float((np.median(r) - np.median(a)) / (np.median(r) - d)),
            "ic95_fracao": q(f) if np.isfinite(f).all() else [float("nan")] * 2}


def leitura_conjunta(q1: str, q2: str, q3: str) -> str:
    if q2 == "superior" and q3 == "superior" and q1 == "equivalente":
        return "explica_toda"
    if q2 == "superior" and q3 == "superior" and q1 == "superior":
        return "explica_parte"
    if q2 == "superior" and q3 == "equivalente" and q1 == "superior":
        return "nao_explica"
    return "inconclusiva"


def contraste(x: pd.DataFrame, metrica: str, ang: str = "angular", ref: str = "referencia") -> dict:
    """Q1 a Q4 num conjunto. x: linhas da comparação principal com `familia` e a métrica."""
    d = float(x.loc[x["familia"] == "medida", metrica].iloc[0])
    y = {f: x.loc[x["familia"] == f, metrica].to_numpy(float) for f in (ang, ref)}
    r = {f: {"D": d, "mediana": float(np.median(v)), "n": len(v), **R.posicao(d, v), **R.ganho_fiacoes(d, v)} for f, v in y.items()}
    for f, p in R.holm({f: r[f]["p"] for f in r}).items():
        c = R.classificar(r[f]["ic95"], DEC["margem_pp"])
        r[f] |= {"p_holm": p, "classe": "nao_inferior" if c == "superior" and p > DEC["alfa"] else c}
    q3 = diferenca_familias(d, y[ang], y[ref])
    q3["classe"] = R.classificar(q3["ic95_delta"], DEC["margem_pp"])
    return {"Q1_D_contra_angular": r[ang], "Q2_D_contra_referencia": r[ref], "Q3_referencia_menos_angular": q3,
            "Q4_fracao_explicada": {"fracao": q3["fracao"], "ic95": q3["ic95_fracao"], "interpretavel": r[ref]["classe"] == "superior"},
            "leitura": leitura_conjunta(r[ang]["classe"], r[ref]["classe"], q3["classe"])}


def analisar(df: pd.DataFrame) -> dict:
    x = df[df["comparacao"] == AV["comparacao"]]
    out = {"principal": {}, "sensibilidade": {}}
    for m in AV["metricas"]:
        por = {cj: contraste(x[x["conjunto"] == cj], m) for cj in CJS}
        lei = {por[cj]["leitura"] for cj in CJS}
        out["principal"][m] = {"por_conjunto": por, "leitura_geral": lei.pop() if len(lei) == 1 else "difere_entre_conjuntos",
                               "classes_gerais": {q: R.conjuncao([por[cj][q]["classe"] for cj in CJS]) for q in ("Q1_D_contra_angular", "Q2_D_contra_referencia", "Q3_referencia_menos_angular")}}
        for f in [f for f in CFG["familias"] if f not in PRINCIPAIS]:
            if f in set(x["familia"]):
                out["sensibilidade"].setdefault(m, {})[f] = {cj: contraste(x[x["conjunto"] == cj], m, ang=f) for cj in CJS}
    return out


def tabela_redes(df: pd.DataFrame) -> pd.DataFrame:
    """Medianas e quartis por família, conjunto e métrica (inclui relatos)."""
    x = df[df["comparacao"] == AV["comparacao"]]
    cols = [*AV["metricas"], *AV["relato_metricas"], "fracao_arestas_alteradas", "fracao_sinapses_deslocadas", "correlacao_perfil_10graus", "cv_total_por_hdb",
            *[c for c in x.columns if c.startswith("razao_amp_") or c.startswith("erro_vetor_")]]
    g = x.groupby(["conjunto", "familia"])[cols]
    return pd.concat({"mediana": g.median(), "q25": g.quantile(0.25), "q75": g.quantile(0.75)}, axis=1)


def gravar_analise(df: pd.DataFrame) -> dict:
    conf = conferir(df)
    t = pd.concat([tabela_estratos(cj, f) for cj in CJS for f in CFG["familias"]], ignore_index=True)
    res = {f"{cj}|{f}": resumo_estratos(t[(t["conjunto"] == cj) & (t["familia"] == f)]) for cj in CJS for f in CFG["familias"]}
    out = {"conferencias": conf, "decisoes": analisar(df) if all(conf.values()) else None, "estratos": res,
           "metadados": {"config_sha256": _sha(ARQ), "modulo_sha256": _sha(RAIZ / MODULO), "redes_sha256": _sha(SAIDA / "redes.csv.gz"),
                         "commit": subprocess.run(["git", "rev-parse", "HEAD"], cwd=RAIZ, capture_output=True, text=True).stdout.strip()}}
    t.to_csv(SAIDA / "estratos.csv", index=False, float_format="%.9g")
    tabela_redes(df).to_csv(SAIDA / "resumo_familias.csv", float_format="%.6g")
    (SAIDA / "decisao.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    if not all(conf.values()):
        raise RuntimeError(f"conferência falhou: {[k for k, v in conf.items() if not v]}")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("acao", choices=["estratos", "custo", "executar", "analisar"])
    ap.add_argument("--processos", type=int, default=CFG["execucao"]["processos"])
    a_ = ap.parse_args()
    if a_.acao == "estratos":
        t_ = pd.concat([tabela_estratos(cj, f) for cj in CJS for f in CFG["familias"]], ignore_index=True)
        print(json.dumps({f"{cj}|{f}": resumo_estratos(t_[(t_["conjunto"] == cj) & (t_["familia"] == f)]) for cj in CJS for f in CFG["familias"]}, indent=1))
    elif a_.acao == "custo":
        print(json.dumps(custo(a_.processos), indent=1, default=float))
    elif a_.acao == "executar":
        executar(a_.processos)
    else:
        print(json.dumps(gravar_analise(pd.read_csv(SAIDA / "redes.csv.gz"))["decisoes"], indent=1, default=float)[:4000])
