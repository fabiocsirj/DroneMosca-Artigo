"""Filtragem equivalente antes da H3 (config/filtragem_equivalente.yaml; docs/filtragem_equivalente_desenho.md).

Desenho 2 × 2: arquitetura (A = 8 colunas ideais, navegação convencional) × filtro (base, robusto). O voo gravado é filtrado UMA vez por
filtro e o mesmo sinal vai para as duas arquiteturas. Sensores, filtros, circuito, guiagem e métricas são os de retorno_reto.py (PR #76),
que não muda.

  python src/camada2/filtragem_equivalente.py portao --processos 4
  python src/camada2/filtragem_equivalente.py custo  --processos 4     # só tempo; nenhum erro é gravado
  python src/camada2/filtragem_equivalente.py final  --processos 4     # recusa enquanto status != congelado
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import h2_substrato as h  # noqa: E402
import retorno_reto as rr  # noqa: E402
from etapa2_bussola import commit_git  # noqa: E402
from modelo_taxa import CONFIG as SIM  # noqa: E402

RAIZ = Path(__file__).resolve().parents[2]
ARQ = RAIZ / "config" / "filtragem_equivalente.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA = RAIZ / CFG["saida"]
GRAU, MISSAO, FOLGAS, DIST = rr.GRAU, rr.MISSAO, rr.FOLGAS, CFG["distancia_m"]
METRICAS = ("entrou", "parou", "permaneceu")


def _sha(f: Path) -> str:
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def conferir_heranca():
    for nome, sha in CFG["herda"].items():
        if _sha(RAIZ / nome) != sha:
            raise RuntimeError(f"{nome} mudou desde o registro do protocolo")


def sementes(parte: str) -> list:
    s = CFG["sementes"][parte]
    return list(range(s["inicio"], s["inicio"] + s["n"]))


# ------------------------------------------------------------------------------------------------ sinais filtrados, comuns às arquiteturas
def fluxo_mantido(voo: dict) -> tuple:
    """Sem medida: repete a última VÁLIDA. Antes da primeira válida, usa a velocidade conhecida até a falha (comando inicial, lateral zero).
    Leituras marcadas como inválidas nunca entram. Corrige rr.fluxo_mantido, que nesse início devolvia a primeira leitura inválida."""
    T, B = voo["ok"].shape
    i = np.maximum.accumulate(np.where(voo["ok"], np.arange(T)[:, None], -1), axis=0)
    j, visto = np.arange(B)[None], i >= 0
    return np.where(visto, voo["vf"][i, j], voo["comando"][0]), np.where(visto, voo["vd"][i, j], 0.0)


def filtrar(voo: dict, filtro: str, processo: float, historico: bool = False) -> dict:
    """Rumo (graus) e velocidade no corpo (m/s) entregues a QUALQUER arquitetura. Somente leitura: nenhuma pode alterá-los.
    historico = fluxo mantido original do PR #76, só para o controle de reprodução."""
    f = CFG["filtros"][filtro]
    psi = rr.filtro_rumo(voo, rr.CFG["ekf"]["porta_qui2_1gl"] if f["porta_rumo"] else None)
    vf, vd = rr.fluxo_robusto(voo, processo) if f["velocidade_robusta"] else (rr.fluxo_mantido if historico else fluxo_mantido)(voo)
    s = {"psi": psi, "vf": np.array(vf), "vd": np.array(vd)}
    for x in s.values():
        x.flags.writeable = False
    return {**s, "dt": voo["dt"]}


def assinatura(s: dict) -> str:
    m = hashlib.sha256()
    for k in ("psi", "vf", "vd"):
        m.update(np.ascontiguousarray(s[k]).tobytes())
    return m.hexdigest()


# ------------------------------------------------------------------------------------------------ arquiteturas: sinais -> velocidade no mundo
class Convencional:
    def __init__(self, ganho: float, sinal_lateral: float):
        self.g, self.sg = ganho, sinal_lateral

    def aberta(self, s: dict, dt: float | None = None) -> np.ndarray:
        return self.g * rr._media((s["vf"] + 1j * self.sg * s["vd"]) * np.exp(1j * s["psi"] * GRAU), s)

    def iniciar(self, s: dict, n: int):
        pass

    def trecho(self, rumo, vf, vd, passo_s: float) -> np.ndarray:
        return self.g * (vf + 1j * self.sg * vd).mean(axis=0) * np.exp(1j * rumo * GRAU)


class Circuito:
    def __init__(self, rede, ganho: float):
        self.rede, self.g, self.dt = rede, ganho, None

    def _correr(self, psi, vf, vd, passo_s, media_s):
        vp = MISSAO["velocidade_plena_m_s"]
        return self.g * self.rede.correr(psi, vf / vp, vd / vp, passo_s, media_s, self.dt)["z"]

    def aberta(self, s: dict, bloco_s: float = 20.0) -> np.ndarray:
        self.rede.reinicia()
        T, n, por_s = len(s["psi"]), int(round(bloco_s / s["dt"])), int(round(1 / s["dt"]))
        if all(np.ptp(s[k], axis=0).max() == 0 for k in ("psi", "vf", "vd")):       # entrada constante: o regime se repete depois de 8 s
            z = self._correr(*(s[k][:8 * por_s] for k in ("psi", "vf", "vd")), s["dt"], 1.0)
            return np.concatenate([z, np.repeat(z[-1:], T // por_s - 8, axis=0)])
        return np.concatenate([self._correr(*(s[k][i:i + n] for k in ("psi", "vf", "vd")), s["dt"], 1.0) for i in range(0, T, n)])

    def iniciar(self, s: dict, n: int):
        self.rede.reinicia()
        self._correr(*(s[k][:n] for k in ("psi", "vf", "vd")), s["dt"], n * s["dt"])

    def trecho(self, rumo, vf, vd, passo_s: float) -> np.ndarray:
        return self._correr(np.tile(rumo, (len(vf), 1)), vf, vd, passo_s, len(vf) * passo_s)[0]


def sinal_lateral() -> float:
    """Convenção de v_direita do circuito (anatomia do conjunto). A navegação convencional usa a MESMA."""
    sg = {float(h.config_conjunto(cj)["sigma_lateral"]) for cj in CFG["conjuntos"]}
    if len(sg) != 1:
        raise ValueError("os conjuntos têm sinais laterais diferentes: a convencional não pode ser comum")
    return sg.pop()


def _limpos(ids: tuple) -> tuple:
    voo = rr.gravar_voos(list(ids), CFG["calibracao"]["condicao_ganho"], 1.0)
    return voo["H"], voo["v"]


@lru_cache(maxsize=None)
def montar(arq: str, conjunto: str, fracao: float, ids: tuple) -> tuple:
    """(arquitetura com ganho calibrado, informações). A mesma regra de ganho nas duas, nos mesmos voos `ids`, com sensores ideais."""
    H, v = _limpos(ids)
    if arq == "convencional":
        g = rr.ganho_retorno(v * np.exp(1j * H * GRAU), H, v)
        return Convencional(g, sinal_lateral()), {"ganho": g, "sinal_lateral": sinal_lateral()}
    cfg = h.config_conjunto(conjunto)
    circ = h.carregar_nivel(conjunto, arq, cfg)
    q = rr.ponto_operacao(circ, h.parametros_nivel(conjunto, arq, cfg), cfg, fracao)
    g = rr.ganho_retorno(rr.regime(circ, q, cfg, H, v / MISSAO["velocidade_plena_m_s"]), H, v)
    return Circuito(rr.Rede(circ, q, cfg), g), {"ganho": g, "parametros": {k: float(x) for k, x in q.items()}}


# ------------------------------------------------------------------------------------------------ uma célula: arquitetura × filtro × condição
def avaliar_voo(modelo, voo: dict, filtro: str, processo: float, dist: float, historico: bool = False) -> tuple:
    """Malha aberta (erro do vetor), malha fechada (entrada, parada) e parada de 60 s (permanência), com os sinais do mesmo filtro."""
    ids, cond, usados = voo["ids"], voo["condicao"], {}
    s = filtrar(voo, filtro, processo, historico)
    usados["voo"] = assinatura(s)

    def parada(x):                                                # voo de 10 s de cruzeiro + 60 s parado, com o comando de parar
        sp = filtrar(x, filtro, processo, historico)
        usados["parada"] = assinatura(sp)
        return modelo.aberta(sp)
    deriva = rr.pairar(ids, cond, parada)
    n = int(round(MISSAO["acomodacao_s"] / voo["dt"]))
    vh = modelo.aberta(s)
    modelo.iniciar(s, n)
    fechada = rr.malha_fechada(voo, dist, lambda rumo, a, b: modelo.trecho(rumo, s["vf"][a:b], s["vd"][a:b], voo["dt"]), s["psi"], FOLGAS, deriva)
    return rr.tabela(vh, voo, [dist], lambda _: fechada), usados


def gravar(ids: list, cond: str, dist: float) -> dict:
    return {**rr.gravar_voos(ids, cond, rr.duracao_voo(dist)), "condicao": cond}


def celulas() -> list:
    """(arquitetura, conjunto, condição, filtro, fração de tônica). As células de relato vêm depois das principais."""
    fr, rc, rt = CFG["fracao_tonica"], CFG["relato_componentes"], CFG["relato_tonica"]
    pares = [(c, f) for c in CFG["condicoes"] for f in ("base", "robusto")] + [(rc["condicao"], f) for f in rc["filtros"]]
    circ = [("A", cj, c, f, fr) for c, f in pares for cj in CFG["conjuntos"]]
    circ += [("A", cj, rt["condicao"], f, CFG["fracao_tonica_relato"]) for f in rt["filtros"] for cj in CFG["conjuntos"]]
    return circ + [("convencional", "-", c, f, fr) for c, f in pares]


def _celula(tarefa: tuple) -> dict:
    (arq, cj, cond, filtro, fr), ids, processo, dist = tarefa
    modelo, info = montar(arq, cj, fr, tuple(sementes("calibracao")))
    t0 = time.perf_counter()
    df, usados = avaliar_voo(modelo, gravar(ids, cond, dist), filtro, processo, dist)
    rot = {"arquitetura": arq, "conjunto": cj, "condicao": cond, "filtro": filtro, "tonica": fr}
    return {"df": df.assign(**rot), "info": {**rot, "primeira_semente": ids[0], "voos": len(ids), **info, "sinais_sha256": usados, "duracao_s": time.perf_counter() - t0,
                                          "memoria_max_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}}


def rodar(ex, ids: list, processo: float) -> tuple:
    """Todas as células, em lotes de voos: (tabela na ordem das células e das sementes, informações por lote)."""
    n = CFG["lote_voos"]
    res = list(ex.map(_celula, [(x, ids[i:i + n], processo, DIST) for x in celulas() for i in range(0, len(ids), n)]))
    return pd.concat([x["df"] for x in res], ignore_index=True), [x["info"] for x in res]


def sinais_identicos(infos: list) -> bool:
    """Toda arquitetura recebeu exatamente os mesmos sinais, por condição, filtro e lote, no voo e na parada."""
    grupos = {}
    for x in infos:
        grupos.setdefault((x["condicao"], x["filtro"], x["primeira_semente"]), []).append((x["arquitetura"], x["sinais_sha256"]["voo"], x["sinais_sha256"]["parada"]))
    return all({a for a, _, _ in g} == {"A", "convencional"} and len({(v, p) for _, v, p in g}) == 1 for g in grupos.values())


def conferir_tabela(df: pd.DataFrame, n: int) -> dict:
    """Completude e coerência das métricas."""
    chave = ["arquitetura", "conjunto", "condicao", "filtro", "tonica"]
    f0 = sorted(FOLGAS)
    num = df.select_dtypes("number")
    return {"completa": bool((df.groupby(chave)["semente"].agg(["size", "nunique"]) == n).all().all()) and len(df) == n * len(celulas()),
            "finita": bool(np.isfinite(num.to_numpy(float)).all()),
            "permaneceu_implica_parou_implica_entrou": all(bool((df[f"permaneceu_{f}"] <= df[f"parou_{f}"]).all() and (df[f"parou_{f}"] <= df[f"entrou_{f}"]).all()) for f in f0),
            "mais_energia_nao_reduz_entrada": all(bool((df[f"entrou_{a}"] <= df[f"entrou_{b}"]).all()) for a, b in zip(f0, f0[1:]))}


# ------------------------------------------------------------------------------------------------ estatística e decisão
def ic_media(dif: np.ndarray) -> dict:
    dc = CFG["decisao"]
    rng = np.random.default_rng(dc["semente_bootstrap"])
    m = np.array([dif[rng.integers(0, len(dif), len(dif))].mean() for _ in range(dc["bootstrap"])])
    a = (1 - dc["confianca"]) / 2
    return {"media": float(dif.mean()), "ic95": [float(x) for x in np.quantile(m, [a, 1 - a])]}


def ic_taxa(a: np.ndarray, b: np.ndarray) -> dict:
    """Diferença pareada de proporções a − b, Wald com o ajuste de Bonett e Price (2012): não colapsa sem voos discordantes."""
    a, b, n = np.asarray(a, bool), np.asarray(b, bool), len(a)
    p1, p2 = ((a & ~b).sum() + 1) / (n + 2), ((b & ~a).sum() + 1) / (n + 2)
    z = scipy.stats.norm.ppf(0.5 + CFG["decisao"]["confianca"] / 2)
    m, e = p1 - p2, z * np.sqrt((p1 + p2 - (p1 - p2) ** 2) / (n + 2))
    return {"media": float(a.mean() - b.mean()), "ic95": [float(m - e), float(m + e)], "so_a": int((a & ~b).sum()), "so_b": int((b & ~a).sum())}


def ic_parcela(ar: np.ndarray, ab: np.ndarray, nr: np.ndarray) -> dict:
    """Parcela do filtro em Nr − Ab: (Ar − Ab)/(Nr − Ab), bootstrap pareado. Só é avaliável se o limite inferior do IC do total
    for estritamente positivo: com total nulo ou negativo não há vantagem a repartir, e a razão engana (dois termos negativos dão parcela positiva)."""
    dc = CFG["decisao"]
    rng = np.random.default_rng(dc["semente_bootstrap"])
    M = np.stack([ar - ab, nr - ab], axis=1).astype(float)
    m = np.array([M[rng.integers(0, len(M), len(M))].mean(axis=0) for _ in range(dc["bootstrap"])])
    a = (1 - dc["confianca"]) / 2
    tot = np.quantile(m[:, 1], [a, 1 - a])
    r = {"filtro": float(M[:, 0].mean()), "arquitetura": float((M[:, 1] - M[:, 0]).mean()), "total": float(M[:, 1].mean()), "ic95_total": tot.tolist()}
    if not tot[0] > 0:
        return {**r, "avaliavel": False}
    return {**r, "avaliavel": True, "parcela_filtro": r["filtro"] / r["total"], "ic95": np.quantile(m[:, 0] / m[:, 1], [a, 1 - a]).tolist()}


def tres_vias(ics: list, favoravel, contrario) -> str:
    """Conjunção: +1 se todos os IC são favoráveis, −1 se todos são contrários, 0 se inconclusivo."""
    return 1 if all(favoravel(*x) for x in ics) else -1 if all(contrario(*x) for x in ics) else 0


def decidir(df: pd.DataFrame) -> dict:
    dc, cjs, ent = CFG["decisao"], CFG["conjuntos"], f"entrou_{CFG['decisao']['folga_energia']}"
    x = df[df["tonica"] == CFG["fracao_tonica"]].set_index(["arquitetura", "conjunto", "condicao", "filtro", "semente"]).sort_index()
    ref = x.loc[("convencional", "-", "C0", "base")].index

    def s(arq, cj, cond, filtro, col="erro_vetor"):
        y = x.loc[(arq, "-" if arq == "convencional" else cj, cond, filtro), col]
        if not y.index.equals(ref) or y.isna().any():
            raise ValueError("pares incompletos")
        return y.to_numpy()

    def troca_filtro(cond):
        d = {f"A/{cj}": ic_media(s("A", cj, cond, "robusto") - s("A", cj, cond, "base")) for cj in cjs}
        return {**d, "convencional": ic_media(s("convencional", "-", cond, "robusto") - s("convencional", "-", cond, "base"))}

    def por_arquitetura(dif, fav, con, nomes):
        g = {"A": [v["ic95"] for k, v in dif.items() if k != "convencional"], "convencional": [dif["convencional"]["ic95"]]}
        return {a: nomes[tres_vias(v, fav, con)] for a, v in g.items()}
    out = {}
    f = dc["F1_ganho_do_filtro"]
    d, m = troca_filtro(f["condicao"]), f["margem_m_por_100m"]
    out["F1_ganho_do_filtro"] = {"decisao": por_arquitetura(d, lambda a, b: b < -m, lambda a, b: a > -m, {1: "sustentada", -1: "nao_sustentada", 0: "inconclusiva"}), "diferenca": d}
    f = dc["F2a_arquitetura_erro"]
    c, m = f["condicao"], f["margem_m_por_100m"]
    d = {cj: ic_media(s("A", cj, c, "robusto") - s("convencional", "-", c, "robusto")) for cj in cjs}
    nomes = {1: "nao_inferior", -1: "inferior", 0: "inconclusiva"}
    out["F2a_arquitetura_erro"] = {"decisao": nomes[tres_vias([v["ic95"] for v in d.values()], lambda a, b, m=m: b <= m, lambda a, b, m=m: a > m)], "diferenca": d}
    f = dc["F2b_arquitetura_entrada"]
    c, m = f["condicao"], f["margem_fracao"]
    d = {cj: ic_taxa(s("A", cj, c, "robusto", ent), s("convencional", "-", c, "robusto", ent)) for cj in cjs}
    v = {k: nomes[tres_vias([x["ic95"] for x in d.values()], lambda a, b, k=k: a >= -k, lambda a, b, k=k: b < -k)] for k in (m, f["margem_sensibilidade"])}
    out["F2b_arquitetura_entrada"] = {"decisao": v[m], "sensibilidade": {"margem_fracao": f["margem_sensibilidade"], "resultado": v[f["margem_sensibilidade"]]}, "diferenca": d}
    f = dc["F3_sem_perda_no_ruido"]
    d, m = troca_filtro(f["condicao"]), f["margem_m_por_100m"]
    out["F3_sem_perda_no_ruido"] = {"decisao": por_arquitetura(d, lambda a, b: b <= m, lambda a, b: a > m, {1: "sem_perda", -1: "com_perda", 0: "inconclusiva"}), "diferenca": d}
    f = dc["F4_atribuicao"]
    c, m, d = f["condicao"], f["fracao_min"], {}
    for cj in cjs:
        ab, ar = (s("A", cj, c, k, ent).astype(float) for k in ("base", "robusto"))
        nb, nr = (s("convencional", "-", c, k, ent).astype(float) for k in ("base", "robusto"))
        d[cj] = {**ic_parcela(ar, ab, nr), "outro_caminho": {"arquitetura_com_filtro_base": float((nb - ab).mean()), "filtro_na_convencional": float((nr - nb).mean())},
                 "interacao": ic_media((ar - ab) - (nr - nb))}
    v = tres_vias([x["ic95"] for x in d.values()], lambda a, b: a > m, lambda a, b: b < m) if all(x["avaliavel"] for x in d.values()) else 0
    out["F4_atribuicao"] = {"decisao": {1: "sustentada", -1: "nao_sustentada", 0: "inconclusiva"}[v], "por_conjunto": d}
    return out


def taxas(df: pd.DataFrame) -> list:
    """Erro, entrada, parada e permanência por célula, sem decisão."""
    cols = ["erro_vetor", *[f"{m}_{f}" for m in METRICAS for f in FOLGAS]]
    return df.groupby(["condicao", "tonica", "filtro", "arquitetura", "conjunto"])[cols].mean().reset_index().to_dict("records")


# ------------------------------------------------------------------------------------------------ portão
def _erros_calibracao(arq_cj: tuple) -> dict:
    """Erro do vetor em C4 para cada ruído de processo, nos voos de calibração. A mesma grade e os mesmos voos para as duas arquiteturas."""
    arq, cj = arq_cj
    modelo, info = montar(arq, cj, CFG["fracao_tonica"], tuple(sementes("calibracao")))
    voo = gravar(sementes("calibracao"), CFG["calibracao"]["condicao_processo"], DIST)
    return {"arquitetura": arq, "conjunto": cj, **info,
            "erros": {q: float(rr.tabela(modelo.aberta(filtrar(voo, "robusto", q)), voo, [DIST])["erro_vetor"].mean()) for q in CFG["calibracao"]["grade_processo_m_s_raiz_s"]}}


def escolher_processo(cal: list) -> tuple:
    """Menor média entre arquiteturas: metade para A (média dos conjuntos), metade para a convencional."""
    t = pd.DataFrame([{"arquitetura": x["arquitetura"], "q": q, "erro": e} for x in cal for q, e in x["erros"].items()])
    m = t.groupby(["q", "arquitetura"])["erro"].mean().groupby("q").mean()
    return float(m.idxmin()), {float(k): float(v) for k, v in m.items()}


def _reproducao(arq_cj: tuple) -> dict:
    """Os 20 voos do portão do PR #76, com os ganhos, o ruído de processo e o sinal lateral de lá: precisa dar os mesmos números."""
    arq, cj = arq_cj
    ant = json.loads((rr.SAIDA / "portao.json").read_text(encoding="utf-8"))
    ref = pd.read_csv(rr.SAIDA / "portao_voos.csv")
    if arq == "A":
        modelo, _ = montar(arq, cj, ant["fracao_tonica"], tuple(rr.sementes("calibracao")))
        nomes = {"base": "A"}
    else:
        modelo, nomes = Convencional(1.0, 1.0), {"base": "convencional", "robusto": "ekf_robusto"}
    dif, booleanas, n = 0.0, True, 0
    for c in CFG["condicoes"]:
        for filtro, nome in nomes.items():
            df = avaliar_voo(modelo, gravar(rr.sementes("portao"), c, DIST), filtro, ant["ekf"]["processo"], DIST, historico=True)[0].set_index("semente")
            y = ref[(ref["modelo"] == nome) & (ref["conjunto"] == cj) & (ref["condicao"] == c) & (ref["decodificador"] != "hibrido")].set_index("semente").loc[df.index]
            for k in df.columns:
                if k.startswith(METRICAS):
                    booleanas &= bool((df[k] == y[k]).all())
                elif k.startswith(("erro_vetor", "distancia_final", "menor_distancia")):
                    dif = max(dif, float(np.abs(df[k] - y[k]).max()))
            n += len(df)
    return {"arquitetura": arq, "conjunto": cj, "voos": n, "dif_max": dif, "taxas_iguais": booleanas}


def _controles_circuito(tarefa: tuple) -> dict:
    """Passo de integração pela metade e controle negativo (fases da leitura permutadas, ganho recalibrado), com filtro robusto em C4."""
    cj, processo = tarefa
    ids_cal, ids = tuple(sementes("calibracao")), sementes("controle")
    modelo, _ = montar("A", cj, CFG["fracao_tonica"], ids_cal)
    curta = CFG["portao"]["dt_metade_distancia_m"]
    voo, er = gravar(ids, "C4", curta), {}
    s = filtrar(voo, "robusto", processo)
    for modelo.dt in (SIM["dt_s"] / 2, None):
        er[modelo.dt] = rr.tabela(modelo.aberta(s), voo, [curta])["erro_vetor"].to_numpy()
    H, v = _limpos(ids_cal)
    L = modelo.rede.L
    modelo.rede.L = L[:, np.random.default_rng(ids[0]).permutation(L.shape[1])]
    constante = {"psi": np.tile(H, (80, 1)), "vf": np.full((80, len(H)), v), "vd": np.zeros((80, len(H))), "dt": voo["dt"]}
    neg = Circuito(modelo.rede, 1.0)
    neg.g = rr.ganho_retorno(neg.aberta(constante)[-1], H, v)
    voo = gravar(ids, "C4", DIST)
    e = rr.tabela(neg.aberta(filtrar(voo, "robusto", processo)), voo, [DIST])["erro_vetor"]
    modelo.rede.L = L
    return {"conjunto": cj, "dt_metade_dif_max": float(np.abs(er[None] - er[SIM["dt_s"] / 2]).max()),
            "negativo_erro_medio": float(e.mean()), "negativo_dentro": float((e <= MISSAO["limite_m_por_100m"]).mean())}


def qualidade_sinais(ids: list, processo: float) -> list:
    """RMSE do rumo (graus) e da velocidade no corpo (m/s) de cada filtro, no voo e na parada: propriedade do filtro, sem arquitetura."""
    out = []
    for c in CFG["condicoes"]:
        voo = gravar(ids, c, DIST)
        for f in CFG["filtros"]:
            s, p = filtrar(voo, f, processo), {}
            rr.pairar(ids, c, lambda x, f=f, p=p: p.update(filtrar(x, f, processo)) or rr._media(p["vf"] + 1j * p["vd"], p))
            n = int(round(10 / voo["dt"]))
            out.append({"condicao": c, "filtro": f, "rmse_rumo_graus": float(np.sqrt(np.mean((s["psi"] - voo["H"]) ** 2))),
                        "rmse_velocidade_m_s": float(np.sqrt(np.mean((s["vf"] - voo["v"]) ** 2 + s["vd"] ** 2))),
                        "rmse_velocidade_parada_m_s": float(np.sqrt(np.mean(p["vf"][n:] ** 2 + p["vd"][n:] ** 2)))})
    return out


def dif_filtros_c0(ids: list, processo: float) -> float:
    """Maior diferença entre os dois filtros com sensores ideais, no voo e na parada."""
    guardado = {}
    for f in ("base", "robusto"):
        guardado[f] = [filtrar(gravar(ids, "C0", DIST), f, processo)]
        rr.pairar(ids, "C0", lambda x, f=f: guardado[f].append(filtrar(x, f, processo)) or rr._media(x["vf"] + 0j, x))
    return max(float(np.abs(a[k] - b[k]).max()) for a, b in zip(guardado["base"], guardado["robusto"]) for k in ("psi", "vf", "vd"))


def _meta(inicio) -> dict:
    ent = [ARQ, Path(__file__), *[RAIZ / n for n in CFG["herda"]], RAIZ / "src/camada2/erro_distancia_diagnostico.py", RAIZ / "src/camada2/h2_substrato.py",
           h.ARQ_CFG, RAIZ / "config/simulador.yaml", RAIZ / "config/etapa3.yaml", rr.SAIDA / "portao.json", rr.SAIDA / "portao_voos.csv"]
    for c in CFG["conjuntos"]:
        cfg = h.config_conjunto(c)
        ent += [RAIZ / "config" / f"{c}.yaml", RAIZ / "data/processed" / cfg["circuito"] / "arestas.csv", RAIZ / "data/processed" / cfg["pasta_fases"] / "fases_fb.csv"]
    return {"gerado_em": inicio.isoformat(), "duracao_s": (datetime.now(timezone.utc) - inicio).total_seconds(), "commit_git": commit_git(),
            "plataforma": {"sistema": platform.platform(), "maquina": platform.machine(), "nucleos": os.cpu_count(), "python": platform.python_version(),
                           "numpy": np.__version__, "scipy": scipy.__version__, "omp": os.environ.get("OMP_NUM_THREADS")},
            "config": CFG, "sha256": {str(f.relative_to(RAIZ)): _sha(f) for f in ent}}


def _gravar(nome: str, x: dict):
    SAIDA.mkdir(parents=True, exist_ok=True)
    (SAIDA / nome).write_text(json.dumps(x, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


def portao(processos: int) -> dict:
    conferir_heranca()
    inicio, c, ids = datetime.now(timezone.utc), CFG["portao"], sementes("controle")
    arqs = [("A", cj) for cj in CFG["conjuntos"]] + [("convencional", "-")]
    with ProcessPoolExecutor(processos) as ex:
        rep = ex.map(_reproducao, arqs)
        cal = list(ex.map(_erros_calibracao, arqs))
        processo, grade = escolher_processo(cal)
        ctr = ex.map(_controles_circuito, [(cj, processo) for cj in CFG["conjuntos"]])
        df, infos = rodar(ex, ids, processo)
        rep, ctr = list(rep), list(ctr)
    qual, c0 = qualidade_sinais(ids, processo), dif_filtros_c0(ids, processo)
    q = {(x["condicao"], x["filtro"]): x for x in qual}
    y = df[(df["arquitetura"] == "convencional") & (df["condicao"] == "C0")]["erro_vetor"].max()
    crit = {"sinais_identicos_entre_arquiteturas": sinais_identicos(infos),
            "reproduz_pr76": all(x["dif_max"] <= c["reproducao_max"] and x["taxas_iguais"] for x in rep),
            "filtros_coincidem_em_c0": c0 <= c["sinais_c0_max"],
            "convencional_exata_em_c0": bool(y <= c["convencional_c0_max"]),
            "filtro_robusto_melhora_sinais_em_c4": all(q["C4", "robusto"][k] < q["C4", "base"][k] for k in ("rmse_rumo_graus", "rmse_velocidade_m_s")),
            "controle_negativo_reprova": all(x["negativo_dentro"] <= c["controle_negativo_fracao_max"] for x in ctr),
            "dt_metade": all(x["dt_metade_dif_max"] <= c["dt_metade_max_m_por_100m"] for x in ctr),
            "interface_convergiu": all(x["parametros"]["_convergiu"] == 1 for x in infos if x["arquitetura"] == "A"),
            **conferir_tabela(df, len(ids))}
    r = {"metadados": _meta(inicio), "passou": all(crit.values()), "criterios": crit, "processo": processo, "calibracao": {"media_entre_arquiteturas": grade, "por_arquitetura": cal},
         "reproducao": rep, "dif_filtros_c0": c0, "controles": ctr, "qualidade_sinais": qual, "taxas": taxas(df), "celulas": infos}
    _gravar("portao.json", r)
    df.to_csv(SAIDA / "portao_voos.csv", index=False)
    return r


# ------------------------------------------------------------------------------------------------ custo e avaliação final
def custo(processos: int) -> dict:
    """Tempo de lotes completos com `processos` simultâneos. Os erros são descartados sem leitura."""
    inicio, ids = datetime.now(timezone.utc), sementes("custo")[:CFG["lote_voos"]]
    lotes = int(np.ceil(CFG["sementes"]["final"]["n"] / CFG["lote_voos"]))
    processo = json.loads((SAIDA / "portao.json").read_text(encoding="utf-8"))["processo"]
    todas = celulas()
    amostra = [x for x in todas if x[0] == "A" and x[2] == "C4" and x[3] in ("base", "robusto") and x[4] == CFG["fracao_tonica"]]
    rapidas = [("A", CFG["conjuntos"][0], "C0", "base", CFG["fracao_tonica"]), ("convencional", "-", "C4", "robusto", CFG["fracao_tonica"])]
    with ProcessPoolExecutor(processos) as ex:
        lentas, soltas = ([y["info"] for y in ex.map(_celula, [(x, ids, processo, DIST) for x in g])] for g in (amostra, rapidas))
    s = lambda infos: [round(x["duracao_s"], 1) for x in infos]  # noqa: E731
    pior, c0, conv = max(s(lentas)), *s(soltas)
    n = {"circuito": sum(x[0] == "A" and x[2] != "C0" for x in todas), "circuito_c0": sum(x[0] == "A" and x[2] == "C0" for x in todas), "convencional": sum(x[0] != "A" for x in todas)}
    cpu = lotes * (n["circuito"] * pior + n["circuito_c0"] * c0 + n["convencional"] * conv)
    r = {"metadados": _meta(inicio), "voos_por_lote": len(ids), "lotes_por_celula": lotes, "processos": processos, "s_por_lote": {"circuito_c4": s(lentas), "circuito_c0": c0, "convencional_c4": conv},
         "celulas": n, "estimativa_min": cpu / processos / 60, "estimativa_h_cpu": cpu / 3600, "memoria_max_mb_por_processo": max(x["memoria_max_mb"] for x in lentas)}
    _gravar("custo.json", r)
    return r


def exigir_congelamento() -> float:
    if CFG["status"] != "congelado":
        raise PermissionError(f"status = {CFG['status']}: a avaliação final exige congelamento aprovado por Fabio")
    conferir_heranca()
    r = json.loads((SAIDA / "portao.json").read_text(encoding="utf-8"))
    if not r["passou"]:
        raise PermissionError("o portão não passou")
    if CFG["calibracao"]["processo"] != r["processo"]:
        raise PermissionError("calibracao.processo difere do escolhido no portão")
    if r["metadados"]["sha256"]["src/camada2/filtragem_equivalente.py"] != _sha(Path(__file__)):
        raise PermissionError("o código mudou depois do portão: repita o portão")
    if (SAIDA / "decisao.json").exists():
        raise FileExistsError("a avaliação final já rodou")
    return r["processo"]


def final(processos: int) -> dict:
    processo = exigir_congelamento()
    inicio, ids = datetime.now(timezone.utc), sementes("final")
    with ProcessPoolExecutor(processos) as ex:
        df, infos = rodar(ex, ids, processo)
    SAIDA.mkdir(parents=True, exist_ok=True)
    df.to_csv(SAIDA / "voos.csv.gz", index=False)
    conf = {"sinais_identicos_entre_arquiteturas": sinais_identicos(infos), **conferir_tabela(df, len(ids))}
    r = {"metadados": _meta(inicio), "conferencias": conf, "decisao": decidir(df) if all(conf.values()) else None, "taxas": taxas(df), "celulas": infos}
    _gravar("decisao.json", r)
    return r


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("acao", choices=["portao", "custo", "final"])
    ap.add_argument("--processos", type=int, default=4)
    a = ap.parse_args()
    r = {"portao": portao, "custo": custo, "final": final}[a.acao](a.processos)
    print(json.dumps({k: v for k, v in r.items() if k not in ("metadados", "celulas", "taxas")}, indent=1, ensure_ascii=False, default=float))


if __name__ == "__main__":
    main()
