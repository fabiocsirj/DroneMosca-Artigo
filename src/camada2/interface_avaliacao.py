"""Etapa 3: avaliação prospectiva das interfaces. RASCUNHO: `final` recusa enquanto status != congelado (config/interface_soma.yaml -> etapa3).

  python src/camada2/interface_avaliacao.py custo --processos 4     # tempo e memória nas sementes de custo; os erros não são lidos nem gravados
  python src/camada2/interface_avaliacao.py final --processos 4     # bloqueado até a aprovação de Fabio
"""
import argparse
import hashlib
import json
import time

import numpy as np
import pandas as pd

import filtragem_equivalente as fe
import interface_comparacao as K
import interface_soma as I
import retorno_reto as rr

E3, SAIDA = I.CFG["etapa3"], I.SAIDA
F0 = E3["folga_energia"]
ENTRADA, PERMANENCIA = f"entrou_{F0}", f"permaneceu_{F0}"


def celulas() -> list:
    return [x for x in K.celulas() if x[2] in (*E3["estrategias"], "-")]


def _x(df, cj: str, nv: str, e_: str, cond: str) -> pd.DataFrame:
    m = (df["modelo"] == nv) & (df["condicao"] == cond)
    if nv != "convencional":
        m &= (df["conjunto"] == cj) & (df["estrategia"] == e_)
    x = df[m].set_index("semente").sort_index()
    if not len(x) or x.index.has_duplicates:
        raise ValueError(f"célula ausente ou repetida: {cj} {nv} {e_} {cond}")
    return x


def comparar(df, a: tuple, b: tuple, cond: str) -> dict:
    """a − b, pareado por voo, em cada conectoma. a e b = (modelo, estratégia)."""
    out = {}
    for cj in K.CJS:
        x, y = _x(df, cj, *a, cond), _x(df, cj, *b, cond)
        if not x.index.equals(y.index):
            raise ValueError("pares incompletos")
        out[cj] = {"erro": fe.ic_media((x["erro_vetor"] - y["erro_vetor"]).to_numpy()), "entrada": fe.ic_taxa(x[ENTRADA], y[ENTRADA]),
                   "permanencia": fe.ic_taxa(x[PERMANENCIA], y[PERMANENCIA])}
    return out


def nao_inferior(c: dict, metrica: str) -> str:
    """Conjunção nos dois conectomas. Erro: menor é melhor. Taxas: maior é melhor."""
    m, s = E3["margens"][metrica], 1 if metrica == "erro" else -1
    ics = [sorted(s * np.array(x[metrica]["ic95"])) for x in c.values()]
    return {1: "nao_inferior", -1: "inferior", 0: "inconclusiva"}[fe.tres_vias(ics, lambda lo, hi: hi <= m, lambda lo, hi: lo > m)]


def decidir(df: pd.DataFrame) -> dict:
    L, out = E3["estrategia_principal"], {}
    for nome, a, b in (("G1_A_convencional", ("A", L), ("convencional", "-")), ("G2_B_A", ("B", L), ("A", L)), ("G3_D_B", ("D", L), ("B", L))):
        out[nome] = {}
        for cond in E3["condicoes_decisao"]:
            c = comparar(df, a, b, cond)
            out[nome][cond] = {"decisao": {m: nao_inferior(c, m) for m in E3["margens"]}, "por_conjunto": c}
    g4 = {}
    for cond in E3["condicoes_decisao"]:
        c = comparar(df, ("D", L), ("D", "comum"), cond)
        ganho = fe.tres_vias([x["erro"]["ic95"] for x in c.values()], lambda lo, hi: hi < -E3["margens"]["erro"], lambda lo, hi: lo > -E3["margens"]["erro"])
        g4[cond] = {"decisao": {1: "recupera", -1: "nao_recupera", 0: "inconclusiva"}[ganho], "por_conjunto": c}
    out["G4_correcao_em_D"] = g4
    g5 = {}
    for cond in E3["condicoes_decisao"]:
        pc = {}
        for cj in K.CJS:
            d0, d1, n = (_x(df, cj, *t, cond)["erro_vetor"].to_numpy() for t in (("D", "comum"), ("D", L), ("convencional", "-")))
            r = fe.ic_parcela(-d1, -d0, -n)                        # (D comum − D corrigido) / (D comum − convencional), com o sinal de "maior é melhor"
            pc[cj] = {"interface": r["filtro"], "restante": r["arquitetura"], **{k: r[k] for k in ("total", "ic95_total", "avaliavel")},
                      **({"parcela_interface": r["parcela_filtro"], "ic95": r["ic95"]} if r["avaliavel"] else {})}
        lim = E3["parcela_min"]
        ok = all(x["avaliavel"] for x in pc.values())
        v = fe.tres_vias([x["ic95"] for x in pc.values()], lambda lo, hi: lo > lim, lambda lo, hi: hi < lim) if ok else 0
        g5[cond] = {"decisao": {1: "maior_parte_da_interface", -1: "menor_parte_da_interface", 0: "inconclusiva"}[v], "por_conjunto": pc}
    out["G5_parcela_da_interface"] = g5
    return out


def conferir(df: pd.DataFrame, info: pd.DataFrame, n: dict) -> dict:
    """n = {condição: voos}."""
    k = ["conjunto", "modelo", "estrategia", "condicao"]
    fs = sorted(rr.FOLGAS)
    lote = info.groupby(k).cumcount()
    return {"completa": all(len(x := df[df["condicao"] == c]) == v * len(celulas()) and bool((x.groupby(k)["semente"].nunique() == v).all()) for c, v in n.items()) and set(df["condicao"]) == set(n),
            "erro_finito": bool(np.isfinite(df["erro_vetor"]).all()),
            "sinais_identicos": bool((info.groupby([info["condicao"], lote])["sinais_sha256"].nunique() == 1).all()),
            "permaneceu_implica_parou_implica_entrou": all(bool((df[f"permaneceu_{f}"] <= df[f"parou_{f}"]).all() and (df[f"parou_{f}"] <= df[f"entrou_{f}"]).all()) for f in fs),
            "mais_energia_nao_reduz_entrada": all(bool((df[f"entrou_{a}"] <= df[f"entrou_{b}"]).all()) for a, b in zip(fs, fs[1:]))}


def custo(processos: int) -> dict:
    """Um lote inteiro por processo, em C4, com os modelos mais caros e mais baratos."""
    ids, T = K.sementes("custo"), []
    for x in (("hemibrain", "D", "comum"), ("malecns", "D", "por_modelo_leitura"), ("malecns", "B", "comum"), ("hemibrain", "A", "comum")):
        T.append((x, "C4", ids[:E3["lote_voos"]], False))
    t0 = time.perf_counter()
    with K.ProcessPoolExecutor(processos) as ex:
        inf = [r["info"] for r in ex.map(K._celula, T)]
    s = {i["modelo"]: i["duracao_s"] for i in inf}                 # D: o último medido
    lotes = sum(E3["voos"].values()) / E3["lote_voos"]           # supõe C0 tão caro quanto C4; na prática custa cerca de metade
    total = sum(s.get(nv, 0.0) for _, nv, _ in celulas()) * lotes / processos
    r = {"voos_por_lote": E3["lote_voos"], "processos": processos, "parede_s": time.perf_counter() - t0, "duracao_por_lote_s": s,
         "memoria_max_por_processo_mb": max(i["memoria_max_mb"] for i in inf), "estimativa_final_min": total / 60, "plataforma": rr.platform.platform()}
    (SAIDA / "custo.json").write_text(json.dumps(r, indent=1, default=float) + "\n", encoding="utf-8")
    return r


def final(processos: int) -> dict:
    ids = K.sementes("final")                                      # PermissionError enquanto não houver congelamento
    I.conferir_heranca()
    if hashlib.sha256((SAIDA / "etapa2_calibracao.json").read_bytes()).hexdigest() != E3["calibracao_sha256"]:
        raise RuntimeError("a calibração difere da registrada")
    if (SAIDA / "decisao.json").exists():
        raise FileExistsError("a avaliação final já rodou")
    inicio = rr.datetime.now(rr.timezone.utc)
    r = [K.rodar(ids[:n], [c], processos, E3["lote_voos"], (), celulas()) for c, n in E3["voos"].items()]
    df, info = (pd.concat([x[i] for x in r], ignore_index=True) for i in (0, 1))
    conf = conferir(df, info, E3["voos"])
    r = {"metadados": rr._meta(inicio) | {"config": I.CFG}, "conferencias": conf, "decisoes": decidir(df) if all(conf.values()) else None}
    df.to_csv(SAIDA / "voos.csv.gz", index=False, float_format="%.9g", compression={"method": "gzip", "mtime": 0})
    (SAIDA / "decisao.json").write_text(json.dumps(r, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")
    return r


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("acao", choices=["custo", "final"])
    ap.add_argument("--processos", type=int, default=4)
    a_ = ap.parse_args()
    x_ = {"custo": custo, "final": final}[a_.acao](a_.processos)
    print(json.dumps(x_ if a_.acao == "custo" else x_["conferencias"], indent=1, default=float))
