"""As conclusões sobre D dependem de a grade da calibração parar na fração tônica 1? (config/limite_tonica.yaml)

Acrescenta frações acima de 1 às opções de entrada e refaz a escolha para cada teto. Circuito, ajuste, custo, regra de empate, grades de avaliação e
regras de decisão são os dos módulos publicados, importados sem alteração. O teto 1 reproduz os resultados publicados.

  python src/camada2/limite_tonica.py executar     # retomável: um arquivo por rede
  python src/camada2/limite_tonica.py decidir      # conferências, decisões e tabelas
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")                                        # um fio por processo, antes de carregar o numpy

import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import subprocess  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from datetime import datetime, timezone  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

import calibracao_direcional as C  # noqa: E402
import controle_fase as F  # noqa: E402
import generalizacao_soma as G  # noqa: E402
import h2_substrato as h  # noqa: E402
import interface_execucao as X  # noqa: E402
import interface_leitura as Le  # noqa: E402
import interface_nulos as N  # noqa: E402
import interface_prospectiva as R  # noqa: E402
import interface_soma as I  # noqa: E402

RAIZ = I.RAIZ
ARQ, MODULO = RAIZ / "config" / "limite_tonica.yaml", Path(__file__)
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA, GRUPOS, TETOS, METRICAS, L = RAIZ / CFG["saida"], CFG["grupos"], CFG["tetos"], CFG["metricas"], C.L
T0, T1 = CFG["teto_original"], CFG["teto_decide"]
FRACOES = [*I.CFG["etapa2"]["grade"]["fracao"], *CFG["fracoes_novas"]]
CHAVE = ["conjunto", "familia", "semente"]
rr = N.rr


# ------------------------------------------------------------------------------------------------ redes
def fiacao(grupo: str, cj: str, familia: str, semente: int) -> pd.DataFrame:
    return (F if grupo == "angular" else N).fiacao(cj, familia, None if semente < 0 else semente)


def tarefas() -> list:
    """(grupo, conjunto, família, semente). D e uniformes têm semente −1."""
    out = [("principal", cj, f, -1 if s is None else s) for cj, f, s in C.tarefas()]
    g = GRUPOS["angular"]
    out += [("angular", cj, f, s) for f in g["familias"] for s in F.sementes(F.CFG["familias"][f]["sementes"]) for cj in g["conjuntos"]]
    out += [("flywire", "flywire", "medida", -1)] + [("flywire", "flywire", f, s) for s in G.sementes("nulos") for f in G.FAMILIAS]
    return out


# ------------------------------------------------------------------------------------------------ calibração e avaliação
def calibrar(circ, p: dict, cfg: dict, objetivos: list) -> dict:
    """A sequência de calibracao_direcional.calibrar_rede com as frações novas, e uma escolha por objetivo e teto. Só usa amostras de calibração."""
    sg, (aj, sel), op, cand = cfg["sigma_lateral"], N._dados(), {}, {k: [] for k in objetivos}
    for fr in FRACOES:
        for al in I.CFG["etapa2"]["grade"]["alvo"]:
            if fr == 0 and al == "pfn":
                continue
            q = N.ponto_operacao(circ, p, cfg, fr, al)
            b = {"fracao": fr, "alvo": al, "convergiu": bool(q["_convergiu"])}
            op[C._cel(b)] = {"parametros": q, "atingiu": bool(q["_atingiu"]), "metodo": q["_metodo"], "convergiu": b["convergiu"]}
            if not b["convergiu"]:
                continue
            rede = Le.RedeLida(circ, q, cfg, al)
            A = [N.montar(L, N.atributos(rede, N.estados(rede, a)["r"])) for a in (aj, sel)]
            for k in objetivos:
                o = C.OBJETIVOS[k]
                coef, _ = C.ajustar(o, A[0], aj, sg)
                y = coef @ A[1]
                cand[k].append({**b, "coef": coef.tolist(), "selecao": C.custo(o, y[0] + 1j * y[1], sel, sg)})
    return {"celulas": op, "custos": {k: {C._cel(x): x["selecao"] for x in c} for k, c in cand.items()},
            "escolhas": {k: {str(t): C.selecionar([x for x in c if x["fracao"] <= t], C.OBJETIVOS[k]) for t in TETOS} for k, c in cand.items()}}


def avaliar(circ, cfg: dict, x: dict) -> list:
    """Erros nas grades para cada objetivo e teto. Estados calculados uma vez por opção de entrada."""
    g, est, linhas = N.grades(), {}, []
    for k, por_teto in x["escolhas"].items():
        for t, e in por_teto.items():
            rot = {"objetivo": k, "teto": float(t)}
            if e is None:
                linhas.append({**rot, **N.linha_falha()})
                continue
            c, op = C._cel(e), x["celulas"][C._cel(e)]
            if c not in est:
                rede = Le.RedeLida(circ, op["parametros"], cfg, e["alvo"])
                s = N.estados(rede, g)
                est[c] = N.montar(L, N.atributos(rede, s["r"])), {"residuo_grade": s["residuo"], "saturados_grade": float((s["r"] >= 0.99 * N.RMAX).mean())}
            y = np.asarray(e["coef"]) @ est[c][0]
            linhas.append({**rot, "calibrou": True, "fracao": e["fracao"], "alvo": e["alvo"], "custo_selecao": e["selecao"], "atingiu_folga": op["atingiu"],
                           **N.medir(y[0] + 1j * y[1], cfg["sigma_lateral"]), **est[c][1]})
    return linhas


def _rede(t) -> dict:
    grupo, cj, fam, sem = t
    t0, cfg, ar = time.perf_counter(), h.config_conjunto(cj), fiacao(*t)
    circ = N.circuito_de(cj, ar)
    r = calibrar(circ, h.parametros_nivel(cj, "D", cfg), cfg, GRUPOS[grupo]["objetivos"])
    rot = {"grupo": grupo, "conjunto": cj, "familia": fam, "semente": sem, "sha256": N.assinatura(ar)}
    return {"linhas": [{**rot, **y} for y in avaliar(circ, cfg, r)], "interface": {**rot, "custos": r["custos"], "escolhas": r["escolhas"],
            "parametros": {c: r["celulas"][c]["parametros"] for c in {C._cel(e) for p in r["escolhas"].values() for e in p.values() if e}}}, "duracao_s": time.perf_counter() - t0}


# ------------------------------------------------------------------------------------------------ execução retomável
def conferir_heranca() -> None:
    for arq, sha in CFG["herda"].items():
        if X._sha(RAIZ / arq) != sha:
            raise RuntimeError(f"{arq} mudou: o que já foi publicado não pode ser alterado")


def impressao() -> dict:
    return {"config": X._sha(ARQ), "modulo": X._sha(MODULO)}


def exigir_registro() -> None:
    """Só executa com o protocolo e o módulo já em commit."""
    conferir_heranca()
    fs = [str(ARQ), str(MODULO)]
    if subprocess.run(["git", "ls-files", "--error-unmatch", *fs], cwd=RAIZ, capture_output=True).returncode or subprocess.run(["git", "diff", "--quiet", "HEAD", "--", *fs], cwd=RAIZ).returncode:
        raise PermissionError("protocolo ou módulo fora de commit")


def em_lotes(ts: list, processos: int, pasta: Path) -> list:
    pasta.mkdir(parents=True, exist_ok=True)
    marca, agora = pasta / "impressao.json", impressao()
    if marca.exists() and json.loads(marca.read_text(encoding="utf-8")) != agora:
        raise RuntimeError("os lotes gravados são de outra configuração ou de outro código")
    marca.write_text(json.dumps(agora), encoding="utf-8")
    arq = [pasta / f"{i:05d}.json" for i in range(len(ts))]
    falta, t0 = [i for i in range(len(ts)) if not arq[i].exists()], time.perf_counter()
    with ProcessPoolExecutor(processos) as ex:
        fut = {ex.submit(_rede, ts[i]): i for i in falta}
        try:
            for k, f in enumerate(as_completed(fut), 1):
                tmp = arq[fut[f]].with_suffix(".tmp")
                tmp.write_text(json.dumps(f.result(), default=float), encoding="utf-8")
                tmp.rename(arq[fut[f]])
                if k % 100 == 0 or k == len(falta):
                    print(f"{datetime.now():%d/%m %H:%M} {len(ts) - len(falta) + k}/{len(ts)}, faltam cerca de {(time.perf_counter() - t0) / k * (len(falta) - k) / 60:.0f} min", flush=True)
        except BaseException:
            ex.shutdown(cancel_futures=True)
            raise
    return [json.loads(a.read_text(encoding="utf-8")) for a in arq]


def _csv(df: pd.DataFrame, nome: str) -> None:
    df.to_csv(SAIDA / nome, index=False, float_format="%.9g", **({"compression": {"method": "gzip", "mtime": 0}} if nome.endswith(".gz") else {}))


def _json(nome: str, x) -> None:
    (SAIDA / nome).write_text(json.dumps(x, indent=1, ensure_ascii=False, default=float) + "\n", encoding="utf-8")


def executar(processos: int) -> None:
    exigir_registro()
    ini = datetime.now(timezone.utc)
    r = em_lotes(tarefas(), processos, SAIDA / "lotes")
    _csv(pd.DataFrame([y for x in r for y in x["linhas"]]), "redes.csv.gz")
    (SAIDA / "interfaces.json.gz").write_bytes(gzip.compress(json.dumps([x["interface"] for x in r]).encode(), mtime=0))
    _json("execucao.json", rr._meta(ini) | {"config": CFG, "impressao": impressao(), "processos": processos, "redes": len(r), "cpu_s_por_rede": pd.Series([x["duracao_s"] for x in r]).describe().to_dict(),
                                            "sha256": {n: X._sha(SAIDA / n) for n in ("redes.csv.gz", "interfaces.json.gz")}})


# ------------------------------------------------------------------------------------------------ conferências e decisões
def publicados() -> pd.DataFrame:
    """Os resultados publicados das mesmas redes, no formato grupo × objetivo."""
    a = pd.read_csv(C.SAIDA / "redes.csv.gz")
    a = a[a["objetivo"].isin(GRUPOS["principal"]["objetivos"])].assign(grupo="principal")
    b = pd.read_csv(F.SAIDA / "redes.csv.gz")
    b = b[(b["comparacao"] == "B") & b["familia"].isin(GRUPOS["angular"]["familias"])].assign(grupo="angular", objetivo="missao")
    d = pd.read_csv(G.SAIDA / "regime.csv.gz", low_memory=False)
    d = G._principal(G.principais(d), "L3")
    d = d[d["conjunto"] == "flywire"].assign(grupo="flywire", objetivo="missao")
    return pd.concat([x[["grupo", "objetivo", *CHAVE, "fracao", "alvo", *METRICAS]] for x in (a, b, d)], ignore_index=True)


def reproduzir(df: pd.DataFrame) -> pd.DataFrame:
    m = df[df["teto"] == T0].merge(publicados(), on=["grupo", "objetivo", *CHAVE], suffixes=("", "_o"), how="outer", validate="one_to_one", indicator=True)
    out = m[["grupo", "objetivo", *CHAVE]].copy()
    out["pareada"] = m["_merge"] == "both"
    out["mesma_opcao"] = (m["fracao"] == m["fracao_o"]) & (m["alvo"] == m["alvo_o"])
    for k in METRICAS:
        out[f"dif_{k}"] = np.abs(m[k] / m[f"{k}_o"] - 1)
    return out


def conferir(df: pd.DataFrame, rep: pd.DataFrame) -> dict:
    n = sum(len(GRUPOS[t[0]]["objetivos"]) for t in tarefas()) * len(TETOS)
    u = df.drop_duplicates(["grupo", *CHAVE])
    return {"cobertura_completa": len(df) == n and not df.duplicated(["grupo", "objetivo", "teto", *CHAVE]).any(), "erros_finitos": bool(np.isfinite(df[METRICAS]).all().all()),
            "fiacoes_distintas": not u.duplicated(["conjunto", "sha256"]).any(), "pareadas": bool(rep["pareada"].all()), "mesma_opcao_do_publicado": bool(rep["mesma_opcao"].all()),
            "publicado_reproduzido": bool((rep[[f"dif_{k}" for k in METRICAS]] <= CFG["reproducao_rtol"]).all().all())}


def _classes(r: dict) -> dict:
    """{comparação: classe} de estagio1 (por conjunto e conjunta) ou de contraste."""
    return {**{f"{cj}|{f}": y["classe"] for cj, z in r["por_conjunto"].items() for f, y in z.items()}, **{f"conjunta|{f}": c for f, c in r["decisao"].items()}}


def analisar(df: pd.DataFrame) -> dict:
    """Por comparação: decisão em cada teto, conclusão mantida ou não e mudança pareada do ganho entre os tetos 1 e 6."""
    out = {}
    casos = [("principal", o, m) for o in GRUPOS["principal"]["objetivos"] for m in METRICAS] + [("flywire", "missao", m) for m in METRICAS]
    for g, o, m in casos:
        x = df[(df["grupo"] == g) & (df["objetivo"] == o)]
        fams, cjs = (C.DEC["familias"], GRUPOS[g]["conjuntos"])
        r = {t: (R.estagio1(x[x["teto"] == t], fams, m) if g == "principal" else G.estagio1(x[x["teto"] == t], m, cjs)) for t in TETOS}

        def v(t, cj, f):
            return x[(x["teto"] == t) & (x["conjunto"] == cj) & (x["familia"] == f)].set_index("semente")[m].sort_index()
        mud = {cj: {f: C.mudanca(v(T0, cj, "medida").iloc[0], v(T0, cj, f), v(T1, cj, "medida").iloc[0], v(T1, cj, f)) for f in fams} for cj in cjs}
        a, b = _classes(r[T0]), _classes(r[T1])
        out[f"{g}|{o}|{m}"] = {"tetos": {str(t): y for t, y in r.items()}, "mudanca": mud, "mudaram": {k: [a[k], b[k]] for k in a if a[k] != b[k]}}
    x = df[(df["objetivo"] == "missao") & ((df["grupo"] == "angular") | ((df["grupo"] == "principal") & (df["familia"] == "medida")))]
    for m in METRICAS:
        r = {t: {cj: F.contraste(x[(x["teto"] == t) & (x["conjunto"] == cj)], m) for cj in GRUPOS["angular"]["conjuntos"]} for t in TETOS}

        def cl(t):
            return {**{f"{cj}|{q}": y[q]["classe"] for cj, y in r[t].items() for q in y if q[:2] in ("Q1", "Q2", "Q3")}, **{f"{cj}|leitura": y["leitura"] for cj, y in r[t].items()}}
        a, b = cl(T0), cl(T1)
        out[f"angular|missao|{m}"] = {"tetos": {str(t): y for t, y in r.items()}, "mudaram": {k: [a[k], b[k]] for k in a if a[k] != b[k]}}
    return out


def saturacao(df: pd.DataFrame) -> pd.DataFrame:
    """Quantas redes param no maior valor de cada teto e quanto o custo de seleção ainda cai."""
    k = ["grupo", "objetivo", *CHAVE]
    p = df.pivot(index=k, columns="teto", values="custo_selecao")
    q = df.pivot(index=k, columns="teto", values="fracao")
    d = pd.DataFrame({"no_limite_teto_1": q[T0] == T0, "no_limite_teto_6": q[T1] == T1, "mudou_de_opcao": q[T0] != q[T1], "queda_1_a_6": 1 - p[T1] / p[T0], "queda_3_a_6": 1 - p[T1] / p[3.0]}).reset_index()
    return d.groupby(["grupo", "objetivo", "conjunto", "familia"]).agg(redes=("semente", "size"), no_limite_teto_1=("no_limite_teto_1", "sum"), mudou_de_opcao=("mudou_de_opcao", "sum"), no_limite_teto_6=("no_limite_teto_6", "sum"),
                                                                    queda_mediana_1_a_6=("queda_1_a_6", "median"), queda_mediana_3_a_6=("queda_3_a_6", "median"), queda_max_3_a_6=("queda_3_a_6", "max")).reset_index()


def tabela(dec: dict) -> pd.DataFrame:
    out = []
    for k, s in dec.items():
        g, o, m = k.split("|")
        for t, r in s["tetos"].items():
            for cj, z in (r["por_conjunto"] if g != "angular" else r).items():
                for f, y in z.items():
                    if g == "angular" and f[:2] not in ("Q1", "Q2", "Q3"):
                        continue
                    q3, mu = "delta" in y, s.get("mudanca", {}).get(cj, {}).get(f) if float(t) == T1 else None
                    ic = y["ic95_delta"] if q3 else y["ic95"]
                    out.append({"grupo": g, "objetivo": o, "metrica": m, "teto": float(t), "conjunto": cj, "comparacao": f, "erro_D": y.get("D"), "mediana_controles": y.get("mediana_nulos", y.get("mediana")),
                                "ganho_pp": y["delta"] if q3 else y["ganho"], "ic95_inf": ic[0], "ic95_sup": ic[1], "k": y.get("nulos_ate_D"), "p_holm": y.get("p_holm"), "classe": y["classe"],
                                **({"mudanca_pp": mu["mudanca"], "mudanca_inf": mu["ic95"][0], "mudanca_sup": mu["ic95"][1], "classe_mudanca": mu["classe"], "mudanca_D": mu["mudanca_D"]} if mu else {})})
    return pd.DataFrame(out)


def decidir() -> dict:
    conferir_heranca()
    ini, df = datetime.now(timezone.utc), pd.read_csv(SAIDA / "redes.csv.gz")
    rep = reproduzir(df)
    conf, dif = conferir(df, rep), rep[[c for c in rep if c.startswith("dif_")]]
    dec = analisar(df) if all(conf.values()) else None
    sat = saturacao(df)
    r = {"conferencias": conf, "reproducao": {"linhas": len(rep), "maior_diferenca_relativa": dif.max().to_dict()}, "decisoes": dec,
         "grade_suficiente": bool((sat["queda_mediana_3_a_6"] < CFG["saturacao_rel"]).all()), "metadados": rr._meta(ini) | {"config": CFG, "impressao": impressao(), "redes_sha256": X._sha(SAIDA / "redes.csv.gz")}}
    _json("decisao.json", r)
    _csv(sat, "tabela_limite.csv")
    if dec is None:
        raise RuntimeError(f"conferência falhou, sem decisão: {[k for k, v in conf.items() if not v]}")
    _csv(tabela(dec), "tabela_contrastes.csv")
    return r


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("acao", choices=["executar", "decidir"])
    ap.add_argument("--processos", type=int, default=CFG["processos"])
    a_ = ap.parse_args()
    if a_.acao == "executar":
        executar(a_.processos)
    else:
        r_ = decidir()
        print(json.dumps({"conferencias": r_["conferencias"], "reproducao": r_["reproducao"], "grade_suficiente": r_["grade_suficiente"], "mudaram": {k: v["mudaram"] for k, v in r_["decisoes"].items()}}, indent=1))
