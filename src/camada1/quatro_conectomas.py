"""Separar FlyWire × hemibrain, ação C1 (EXPLORATÓRIO; config/separacao_flywire_hemibrain.yaml).

Contagens por neurópilo (PB, NO, FB, EB) nos pares de tipos do A3, em quatro conectomas da MESMA fonte compilada
(Lee lab): male CNS v0.9 e BANC v888 (desempate) + hemibrain v1.2.1 e FAFB/FlyWire v783 (calibração contra o A3).
  python src/camada1/quatro_conectomas.py --extrair [--conjuntos banc_888 ...] [--threads 8]   # leitura em fluxo
  python src/camada1/quatro_conectomas.py --analisar
A extração lê só 4 colunas por row group, direto do GCS na GERAÇÃO fixada, e guarda as sinapses cujo pós é de um
tipo-alvo (partes por bloco de row groups: retoma se interrompida).
"""

import argparse
import base64
import hashlib
import io
import json
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests
import yaml

RAIZ = Path(__file__).resolve().parents[2]
TODO = yaml.safe_load((RAIZ / "config" / "separacao_flywire_hemibrain.yaml").read_text(encoding="utf-8"))
CFG = TODO["C1_quatro_conectomas_pb_no"]
A3 = TODO["A3_contagens_por_neuropilo"]
PASTA_META = RAIZ / "data" / "raw_local" / "leelab_compiled"
EXTRATO = RAIZ / CFG["extrato"]
SAIDA = RAIZ / CFG["saida"]
BLOCO_RG = 50                                   # row groups por arquivo parcial
REF = "fafb_783"                                # referência FlyWire (compilada)


def _url(obj: dict) -> str:
    return (f"https://storage.googleapis.com/{CFG['fonte']['bucket']}/{quote(obj['objeto'])}"
            f"?generation={obj['geracao']}")


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


class Remoto(io.RawIOBase):
    """Arquivo remoto lido por requisições HTTP Range (com novas tentativas)."""

    def __init__(self, url: str, tamanho: int | None = None):
        self.url, self.pos, self.s = url, 0, requests.Session()
        self.tamanho = tamanho or int(self.s.head(url).headers["Content-Length"])

    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos

    def seek(self, o, w=0):
        self.pos = {0: o, 1: self.pos + o, 2: self.tamanho + o}[w]
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.tamanho - self.pos)
        if n <= 0:
            return 0
        for tentativa in range(6):
            try:
                r = self.s.get(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"}, timeout=120)
                r.raise_for_status()
                d = r.content
                break
            except requests.RequestException:
                if tentativa == 5:
                    raise
                time.sleep(2 ** tentativa)
        b[:len(d)] = d
        self.pos += len(d)
        return len(d)


def meta(nome: str) -> pd.DataFrame:
    m = CFG["fonte"]["conjuntos"][nome]["meta"]
    arq = PASTA_META / Path(m["objeto"]).name
    if not arq.exists():
        arq.write_bytes(requests.get(_url(m), timeout=600).content)
    md5 = base64.b64encode(hashlib.md5(arq.read_bytes()).digest()).decode()
    if md5 != m["md5"]:
        raise ValueError(f"{arq.name}: md5 {md5} != {m['md5']} do config")
    df = pd.read_feather(arq)
    return pd.DataFrame({"id": df[m["id"]].astype(str), "tipo": df[m["tipo"]]})


def extrair(nome: str, threads: int) -> Path:
    cj = CFG["fonte"]["conjuntos"][nome]
    col = cj["sinapses"]["colunas"]
    final = EXTRATO / f"{nome}.parquet"
    if final.exists():
        print(f"{nome}: extrato já existe ({final})")
        return final
    mt = meta(nome)
    alvo = pa.array(sorted(mt.loc[mt["tipo"].isin(CFG["tipos_pos"]), "id"]), type=pa.string())
    url = _url(cj["sinapses"])
    base = Remoto(url)
    md = pq.ParquetFile(io.BufferedReader(base, 1 << 20)).metadata
    partes = EXTRATO / "partes" / nome
    partes.mkdir(parents=True, exist_ok=True)
    blocos = [(a, min(a + BLOCO_RG, md.num_row_groups)) for a in range(0, md.num_row_groups, BLOCO_RG)]
    colunas = [col["pre"], col["pos"], col["neuropilo"], col["escore"]]

    def um_bloco(ab):
        a, b = ab
        arq = partes / f"rg_{a:05d}_{b:05d}.parquet"
        if arq.exists():
            return arq, 0
        pf = pq.ParquetFile(io.BufferedReader(Remoto(url, base.tamanho), 1 << 22), metadata=md)
        pedacos, lidas = [], 0
        for g in range(a, b):
            t = pf.read_row_group(g, columns=colunas)
            lidas += t.num_rows
            pos = t[col["pos"]].cast(pa.string())
            t = t.filter(pc.is_in(pos, value_set=alvo))
            pedacos.append(pa.table({"pre": t[col["pre"]].cast(pa.string()), "pos": t[col["pos"]].cast(pa.string()),
                                     "neuropilo": t[col["neuropilo"]].cast(pa.string()),
                                     "escore": t[col["escore"]].cast(pa.float64())}))
        tmp = arq.with_suffix(".tmp")
        pq.write_table(pa.concat_tables(pedacos), tmp)
        tmp.rename(arq)                                  # parte só "existe" quando completa
        return arq, lidas

    t0, feitos = time.time(), 0
    with ThreadPoolExecutor(max_workers=threads) as ex:
        for f in as_completed([ex.submit(um_bloco, ab) for ab in blocos]):
            f.result()
            feitos += 1
            if feitos % 5 == 0 or feitos == len(blocos):
                print(f"  {nome}: {feitos}/{len(blocos)} blocos ({(time.time() - t0) / 60:.1f} min)", flush=True)
    tab = pa.concat_tables([pq.read_table(p) for p in sorted(partes.glob("rg_*.parquet"))])
    if len(list(partes.glob("rg_*.parquet"))) != len(blocos):
        raise RuntimeError(f"{nome}: partes incompletas")
    pq.write_table(tab, final)
    info = {"conjunto": nome, "objeto": cj["sinapses"]["objeto"], "geracao": cj["sinapses"]["geracao"],
            "md5_objeto_gcs": cj["sinapses"]["md5"], "linhas_objeto": md.num_rows, "row_groups": md.num_row_groups,
            "linhas_extrato": tab.num_rows, "sha256_extrato": _sha(final), "n_pos_alvo": len(alvo),
            "extraido_em": datetime.now(timezone.utc).isoformat()}
    (EXTRATO / f"{nome}.json").write_text(json.dumps(info, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(info, indent=1))
    return final


def _canonico(s: pd.Series) -> pd.Series:
    s = s.fillna("").astype(str)
    conds = [s.str.match(rx).to_numpy(dtype=bool) for rx in CFG["neuropilos"].values()]
    return pd.Series(np.select(conds, list(CFG["neuropilos"]), default="outro"), index=s.index)


def contagens(nome: str) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """(por par × neurópilo, entrada total por tipo pós × neurópilo, diagnóstico), por neurônio pós."""
    mt = meta(nome)
    conflito = mt.groupby("id")["tipo"].nunique(dropna=False) > 1     # id repetido com tipos diferentes: sem tipo
    mt = mt.drop_duplicates("id").copy()
    mt.loc[mt["id"].isin(conflito[conflito].index), "tipo"] = None
    tipo = mt.set_index("id")["tipo"]
    n_tipo = mt["tipo"].value_counts()
    s = pd.read_parquet(EXTRATO / f"{nome}.parquet")
    s["tpre"], s["tpos"] = s["pre"].map(tipo), s["pos"].map(tipo)
    s["reg"] = _canonico(s["neuropilo"])
    linhas = []
    for pre, pos in CFG["pares"]:
        g = s[(s["tpre"] == pre) & (s["tpos"] == pos)].groupby("reg").size() / n_tipo.get(pos, np.nan)
        for reg, v in g.items():
            linhas.append({"conjunto": nome, "pre": pre, "pos": pos, "neuropilo": reg, "por_neuronio_pos": float(v)})
    tot = s.groupby(["tpos", "reg"]).size().rename("n").reset_index().rename(columns={"tpos": "pos", "reg": "neuropilo"})
    tot["por_neuronio_pos"] = tot["n"] / tot["pos"].map(n_tipo)
    tot["conjunto"] = nome
    diag = {"ids_com_tipos_conflitantes": int(conflito.sum()), "n_neuronios_por_tipo": {t: int(n_tipo.get(t, 0)) for t in sorted({x for p in CFG["pares"] for x in p})},
            "nomes_brutos_por_canonico": {r: sorted(s.loc[s["reg"] == r, "neuropilo"].dropna().unique().tolist())[:40]
                                          for r in [*CFG["neuropilos"], "outro"]},
            "escore_quantis": s["escore"].quantile([0, .05, .5, .95, 1]).round(4).to_dict(),
            "sinapses_extrato": int(len(s)), "pos_sem_tipo": int(s["tpos"].isna().sum())}
    return pd.DataFrame(linhas), tot, diag


def analisar() -> None:
    SAIDA.mkdir(parents=True, exist_ok=True)
    nomes = list(CFG["fonte"]["conjuntos"])
    pares, totais, diag = [], [], {}
    for n in nomes:
        p, t, d = contagens(n)
        pares.append(p); totais.append(t); diag[n] = d
    P = pd.concat(pares).pivot_table(index=["pre", "pos", "neuropilo"], columns="conjunto",
                                     values="por_neuronio_pos").fillna(0.0)[nomes]
    minimo = CFG["minimo_sinapses_por_neuronio"]
    P = P[(P >= minimo).any(axis=1)]
    P = P[P.index.get_level_values("neuropilo").isin(list(CFG["neuropilos"]))]
    P.reset_index().to_csv(SAIDA / "por_par_neuropilo.csv", index=False)
    T = pd.concat(totais).pivot_table(index=["pos", "neuropilo"], columns="conjunto",
                                      values="por_neuronio_pos").fillna(0.0)[nomes]
    T.reset_index().to_csv(SAIDA / "entrada_total_por_neuropilo.csv", index=False)

    def R(tab, d):
        """Mediana por neurópilo de d/REF, só onde os dois têm contagem > 0."""
        ok = (tab[d] > 0) & (tab[REF] > 0)
        x = (tab.loc[ok, d] / tab.loc[ok, REF]).groupby(level="neuropilo")
        return {r: {"mediana": float(v.median()), "n_pares": int(v.size), "min": float(v.min()), "max": float(v.max())}
                for r, v in x}

    razoes = {d: R(P, d) for d in nomes if d != REF}
    razoes_total = {d: R(T, d) for d in nomes if d != REF}
    Q = {d: {r: razoes[d][r]["mediana"] / razoes[d]["FB"]["mediana"] for r in ("PB", "NO", "EB") if r in razoes[d]}
         for d in razoes}
    a3 = json.loads((RAIZ / A3["saida"] / "resumo.json").read_text(encoding="utf-8"))["por_neuropilo"]
    tol = 0.15
    calib = {r: {"A3_hemibrain_sobre_flywire": a3[r]["mediana_razao"],
                 "C1_hemibrain121_sobre_fafb783": razoes["hemibrain_121"][r]["mediana"],
                 "dentro_15pct": bool(abs(razoes["hemibrain_121"][r]["mediana"] / a3[r]["mediana_razao"] - 1) <= tol)}
             for r in ("FB", "NO", "PB") if r in a3 and r in razoes["hemibrain_121"]}
    calibrado = all(v["dentro_15pct"] for v in calib.values())
    classes, casos = {}, {}
    for r in ("PB", "NO"):
        lhb = np.log(Q["hemibrain_121"][r])
        classes[r] = {d: ("como_hemibrain" if np.log(Q[d][r]) >= 0.5 * lhb else "como_flywire")
                      for d in ("malecns_09", "banc_888")}
        m, b = classes[r]["malecns_09"], classes[r]["banc_888"]
        casos[r] = {("como_hemibrain", "como_hemibrain"): "i", ("como_hemibrain", "como_flywire"): "ii",
                    ("como_flywire", "como_hemibrain"): "iii", ("como_flywire", "como_flywire"): "iv"}[(m, b)]
    fontes = {n: json.loads((EXTRATO / f"{n}.json").read_text(encoding="utf-8")) for n in nomes}
    out = {"gerado_em": datetime.now(timezone.utc).isoformat(), "exploratorio": True, "desenho": CFG,
           "commit_git": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=RAIZ).stdout.strip(),
           "extratos": fontes, "diagnostico": diag, "razao_sobre_fafb_pares": razoes,
           "razao_sobre_fafb_entrada_total": razoes_total, "Q_relativo_ao_FB": Q, "calibracao_A3": calib,
           "calibrado": calibrado, "classificacao": classes if calibrado else None,
           "caso_por_neuropilo": casos if calibrado else None,
           "nota": None if calibrado else "calibração falhou: leitura suspensa (regra do desenho); classes só no log"}
    (SAIDA / "resumo.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print(P.round(2).to_string())
    print(json.dumps({"calibracao_A3": calib, "Q_relativo_ao_FB": Q, "classes": classes, "casos": casos,
                      "calibrado": calibrado}, indent=1, default=float))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--extrair", action="store_true")
    ap.add_argument("--analisar", action="store_true")
    ap.add_argument("--conjuntos", nargs="*", default=list(CFG["fonte"]["conjuntos"]))
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()
    if args.extrair:
        EXTRATO.mkdir(parents=True, exist_ok=True)
        for n in args.conjuntos:
            extrair(n, args.threads)
    if args.analisar:
        analisar()


if __name__ == "__main__":
    main()
