"""Modelo de PFN com DOIS COMPARTIMENTOS (etapa 3, rodada 3; config/etapa3.yaml -> compartimentos).

Regra (aprovada 2026-10-14): cada sinapse vai ao compartimento pelo NEURÓPILO onde está na tabela de sinapses do
FlyWire — nódulos (NO) -> GANHO; ponte (PB), FB e demais -> DIREÇÃO. Como os nulos não têm local por sinapse, o peso
de cada aresta é REPARTIDO na proporção medida para o seu PAR DE TIPOS (pré -> pós), igual para conectoma e nulos.
Só os tipos em `tipos_dois_compartimentos` (PFNd, PFNv) têm dois compartimentos; o hΔB segue pontual.
As frações são calculadas uma vez e gravadas com o checksum da tabela de sinapses.

Dinâmica (modelo_taxa.simular_lote com circ.compartimentos):
    I_dir = g_exc·W_dir·s + camadas de direção + tônica ;  I_gan = g_no·(W_gan·s + camadas de ganho)
    G = max(0, 1 + I_gan) ;  dr/dt = −α r + [I_dir]₊·G   (só nos PFN; demais neurônios como antes)
"""

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

import circuito as cc

ARQ_SINAPSES = cc.PROCESSED / f"sinapses_v{cc.VERSAO}" / "sinapses_deslocamento.parquet"
ARQ_FRACOES = cc.PROCESSED / f"sinapses_v{cc.VERSAO}" / "compartimentos_pfn.json"


def _sha256(caminho: Path) -> str:
    h = hashlib.sha256()
    with open(caminho, "rb") as f:
        for bloco in iter(lambda: f.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def fracoes_ganho(cfg_comp: dict) -> dict:
    """{'pre|pos': fração das sinapses no compartimento de GANHO} para pós em tipos_dois_compartimentos e pré entre
    os tipos do subcircuito. Lê do cache se o checksum da tabela de sinapses e a configuração baterem."""
    if cfg_comp.get("arquivo_fracoes"):            # outro conjunto (ex.: hemibrain, frações por ROI já extraídas)
        return json.loads((cc.PROCESSED / cfg_comp["arquivo_fracoes"]).read_text(encoding="utf-8"))["fracao_ganho"]
    sha = _sha256(ARQ_SINAPSES)
    if ARQ_FRACOES.exists():
        cache = json.loads(ARQ_FRACOES.read_text(encoding="utf-8"))
        if cache["sha256_sinapses"] == sha and cache["config"] == cfg_comp:
            return cache["fracao_ganho"]
    s = pd.read_parquet(ARQ_SINAPSES, columns=["pre_pt_root_id", "post_pt_root_id", "neuropil"])
    neur = pd.read_csv(cc.PROCESSED / f"cx_v{cc.VERSAO}_lim1" / "neuronios.csv")[["root_id", "tipo"]]
    tipo = dict(zip(neur["root_id"], neur["tipo"]))
    s["pre"], s["pos"] = s["pre_pt_root_id"].map(tipo), s["post_pt_root_id"].map(tipo)
    s = s[s["pos"].isin(cfg_comp["tipos_dois_compartimentos"]) & s["pre"].isin(cfg_comp["tipos_pre"])]
    s["ganho"] = s["neuropil"].str.match(cfg_comp["neuropilo_ganho"])
    tab = s.groupby(["pre", "pos"])["ganho"].agg(["mean", "size"])
    fr = {f"{a}|{b}": float(v) for (a, b), v in tab["mean"].items()}
    n = {f"{a}|{b}": int(v) for (a, b), v in tab["size"].items()}
    ARQ_FRACOES.write_text(json.dumps({"sha256_sinapses": sha, "config": cfg_comp, "fracao_ganho": fr, "n_sinapses": n},
                                      indent=2, ensure_ascii=False), encoding="utf-8")
    return fr


def aplicar(circ: cc.Circuito, cfg_comp: dict) -> cc.Circuito:
    """Cópia do circuito com base = parte de DIREÇÃO e circ.compartimentos = {base_ganho, indices, camadas_ganho}."""
    fr = fracoes_ganho(cfg_comp)
    tipos = circ.neuronios["tipo"].to_numpy()
    B = circ.base.tocoo()
    pos2c = np.isin(tipos[B.row], cfg_comp["tipos_dois_compartimentos"])
    chaves = np.char.add(np.char.add(tipos[B.col].astype(str), "|"), tipos[B.row].astype(str))
    faltam = sorted(set(chaves[pos2c]) - set(fr))
    if faltam:
        raise ValueError(f"pares de tipos sem fração medida: {faltam}")
    f = np.where(pos2c, [fr.get(k, 0.0) for k in chaves], 0.0)
    c = copy.copy(circ)
    c.base = sparse.csr_matrix((B.data * (1 - f), (B.row, B.col)), shape=B.shape)
    c.compartimentos = {"base_ganho": sparse.csr_matrix((B.data * f, (B.row, B.col)), shape=B.shape),
                        "indices": np.flatnonzero(np.isin(tipos, cfg_comp["tipos_dois_compartimentos"])),
                        "camadas_ganho": list(cfg_comp["camadas_ganho"])}
    c.origem = dict(circ.origem, compartimentos=f"dois compartimentos ({', '.join(cfg_comp['tipos_dois_compartimentos'])})")
    return c


def zerar_linhas(circ: cc.Circuito, idx: np.ndarray) -> None:
    """Zera, no lugar, as entradas internas (direção e ganho) das linhas idx (ex.: controle sem recorrência nos PFN)."""
    m = np.ones(circ.n)
    m[idx] = 0.0
    circ.base = (sparse.diags(m) @ circ.base).tocsr()
    if getattr(circ, "compartimentos", None) is not None:
        comp = dict(circ.compartimentos)
        comp["base_ganho"] = (sparse.diags(m) @ comp["base_ganho"]).tocsr()
        circ.compartimentos = comp
