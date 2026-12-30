"""Baixa a morfologia 3D dos PFNd, PFNv e hΔB do Hemibrain v1.2 usados no artigo 1 (só para ilustração).

Lê em fluxo os pacotes públicos da Janelia e guarda apenas o necessário em data/raw_local/hemibrain_v1.2/morfologia/
(fora do git): um .swc por neurônio do circuito cx_hemibrain_lim5 e as malhas dos neurópilos PB e FB.
O manifesto.json registra as URLs, a data e o SHA-256 de cada arquivo guardado.

  python scripts/baixar_morfologia_hemibrain.py
"""
import hashlib
import json
import re
import ssl
import tarfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import certifi
import pandas as pd

RAIZ = Path(__file__).resolve().parents[1]
DESTINO = RAIZ / "data/raw_local/hemibrain_v1.2/morfologia"
BASE = "https://storage.googleapis.com/hemibrain/v1.2/"
ESQUELETOS, MALHAS = BASE + "hemibrain-v1.2-skeletons.tar.gz", BASE + "roi-meshes.tar.gz"
TIPOS, ROIS = ["PFNd", "PFNv", "hDeltaB"], ["PB", "FB"]


def extrair(url: str, faltam: set, chave) -> list:
    """Percorre o pacote remoto e guarda os membros cuja chave está em `faltam`; para quando não falta nada."""
    achados = []
    with urllib.request.urlopen(url, context=ssl.create_default_context(cafile=certifi.where())) as r, tarfile.open(fileobj=r, mode="r|gz") as t:
        for m in t:
            k = chave(Path(m.name).name) if m.isfile() else None
            if k in faltam:
                nome = Path(m.name).name                                   # só o nome: nunca o caminho do pacote
                (DESTINO / nome).write_bytes(t.extractfile(m).read())
                achados.append(nome)
                faltam.discard(k)
                if not faltam:
                    break
    return achados


def main() -> None:
    DESTINO.mkdir(parents=True, exist_ok=True)
    n = pd.read_csv(RAIZ / "data/processed/cx_hemibrain_lim5/neuronios.csv")
    ids = {str(x) for x in n.loc[n["tipo"].isin(TIPOS), "root_id"]}
    rois, corpos = set(ROIS), set(ids)
    arqs = extrair(MALHAS, rois, lambda s: re.sub(r"\.(obj|drc|ngmesh)$", "", s))
    print("malhas:", arqs, "faltam:", rois, flush=True)
    esq = extrair(ESQUELETOS, corpos, lambda s: s.removesuffix(".swc"))
    print("esqueletos:", len(esq), "de", len(ids), "faltam:", corpos, flush=True)
    (DESTINO / "manifesto.json").write_text(json.dumps(
        {"gerado_em": datetime.now(timezone.utc).isoformat(), "fontes": [ESQUELETOS, MALHAS], "licenca": "CC BY 4.0",
         "faltam": sorted(rois | corpos),
         "sha256": {a: hashlib.sha256((DESTINO / a).read_bytes()).hexdigest() for a in sorted(arqs + esq)}}, indent=2),
        encoding="utf-8")


if __name__ == "__main__":
    main()
