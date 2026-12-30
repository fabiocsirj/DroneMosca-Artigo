"""Camada 1, passo 3: gera as fiações nulas da H1a a partir do circuito extraído.

Para cada limiar de config/extracao.yaml, cada modelo e cada semente de config/nulos.yaml:
  data/processed/cx_v783_lim{N}/nulos/{modelo}/semente_{S}/arestas.csv
  data/processed/cx_v783_lim{N}/nulos/{modelo}/semente_{S}/metadados.json
e, para cada subcircuito de config/nulos.yaml -> subcircuitos (só as arestas do subgrafo induzido):
  data/processed/cx_v783_lim{N}/nulos_{subcircuito}/{modelo}/semente_{S}/...

Todos os nulos mantêm os mesmos neurônios, o mesmo número de arestas e o sinal de cada
neurônio (o sinal é do neurônio PRÉ-sináptico, lei de Dale), e não criam autoconexões nem
arestas duplicadas:
  pesos_embaralhados -> mesma topologia; as contagens de sinapses são permutadas entre arestas.
  religado_graus     -> trocas duplas (a→b, c→d  =>  a→d, c→b). Cada neurônio mantém quantas
                        entradas e saídas tem; cada aresta leva sua contagem junto com o
                        neurônio pré, então a força total de saída de cada neurônio também se mantém.
  religado_graus_ei  -> idem, mas só troca arestas cujo neurônio pré tem o mesmo neurotransmissor:
                        cada neurônio mantém quantas entradas recebe de cada neurotransmissor e,
                        portanto, quantas entradas excitatórias, inibitórias e de sinal 0 recebe
                        em QUALQUER variante de sinal (config/extracao.yaml -> variantes_sinal).
As propriedades preservadas são conferidas por asserção antes de gravar.

Uso (na raiz do projeto):  python src/camada1/modelos_nulos.py
"""

import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[2]
PROCESSED = RAIZ / "data" / "processed"
CONFIG_EXTRACAO = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))
CONFIG = yaml.safe_load((RAIZ / "config" / "nulos.yaml").read_text(encoding="utf-8"))

COLUNAS = ["pre_pt_root_id", "post_pt_root_id", "syn_count", "nt_pre", "sinal", "peso", "cinetica"]


def sha256(caminho: Path) -> str:
    h = hashlib.sha256()
    with caminho.open("rb") as f:
        for bloco in iter(lambda: f.read(1 << 20), b""):
            h.update(bloco)
    return h.hexdigest()


def embaralhar_pesos(arestas: pd.DataFrame, rng: np.random.Generator) -> tuple[pd.DataFrame, dict]:
    nulo = arestas.copy()
    nulo["syn_count"] = rng.permutation(nulo["syn_count"].to_numpy())
    return nulo, {}


def religar(arestas: pd.DataFrame, grupo: np.ndarray, rng: np.random.Generator) -> tuple[pd.DataFrame, dict]:
    """Trocas duplas de arestas, sempre entre duas arestas do mesmo grupo."""
    pre = arestas["pre_pt_root_id"].tolist()
    pos = arestas["post_pt_root_id"].tolist()
    n = len(pre)
    existentes = set(zip(pre, pos))
    tentativas = CONFIG["trocas_por_aresta"] * n

    # Sorteio vetorizado dos pares: i uniforme entre todas as arestas, j uniforme no grupo de i.
    # Assim cada grupo é escolhido na proporção do seu tamanho.
    ordem = np.argsort(grupo, kind="stable")
    rotulos, inicio, tamanho = np.unique(grupo[ordem], return_index=True, return_counts=True)
    gi = np.searchsorted(rotulos, grupo)
    I = rng.integers(n, size=tentativas)
    J = ordem[inicio[gi[I]] + (rng.random(tentativas) * tamanho[gi[I]]).astype(np.int64)]

    aceitas = 0
    for i, j in zip(I.tolist(), J.tolist()):
        a, b, c, d = pre[i], pos[i], pre[j], pos[j]
        if i == j or a == d or c == b or (a, d) in existentes or (c, b) in existentes:
            continue
        existentes.difference_update({(a, b), (c, d)})
        existentes.update({(a, d), (c, b)})
        pos[i], pos[j] = d, b
        aceitas += 1

    nulo = arestas.copy()
    nulo["post_pt_root_id"] = pos
    originais = set(zip(arestas["pre_pt_root_id"], arestas["post_pt_root_id"]))
    info = {
        "tentativas": tentativas,
        "trocas_aceitas": aceitas,
        "taxa_aceitacao": aceitas / tentativas,
        "fracao_arestas_originais_mantidas": len(originais & existentes) / n,
        "autoconexoes_origem": int((arestas["pre_pt_root_id"] == arestas["post_pt_root_id"]).sum()),
        "autoconexoes_nulo": int((nulo["pre_pt_root_id"] == nulo["post_pt_root_id"]).sum()),
    }
    return nulo, info


def religado_graus(arestas, rng):
    return religar(arestas, np.zeros(len(arestas), dtype=np.int64), rng)


def religado_graus_ei(arestas, rng):
    # Agrupa por neurotransmissor, não pelo sinal padrão: com glutamato excitatório (variante),
    # trocas GABA<->glutamato quebrariam o balanço E/I.
    _, grupo = np.unique(arestas["nt_pre"].astype(str).to_numpy(), return_inverse=True)
    return religar(arestas, grupo, rng)


MODELOS = {
    "pesos_embaralhados": embaralhar_pesos,
    "religado_graus": religado_graus,
    "religado_graus_ei": religado_graus_ei,
}


def conferir(origem: pd.DataFrame, nulo: pd.DataFrame, modelo: str) -> None:
    """Falha se o nulo não preserva o que promete."""
    pares = list(zip(nulo["pre_pt_root_id"], nulo["post_pt_root_id"]))
    assert len(set(pares)) == len(pares), "aresta duplicada"
    assert len(nulo) == len(origem)
    assert Counter(nulo["pre_pt_root_id"]) == Counter(origem["pre_pt_root_id"]), "grau de saída mudou"
    assert Counter(nulo["post_pt_root_id"]) == Counter(origem["post_pt_root_id"]), "grau de entrada mudou"
    assert sorted(nulo["syn_count"]) == sorted(origem["syn_count"]), "contagens mudaram"
    # Sinal é do neurônio pré: cada neurônio mantém quantas saídas de cada sinal emite.
    assert Counter(zip(nulo["pre_pt_root_id"], nulo["sinal"])) == Counter(zip(origem["pre_pt_root_id"], origem["sinal"]))
    assert Counter(zip(nulo["pre_pt_root_id"], nulo["cinetica"])) == Counter(zip(origem["pre_pt_root_id"], origem["cinetica"])), "cinética mudou"
    if modelo == "pesos_embaralhados":
        assert pares == list(zip(origem["pre_pt_root_id"], origem["post_pt_root_id"])), "topologia mudou"
    if modelo == "religado_graus_ei":
        entradas_nt = lambda df: Counter(zip(df["post_pt_root_id"], df["nt_pre"]))
        assert entradas_nt(nulo) == entradas_nt(origem), "entradas por neurotransmissor mudaram"
    if modelo == "religado_graus":
        # Força de saída se mantém porque a contagem viaja com o neurônio pré.
        forca = lambda df: df.groupby("pre_pt_root_id")["syn_count"].sum().sort_index()
        assert forca(nulo).equals(forca(origem)), "força de saída mudou"


def gerar(limiar: int, subcircuito: str | None = None, circuito: str | None = None) -> None:
    """circuito: pasta em data/processed (padrão: cx_v<versão FlyWire>_lim<limiar>; ex.: cx_hemibrain_lim5)."""
    origem_dir = PROCESSED / (circuito or f"cx_v{CONFIG_EXTRACAO['versao_flywire']}_lim{limiar}")
    arestas_path = origem_dir / "arestas.csv"
    arestas = pd.read_csv(arestas_path)[COLUNAS]
    meta_origem = json.loads((origem_dir / "metadados.json").read_text(encoding="utf-8"))
    entradas = {
        "arestas.csv": sha256(arestas_path),
        "neuronios.csv": sha256(origem_dir / "neuronios.csv"),
        "origem_gerada_em": meta_origem["gerado_em"],
    }
    pasta_nulos = "nulos"
    if subcircuito:
        padrao = CONFIG["subcircuitos"][subcircuito]
        neur = pd.read_csv(origem_dir / "neuronios.csv")
        ids = set(neur.loc[neur["tipo"].str.match(padrao), "root_id"])
        arestas = arestas[arestas["pre_pt_root_id"].isin(ids) & arestas["post_pt_root_id"].isin(ids)].reset_index(drop=True)
        entradas["subcircuito"] = {"nome": subcircuito, "padrao_tipos": padrao, "n_neuronios": len(ids)}
        pasta_nulos = f"nulos_{subcircuito}"
    print(f"Limiar {limiar}{' [' + subcircuito + ']' if subcircuito else ''}: {len(arestas)} arestas de {origem_dir.name}")

    for modelo in CONFIG["modelos"]:
        for semente in CONFIG["sementes"]:
            rng = np.random.default_rng(semente)
            nulo, info = MODELOS[modelo](arestas, rng)
            nulo["peso"] = nulo["sinal"] * nulo["syn_count"]
            conferir(arestas, nulo, modelo)

            destino = origem_dir / pasta_nulos / modelo / f"semente_{semente}"
            destino.mkdir(parents=True, exist_ok=True)
            nulo.to_csv(destino / "arestas.csv", index=False)
            meta = {
                "gerado_em": datetime.now(timezone.utc).isoformat(),
                "modelo": modelo,
                "semente": semente,
                "gerador": "numpy.random.default_rng",
                "numpy": np.__version__,
                "limiar_sinapses": limiar,
                "n_arestas": len(nulo),
                **info,
                "config": CONFIG,
                "entradas": entradas,
            }
            (destino / "metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
            if info:
                print(f"  {modelo} s{semente}: aceitação {info['taxa_aceitacao']:.2f}, "
                      f"arestas originais mantidas {info['fracao_arestas_originais_mantidas']:.3f}")
        print(f"  {modelo}: {len(CONFIG['sementes'])} sementes -> {origem_dir.name}/{pasta_nulos}/{modelo}/")


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser(description="modelos nulos")
    ap.add_argument("--circuito", help="pasta em data/processed (ex.: cx_hemibrain_lim5); padrão: circuitos do FlyWire")
    ap.add_argument("--limiar", type=int, help="limiar do circuito indicado (só registro)")
    ap.add_argument("--subcircuito", help="só este subcircuito (ex.: deslocamento)")
    args = ap.parse_args()
    if args.circuito:
        gerar(args.limiar or 0, args.subcircuito, args.circuito)
        return
    for limiar in CONFIG_EXTRACAO["limiares_sinapses"]:
        gerar(limiar)
        for nome in CONFIG.get("subcircuitos") or {}:
            gerar(limiar, nome)


if __name__ == "__main__":
    main()
