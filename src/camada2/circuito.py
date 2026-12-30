"""Camada 2, sub-etapa 2.2: carrega um circuito exportado pela camada 1 para simulação.

Um circuito é: neurônios simulados (tipo, lado, fase anatômica), matriz base com sinal
(pós x pré) já normalizada conforme config/simulador.yaml, classe de cinética de cada pré, e as
CAMADAS DE ENTRADA (neurônios não simulados cujas saídas para o circuito têm pesos medidos; a
atividade deles é dada pelo protocolo). Serve igualmente para o conectoma e para os nulos
(mesmo formato de arestas.csv); as camadas de entrada vêm sempre do conectoma (fixas nos nulos).
"""

import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse

RAIZ = Path(__file__).resolve().parents[2]
PROCESSED = RAIZ / "data" / "processed"
CONFIG_EXTRACAO = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))
CONFIG_SIM = yaml.safe_load((RAIZ / "config" / "simulador.yaml").read_text(encoding="utf-8"))
VERSAO = CONFIG_EXTRACAO["versao_flywire"]
COLUNAS_ARESTAS = ["pre_pt_root_id", "post_pt_root_id", "syn_count", "nt_pre", "cinetica"]


def sha256(caminho: Path) -> str:
    return hashlib.sha256(caminho.read_bytes()).hexdigest()


@dataclass
class CamadaEntrada:
    neuronios: pd.DataFrame
    base: sparse.csr_matrix      # [pós no circuito, neurônio da camada]
    cinetica: np.ndarray


@dataclass
class Circuito:
    neuronios: pd.DataFrame          # uma linha por neurônio simulado, na ordem dos índices
    base: sparse.csr_matrix          # [pós, pré] = sinal(pré) * sinapses / normalização(pós)
    cinetica: np.ndarray             # classe ("rapida"/"lenta") de cada neurônio PRÉ
    entradas: dict = field(default_factory=dict)   # nome -> CamadaEntrada
    origem: dict = field(default_factory=dict)

    @property
    def n(self) -> int:
        return len(self.neuronios)

    def indices(self, padrao_tipo: str) -> np.ndarray:
        return np.flatnonzero(self.neuronios["tipo"].str.match(padrao_tipo).to_numpy())


def sinais_da_variante(variante: str) -> dict:
    base = dict(CONFIG_EXTRACAO["sinal_neurotransmissor"])
    if variante != "padrao":
        base.update(CONFIG_EXTRACAO["variantes_sinal"][variante])
    return base


def _matriz(ar: pd.DataFrame, idx_pre: pd.Series, idx_pos: pd.Series, sinais: dict, normal: np.ndarray):
    desconhecidos = set(ar["nt_pre"]) - set(sinais)
    if desconhecidos:
        raise ValueError(f"neurotransmissores sem sinal: {sorted(desconhecidos)}")
    pre = idx_pre[ar["pre_pt_root_id"]].to_numpy()
    pos = idx_pos[ar["post_pt_root_id"]].to_numpy()
    valores = ar["nt_pre"].map(sinais).to_numpy() * ar["syn_count"].to_numpy() / normal[pos]
    return sparse.csr_matrix((valores, (pos, pre)), shape=(len(idx_pos), len(idx_pre)))


def _cinetica(ar: pd.DataFrame, ids: pd.Series) -> np.ndarray:
    """Cinética por neurônio pré (Dale: igual em todas as saídas). Sem saídas: rápida."""
    cin = pd.Series("rapida", index=ids.to_numpy())
    cin.update(ar.groupby("pre_pt_root_id")["cinetica"].first())
    return cin.to_numpy()


def carregar(circuito: str, padrao_tipos: str, variante: str | None = None, arestas_csv: Path | None = None,
             camadas_entrada: list | None = None, camadas_internas: dict | None = None,
             exigir_fase: bool = True, pasta_fases: str | None = None) -> Circuito:
    """circuito: pasta em data/processed (ex.: "cx_v783_lim5"); arestas_csv: outro arquivo de
    arestas com o mesmo formato (ex.: um nulo) — neurônios e camadas de entrada vêm da pasta.
    camadas_entrada: camadas exportadas pela camada 1 (tipos FORA da seleção, ex.: ER, LNO1).
    camadas_internas: nome -> padrão de tipos DA seleção cuja atividade é dada pelo protocolo em
    vez de simulada (ex.: EPG como "bússola ideal" na etapa 3); arestas SEMPRE do conectoma."""
    variante = variante or CONFIG_SIM["variante_sinal"]
    pasta = PROCESSED / circuito
    arq_arestas = Path(arestas_csv) if arestas_csv else pasta / "arestas.csv"
    neur = pd.read_csv(pasta / "neuronios.csv")
    neur = neur[neur["tipo"].str.match(padrao_tipos)].reset_index(drop=True)

    dir_fases = PROCESSED / (pasta_fases or f"fases_v{VERSAO}")      # ex.: fases_hemibrain (replicação)
    arq_fases = dir_fases / "fases.csv"
    fases = pd.read_csv(arq_fases)[["root_id", "fase", "metodo_fase", "lado_pb"]]
    # Neurônios sem fase pela PB/EB (ex.: hΔB) recebem a fase pelo AXÔNIO no FB (fase_fb.py), se houver.
    arq_fb = dir_fases / "fases_fb.csv"
    if arq_fb.exists():
        fb = pd.read_csv(arq_fb)[["root_id", "fase_fb_pre"]]
        fb = fb[~fb["root_id"].isin(fases["root_id"])].rename(columns={"fase_fb_pre": "fase"})
        fb["metodo_fase"] = "fb_axonio"
        fases = pd.concat([fases, fb], ignore_index=True)
    neur = neur.merge(fases, on="root_id", how="left")
    if exigir_fase and neur["fase"].isna().any():
        faltam = neur.loc[neur["fase"].isna(), "tipo"].value_counts().to_dict()
        raise ValueError(f"neurônios sem fase anatômica (rode fase_anatomica.py): {faltam}")

    modo = CONFIG_SIM["normalizacao_pesos"]
    if modo == "fracao_entrada_total":
        normal = neur["sinapses_entrada_total"].to_numpy(dtype=float)
        if (normal <= 0).any():
            raise ValueError("neurônios sem sinapses de entrada (rode extrair_complexo_central.py)")
    elif modo == "contagem":
        normal = np.ones(len(neur))
    else:
        raise ValueError(f"normalizacao_pesos desconhecida: {modo}")

    idx = pd.Series(np.arange(len(neur)), index=neur["root_id"])
    ar = pd.read_csv(arq_arestas, usecols=COLUNAS_ARESTAS)
    ar = ar[ar["pre_pt_root_id"].isin(idx.index) & ar["post_pt_root_id"].isin(idx.index)]  # subgrafo induzido
    sinais = sinais_da_variante(variante)
    W = _matriz(ar, idx, idx, sinais, normal)

    sha = {"neuronios.csv": sha256(pasta / "neuronios.csv"), "arestas": sha256(arq_arestas), "fases.csv": sha256(arq_fases)}
    entradas, resumo_entradas = {}, {}
    for nome in camadas_entrada or []:
        pc = pasta / "entradas" / nome
        nc = pd.read_csv(pc / "neuronios.csv")
        ac = pd.read_csv(pc / "arestas.csv", usecols=COLUNAS_ARESTAS)
        ac = ac[ac["post_pt_root_id"].isin(idx.index)]
        nc = nc[nc["root_id"].isin(set(ac["pre_pt_root_id"]))].reset_index(drop=True)
        idx_c = pd.Series(np.arange(len(nc)), index=nc["root_id"])
        entradas[nome] = CamadaEntrada(nc, _matriz(ac, idx_c, idx, sinais, normal), _cinetica(ac, nc["root_id"]))
        resumo_entradas[nome] = {"n_neuronios": int(len(nc)), "n_arestas": int(len(ac)), "n_sinapses": int(ac["syn_count"].sum())}
        sha[f"entradas/{nome}/arestas.csv"] = sha256(pc / "arestas.csv")

    if camadas_internas:
        todos = pd.read_csv(pasta / "neuronios.csv")
        ar_con = pd.read_csv(pasta / "arestas.csv", usecols=COLUNAS_ARESTAS)
        for nome, padrao in camadas_internas.items():
            nc = todos[todos["tipo"].str.match(padrao) & ~todos["root_id"].isin(idx.index)]
            nc = nc.merge(fases, on="root_id", how="left").reset_index(drop=True)
            ac = ar_con[ar_con["pre_pt_root_id"].isin(set(nc["root_id"])) & ar_con["post_pt_root_id"].isin(idx.index)]
            nc = nc[nc["root_id"].isin(set(ac["pre_pt_root_id"]))].reset_index(drop=True)
            idx_c = pd.Series(np.arange(len(nc)), index=nc["root_id"])
            entradas[nome] = CamadaEntrada(nc, _matriz(ac, idx_c, idx, sinais, normal), _cinetica(ac, nc["root_id"]))
            resumo_entradas[nome] = {"n_neuronios": int(len(nc)), "n_arestas": int(len(ac)),
                                     "n_sinapses": int(ac["syn_count"].sum()), "interna": True}
        sha["arestas.csv (camadas internas)"] = sha256(pasta / "arestas.csv")

    origem = {"circuito": circuito, "arestas": str(arq_arestas.relative_to(RAIZ)), "variante_sinal": variante,
              "normalizacao_pesos": modo, "padrao_tipos": padrao_tipos, "n_neuronios": int(len(neur)),
              "n_arestas": int(len(ar)), "n_sinapses": int(ar["syn_count"].sum()), "camadas_entrada": resumo_entradas,
              "sha256": sha}
    return Circuito(neur, W, _cinetica(ar, neur["root_id"]), entradas, origem)
