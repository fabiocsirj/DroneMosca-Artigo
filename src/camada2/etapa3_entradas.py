"""Etapa 3: entradas do subcircuito PFN -> hΔB (config/etapa3.yaml).

- bussola_ideal: atividade imposta dos EPG (pico na direção H) e do Delta7 (perfil declarado).
- eixos_velocidade: eixo preferido de cada neurônio de velocidade (LNO1, LNO2, SpsP), herdado da
  população de PFN (tipo x lado da PB) que ele mais inerva, pela contagem de sinapses medida.
- atividade_velocidade: atividade desses neurônios para uma velocidade do corpo (desinibição).
Tudo aqui é ENGENHARIA declarada sobre pesos medidos: a fiação vem do conectoma; o que cada
neurônio de entrada "sente" é a parte assumida (sintonias de Lu et al. 2022 / Lyu et al. 2022).
"""

import copy
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse

import circuito as cc

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((RAIZ / "config" / "etapa3.yaml").read_text(encoding="utf-8"))


def carregar(arestas_csv=None, exigir_fase: bool = True, cfg: dict = CONFIG, perturbar=None) -> cc.Circuito:
    """perturbar: função opcional (circ, cfg) -> None aplicada aos pesos MEDIDOS logo após a carga, antes de
    equalização, velocidade ideal e compartimentos (teste de robustez a ruído nos pesos; padrão: nada)."""
    circ = cc.carregar(cfg["circuito"], cfg["tipos"], arestas_csv=arestas_csv,
                       camadas_entrada=cfg["camadas_entrada"], camadas_internas=cfg["camadas_internas"],
                       exigir_fase=exigir_fase, pasta_fases=cfg.get("pasta_fases"))
    if perturbar is not None:
        perturbar(circ, cfg)
    if cfg["bussola"].get("equalizar_por_neuronio"):
        circ = equalizar_bussola(circ, cfg)
    if cfg["velocidade"]["modo"] == "ideal":
        circ = velocidade_ideal(circ, cfg)
    elif cfg["velocidade"]["modo"] != "camadas":
        raise ValueError(f"velocidade.modo desconhecido: {cfg['velocidade']['modo']}")
    if cfg["bussola"]["atividade_delta7"].startswith("derivada"):
        _delta7_derivado(circ, cfg)     # uma vez: as cópias feitas por candidato herdam o resultado
    if cfg.get("dinamico", {}).get("modelo_pfn", "pontual") == "dois_compartimentos":
        import compartimentos
        circ = compartimentos.aplicar(circ, cfg["compartimentos"])
    return circ


def equalizar_bussola(circ: cc.Circuito, cfg: dict = CONFIG) -> cc.Circuito:
    """Cada PFN passa a receber de cada camada da bússola o MESMO total (média dos PFN); quais neurônios da
    camada o alimentam, e em que proporção, continua medido. Linhas de outros tipos ficam intactas."""
    pfn = circ.neuronios["tipo"].isin(cfg["velocidade"]["eixos_pfn_graus"]).to_numpy()
    c = copy.copy(circ)
    c.entradas = dict(circ.entradas)
    for nome in cfg["camadas_internas"]:
        cam = circ.entradas[nome]
        soma = np.asarray(abs(cam.base).sum(axis=1)).ravel()
        f = np.ones(circ.n)
        m = pfn & (soma > 0)
        f[m] = soma[m].mean() / soma[m]
        c.entradas[nome] = cc.CamadaEntrada(cam.neuronios, (sparse.diags(f) @ cam.base).tocsr(), cam.cinetica)
    c.origem = dict(circ.origem, bussola="entrada equalizada por neurônio PFN (fase medida preservada)")
    return c


def velocidade_ideal(circ: cc.Circuito, cfg: dict = CONFIG) -> cc.Circuito:
    """Troca as camadas de velocidade medidas (LNO1/LNO2/SpsP) por uma camada VIRTUAL "VEL": um neurônio
    inibitório por população de PFN (tipo x lado da PB), com o eixo de Lu/Lyu 2022, que inibe só a sua
    população com peso uniforme = fração MÉDIA de entrada de velocidade medida nos PFN (calculada aqui das
    camadas medidas, não escolhida). Mesmo mecanismo (desinibição) e mesma escala; sintonia e simetria
    idealizadas — ENGENHARIA declarada, igual para todos os modelos."""
    eixos = cfg["velocidade"]["eixos_pfn_graus"]
    n = circ.neuronios
    medidas = [circ.entradas[k] for k in cfg["camadas_entrada"]]
    pfn = n["tipo"].isin(eixos).to_numpy()
    fracao = sum(np.asarray(abs(c.base).sum(axis=1)).ravel() for c in medidas)
    peso = float(fracao[pfn].mean())
    pops = [(t, l) for t in eixos for l in eixos[t]]
    linhas, cols, vals = [], [], []
    for j, (t, l) in enumerate(pops):
        alvo = np.flatnonzero((n["tipo"] == t).to_numpy() & (n["side"] == l).to_numpy())
        linhas += list(alvo)
        cols += [j] * len(alvo)
        vals += [-peso] * len(alvo)
    base = sparse.csr_matrix((vals, (linhas, cols)), shape=(circ.n, len(pops)))
    neur = pd.DataFrame({"tipo": "VEL", "populacao": [f"{t}|{l}" for t, l in pops],
                         "eixo_graus": [eixos[t][l] for t, l in pops]})
    c = copy.copy(circ)
    c.entradas = {k: v for k, v in circ.entradas.items() if k not in cfg["camadas_entrada"]}
    c.entradas["VEL"] = cc.CamadaEntrada(neur, base, np.array(["rapida"] * len(pops)))
    c.origem = dict(circ.origem, velocidade=f"ideal (camada VEL virtual, peso uniforme {peso:.4f})")
    return c


def camadas_velocidade(circ: cc.Circuito, cfg: dict = CONFIG) -> list:
    return ["VEL"] if "VEL" in circ.entradas else list(cfg["camadas_entrada"])


def _von_mises(d_graus, largura_graus):
    kappa = 1.0 / np.radians(largura_graus) ** 2
    return np.exp(kappa * (np.cos(np.radians(d_graus)) - 1.0))


def _delta7_derivado(circ: cc.Circuito, cfg: dict = CONFIG) -> tuple:
    """(W, escala): W[Delta7, EPG] = pesos EPG->Delta7 MEDIDOS (arestas do conectoma, mesma normalização do
    simulador), na ordem das camadas internas do circuito; escala = máximo de W @ EPG(H) em H (passo
    bussola.passo_escala_graus), para levar a atividade a [0, taxa_max] com UM fator global (preserva as
    diferenças medidas entre neurônios). Calculado uma vez e guardado no circuito."""
    if getattr(circ, "_delta7_derivado", None) is not None:
        return circ._delta7_derivado
    epg, d7 = circ.entradas["EPG"].neuronios, circ.entradas["Delta7"].neuronios
    ar = pd.read_csv(cc.PROCESSED / cfg["circuito"] / "arestas.csv", usecols=cc.COLUNAS_ARESTAS)
    ar = ar[ar["pre_pt_root_id"].isin(epg["root_id"]) & ar["post_pt_root_id"].isin(d7["root_id"])]
    i_pre = pd.Series(np.arange(len(epg)), index=epg["root_id"])
    i_pos = pd.Series(np.arange(len(d7)), index=d7["root_id"])
    normal = (d7["sinapses_entrada_total"].to_numpy(dtype=float)
              if cc.CONFIG_SIM["normalizacao_pesos"] == "fracao_entrada_total" else np.ones(len(d7)))
    W = sparse.csr_matrix((ar["syn_count"].to_numpy(dtype=float), (i_pos[ar["post_pt_root_id"]].to_numpy(),
                           i_pre[ar["pre_pt_root_id"]].to_numpy())), shape=(len(d7), len(epg)))
    W = sparse.diags(1.0 / normal) @ W
    circ._delta7_derivado = (W.tocsr(), escala_delta7(W, epg["fase"].to_numpy(), cfg))
    return circ._delta7_derivado


def escala_delta7(W, fase_epg: np.ndarray, cfg: dict = CONFIG) -> float:
    """Máximo de W @ EPG(H) em H: o fator global que leva a atividade derivada do Delta7 a [0, taxa_max]."""
    b = cfg["bussola"]
    return max(float((W @ _von_mises(fase_epg - H, b["largura_graus"])).max())
               for H in np.arange(0.0, 360.0, b["passo_escala_graus"]))


def bussola_ideal(circ: cc.Circuito, H_graus: float, cfg: dict = CONFIG) -> dict:
    """Atividade (0..taxa_max) dos EPG e do Delta7 para a direção atual H."""
    b = cfg["bussola"]
    rmax = cc.CONFIG_SIM["taxa_max"]
    out = {}
    epg = circ.entradas["EPG"].neuronios["fase"].to_numpy()
    out["EPG"] = rmax * _von_mises(epg - H_graus, b["largura_graus"])
    d7 = circ.entradas["Delta7"].neuronios["fase"].to_numpy()
    modo = b["atividade_delta7"]
    if modo in ("derivada", "derivada_uniforme"):
        W, escala = _delta7_derivado(circ, cfg)
        perfil = rmax * (W @ (out["EPG"] / rmax)) / escala
    elif modo in ("oposta", "uniforme"):
        perfil = rmax * _von_mises(d7 - H_graus - 180.0, b["largura_graus"])
    else:
        raise ValueError(f"atividade_delta7 desconhecida: {modo}")
    out["Delta7"] = np.full(len(d7), perfil.mean()) if modo.endswith("uniforme") else perfil
    return out


def eixos_velocidade(circ: cc.Circuito, cfg: dict = CONFIG) -> dict:
    """Camada -> (eixo em graus por neurônio, população de PFN escolhida por neurônio)."""
    eixos = cfg["velocidade"]["eixos_pfn_graus"]
    neur = circ.neuronios
    normal = neur["sinapses_entrada_total"].to_numpy(dtype=float)
    grupo = (neur["tipo"] + "|" + neur["side"].astype(str)).to_numpy()   # side = lado da PB nos PFN (2.1)
    out = {}
    if "VEL" in circ.entradas:
        neur_v = circ.entradas["VEL"].neuronios
        return {"VEL": (neur_v["eixo_graus"].to_numpy(dtype=float), list(neur_v["populacao"]))}
    for nome in cfg["camadas_entrada"]:
        cont = abs(circ.entradas[nome].base.multiply(normal[:, None])).tocsc()   # contagens [pós, pré]
        ang, pop = [], []
        for j in range(cont.shape[1]):
            col = cont[:, j].toarray().ravel()
            alvos = {g: col[grupo == g].sum() for g in np.unique(grupo) if g.split("|")[0] in eixos}
            escolhido = max(alvos, key=alvos.get)
            tipo, lado = escolhido.split("|")
            ang.append(eixos[tipo][lado])
            pop.append(escolhido)
        out[nome] = (np.array(ang), pop)
    return out


def atividade_velocidade(eixos: dict, v_frente: float, v_direita: float, p: dict) -> dict:
    """Camada -> atividade de cada neurônio de velocidade: clip(base − ganho * (v · u), 0, taxa_max)."""
    rmax = cc.CONFIG_SIM["taxa_max"]
    out = {}
    for nome, (ang, _) in eixos.items():
        proj = v_frente * np.cos(np.radians(ang)) + v_direita * np.sin(np.radians(ang))
        out[nome] = np.clip(p["base_vel"] - p["ganho_vel"] * proj, 0.0, rmax)
    return out
