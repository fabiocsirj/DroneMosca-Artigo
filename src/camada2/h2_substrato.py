"""H2 — tolerância do SUBSTRATO na soma vetorial PFN -> hΔB (config/h2.yaml; docs/redirecionamento_h2_h3.md).

Níveis (mesmo simulador e mesma interface idealizada do T2):
  D  conectoma neurônio a neurônio (rodada 3 / T2; parâmetros JÁ congelados no T2)
  B  mesmos neurônios e fases, pesos ideais = controle positivo do T2 (parâmetros JÁ congelados no T2)
  A  fasores ideais em 8 colunas exatas (4 populações x 8 + 8 hΔB); calibrado aqui com o MESMO procedimento do T2

Degradações internas ao módulo, com sensores limpos e SEM recalibrar: S7a ablação (ao acaso e por coluna), S7b ruído fixo
nos pesos, S7c ruído na saída, S7d quantização e S8 perda de população. O integrador é ENGENHARIA declarada (soma ideal do
vetor decodificado) e a bússola é a ideal: nenhum dos dois é conectoma.

Modos:
  --portao    só CONTROLES (B e A): calibra A, regressão do T2, trajetórias, injetores, dt/2. Não toca em D.
  --rodar     (só com config/h2.yaml congelado) D, B e A nos 3 conjuntos; retoma o que já foi gravado
  --analisar  decisão pré-registrada a partir das saídas de --rodar
Saídas em resultados/h2/.
"""

import argparse
import copy
import hashlib
import json
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse

import circuito as cc
import etapa3_dinamico as d
import etapa3_deslocamento as e3d
import etapa3_entradas as e3
import protocolos as pr
from etapa2_bussola import commit_git
from modelo_taxa import CONFIG as CONFIG_SIM, simular_lote

RAIZ = Path(__file__).resolve().parents[2]
ARQ_CFG = RAIZ / "config" / "h2.yaml"
CFG = yaml.safe_load(ARQ_CFG.read_text(encoding="utf-8"))
SAIDA = RAIZ / CFG["execucao"]["saida"]
NIVEIS = ("D", "B", "A")
POPULACOES = [("PFNd", "right"), ("PFNd", "left"), ("PFNv", "right"), ("PFNv", "left")]


# ---------------------------------------------------------------------------------------------- configuração e níveis
def config_conjunto(nome: str) -> dict:
    """Configuração do T2 no conjunto `nome`: rodada 3 + elegibilidade pela validade MÉDIA (hemibrain.yaml, malecns.yaml;
    no FlyWire, a mesma regra da análise A1). Mesma montagem de hemibrain_replicacao.config_etapa3."""
    cfg = copy.deepcopy(e3.CONFIG)
    if nome != "flywire":
        e = yaml.safe_load((RAIZ / "config" / f"{nome}.yaml").read_text(encoding="utf-8"))["extracao"]
        meta = json.loads((cc.PROCESSED / e["pasta_fases"] / "fases_fb_metadados.json").read_text(encoding="utf-8"))
        cfg["circuito"] = e["circuito_saida"]
        cfg["pasta_fases"] = e["pasta_fases"]
        cfg["sigma_lateral"] = int(meta["sinal_lateral_pb_direita"])
        cfg["compartimentos"] = dict(cfg["compartimentos"], arquivo_fracoes=f"{e['circuito_saida']}/compartimentos_pfn.json")
    s = cfg["dinamico"]["selecao"]
    cfg["dinamico"]["selecao"] = dict(s, estatistica="media", validade_min=0.9)
    return cfg


def arquivo_t2(conjunto: str, nivel: str) -> Path:
    pasta = {"hemibrain": "resultados/hemibrain/t2/comparacao", "malecns": "resultados/malecns/t2/comparacao",
             "flywire": "resultados/separacao_flywire_hemibrain/A1_flywire_validade_media/comparacao"}[conjunto]
    return RAIZ / pasta / {"D": "conectoma", "B": "controle_fasores_ideais"}[nivel] / "avaliacao_final.json"


def parametros_t2(conjunto: str, nivel: str, cfg: dict) -> dict:
    a = json.loads(arquivo_t2(conjunto, nivel).read_text(encoding="utf-8"))
    return {**cfg["dinamico"].get("parametros_fixos", {}), **a["parametros"]}


def nivel_A(circ_b: cc.Circuito, cfg: dict, n_colunas: int = 8) -> cc.Circuito:
    """Fasores ideais em colunas exatas: 4 populações x n_colunas PFN + n_colunas hΔB, com os MESMOS 4 eixos, a mesma regra
    de fasores (etapa3_deslocamento.fasores_ideais) e a mesma escala de entrada do nível B do conjunto. Só muda o número
    de neurônios por coluna e a geometria (colunas exatas no lugar das fases medidas)."""
    fases = np.arange(n_colunas) * 360.0 / n_colunas
    linhas = [{"tipo": t, "side": s, "fase": f} for t, s in POPULACOES for f in fases]
    linhas += [{"tipo": "hDeltaB", "side": "right", "fase": f} for f in fases]
    neur = pd.DataFrame(linhas)
    neur["root_id"] = np.arange(len(neur))
    neur["sinapses_entrada_total"] = 1.0
    n = len(neur)
    i_p, i_h = np.flatnonzero(neur["tipo"] != "hDeltaB"), np.flatnonzero(neur["tipo"] == "hDeltaB")
    i_h_b, pfn_b = circ_b.indices(cfg["leitura"]), np.flatnonzero(circ_b.neuronios["tipo"].isin(["PFNd", "PFNv"]).to_numpy())
    total_hdb = float(np.asarray(abs(circ_b.base[i_h_b][:, pfn_b]).sum(axis=1)).mean())     # só o bloco PFN -> hΔB
    filas, colunas = np.meshgrid(i_h, i_p, indexing="ij")
    base = sparse.csr_matrix((np.full(filas.size, total_hdb / len(i_p)), (filas.ravel(), colunas.ravel())), shape=(n, n))
    # bússola: EPG e Δ7 por coluna, cada PFN na sua coluna, com o total médio por PFN do nível B

    def camada(nome, sinal):
        total = float(np.asarray(abs(circ_b.entradas[nome].base[pfn_b]).sum(axis=1)).mean())
        col = np.round(neur["fase"].to_numpy()[i_p] / (360.0 / n_colunas)).astype(int)
        b = sparse.csr_matrix((np.full(len(i_p), sinal * total), (i_p, col)), shape=(n, n_colunas))
        return cc.CamadaEntrada(pd.DataFrame({"tipo": nome, "fase": fases, "root_id": np.arange(n_colunas)}), b,
                                np.array(["rapida"] * n_colunas))
    peso_vel = float(np.abs(circ_b.entradas["VEL"].base.data).mean())
    eixos = cfg["velocidade"]["eixos_pfn_graus"]
    pops = [(t, l) for t in eixos for l in eixos[t]]
    filas_v, cols_v, vals_v = [], [], []
    for j, (t, l) in enumerate(pops):
        alvo = np.flatnonzero((neur["tipo"] == t).to_numpy() & (neur["side"] == l).to_numpy())
        filas_v += list(alvo)
        cols_v += [j] * len(alvo)
        vals_v += [-peso_vel] * len(alvo)
    neur_v = pd.DataFrame({"tipo": "VEL", "populacao": [f"{t}|{l}" for t, l in pops],
                           "eixo_graus": [eixos[t][l] for t, l in pops]})
    ent = {"EPG": camada("EPG", 1.0), "Delta7": camada("Delta7", -1.0),
           "VEL": cc.CamadaEntrada(neur_v, sparse.csr_matrix((vals_v, (filas_v, cols_v)), shape=(n, len(pops))),
                                   np.array(["rapida"] * len(pops)))}
    c = cc.Circuito(neur, base, np.array(["rapida"] * n), ent,
                    {"circuito": f"A: {n_colunas} colunas ideais (escala de {circ_b.origem.get('circuito')})"})
    # Δ7 derivado (pesos EPG->Δ7 ideais em cosseno, oposto à fase de saída), como o perfil medido
    delta = np.radians(fases[:, None] + 180.0 - fases[None, :])
    w = sparse.csr_matrix((1.0 + np.cos(delta)) / 2.0)
    c._delta7_derivado = (w, e3.escala_delta7(w, fases, cfg))
    c.compartimentos = {"base_ganho": sparse.csr_matrix((n, n)), "indices": i_p, "camadas_ganho": list(cfg["compartimentos"]["camadas_ganho"])}
    return d.controle_dinamico(c, cfg)


def carregar_nivel(conjunto: str, nivel: str, cfg: dict) -> cc.Circuito:
    if nivel == "D":
        return e3.carregar(cfg=cfg)
    b = d.controle_dinamico(e3.carregar(cfg=cfg), cfg)
    return b if nivel == "B" else nivel_A(b, cfg)


def pasta_nivel(conjunto: str, nivel: str) -> Path:
    return SAIDA / conjunto / nivel


def parametros_nivel(conjunto: str, nivel: str, cfg: dict) -> dict:
    if nivel in ("D", "B"):
        return parametros_t2(conjunto, nivel, cfg)
    return json.loads((pasta_nivel(conjunto, "A") / "calibracao_t2.json").read_text(encoding="utf-8"))["parametros"]


# ---------------------------------------------------------------------------------------------- trajetórias
def trajetoria(semente: int, cfg: dict, c_t: dict | None = None) -> dict:
    """Voo de SAÍDA com rumo persistente no MUNDO e guinada de sinal constante: o rumo fica perto de C, a direção atual H gira
    e, por isso, o deslocamento varre todos os ângulos no CORPO (frente, lado, ré). Trechos com rumo C + δ, rapidez uniforme
    ou parado, com rampas do vetor velocidade. Grade: resolucao_entradas_s."""
    c_t = c_t or CFG["trajetorias"]
    dn = cfg["dinamico"]
    res, t0, dur = dn["resolucao_entradas_s"], c_t["antes_s"], c_t["duracao_s"]
    sg = cfg["sigma_lateral"]
    rng = np.random.default_rng([semente, 2])
    rumo = rng.uniform(0.0, 360.0)
    h0 = rng.uniform(0.0, 360.0)
    sinal_giro = rng.choice([-1.0, 1.0])
    ts = np.arange(int(round((t0 + dur) / res))) * res
    rel = ts - t0
    # rumo e rapidez: blocos com um trecho parado cada
    n_bloco = c_t["trechos_por_bloco"]
    inicios, vel, tr = [], [], 0.0
    while tr < dur:
        parado = rng.integers(n_bloco)
        for i in range(n_bloco):
            if tr >= dur:
                break
            delta = rng.uniform(-c_t["desvio_rumo_max_graus"], c_t["desvio_rumo_max_graus"])
            rap = 0.0 if i == parado else rng.uniform(c_t["rapidez"]["min"], c_t["rapidez"]["max"])
            inicios.append(tr)
            vel.append(rap * np.exp(1j * np.radians(rumo + delta)))
            tr += rng.uniform(c_t["trecho_s"]["min"], c_t["trecho_s"]["max"])
    inicios, vel = np.array(inicios), np.array(vel)
    k = np.clip(np.searchsorted(inicios, rel, side="right") - 1, 0, len(inicios) - 1)
    ant = np.where(k > 0, vel[np.maximum(k - 1, 0)], 0.0)
    frac = np.clip((rel - inicios[k]) / c_t["rampa_s"], 0.0, 1.0)
    v_mundo = np.where(rel >= 0, ant + (vel[k] - ant) * frac, 0.0)
    assentado = (rel >= 0) & (rel - inicios[k] >= dn["assentar_trecho_s"])
    # guinada: |ω| por trecho, sinal fixo na trajetória
    ini_w, val_w, tr = [], [], 0.0
    while tr < dur:
        ini_w.append(tr)
        val_w.append(sinal_giro * rng.uniform(c_t["omega_abs_graus_por_s"]["min"], c_t["omega_abs_graus_por_s"]["max"]))
        tr += rng.uniform(c_t["trecho_giro_s"]["min"], c_t["trecho_giro_s"]["max"])
    ini_w, val_w = np.array(ini_w), np.array(val_w)
    kw = np.clip(np.searchsorted(ini_w, rel, side="right") - 1, 0, len(ini_w) - 1)
    ant_w = np.where(kw > 0, val_w[np.maximum(kw - 1, 0)], 0.0)
    fr_w = np.clip((rel - ini_w[kw]) / c_t["rampa_s"], 0.0, 1.0)
    omega = np.where(rel >= 0, ant_w + (val_w[kw] - ant_w) * fr_w, 0.0)
    H = h0 + np.concatenate([[0.0], np.cumsum((omega[1:] + omega[:-1]) / 2 * res)])
    corpo = v_mundo * np.exp(-1j * np.radians(H))
    v_frente, v_direita = corpo.real, sg * corpo.imag
    rapidez = np.abs(v_mundo)
    theta = np.where(rapidez > 1e-9, np.degrees(np.arctan2(v_direita, v_frente)), np.nan)
    D = np.where(rapidez > 1e-9, np.degrees(np.angle(v_mundo)), np.nan)
    return {"t": ts, "H": H, "v_frente": v_frente, "v_direita": v_direita, "theta": theta, "D": D, "rapidez": rapidez,
            "assentado": assentado, "v_mundo": v_mundo}


def propriedades_trajetoria(tr: dict, c_t: dict | None = None) -> dict:
    """Deslocamento líquido / caminho e cobertura por setor de 45° do ângulo no corpo (fração do tempo em movimento)."""
    c_t = c_t or CFG["trajetorias"]
    m = tr["t"] >= c_t["antes_s"]
    res = float(tr["t"][1] - tr["t"][0])
    L = float(np.abs(tr["v_mundo"][m]).sum() * res)
    liquido = float(abs(tr["v_mundo"][m].sum() * res))
    th = tr["theta"][m & np.isfinite(tr["theta"])]
    hist, _ = np.histogram(np.mod(th + 22.5, 360.0), bins=8, range=(0.0, 360.0))
    return {"caminho": L, "liquido": liquido, "razao": liquido / L, "fracao_setor_min": float(hist.min() / hist.sum())}


# ---------------------------------------------------------------------------------------------- injetores
def _semente_dano(*partes) -> list:
    return [CFG["degradacoes"]["semente_base"]] + [zlib.crc32(str(p).encode()) for p in partes]


def _copia_pesos(circ: cc.Circuito) -> cc.Circuito:
    c = copy.copy(circ)
    if getattr(circ, "compartimentos", None) is not None:
        c.compartimentos = dict(circ.compartimentos)
    return c


def _matrizes(circ: cc.Circuito) -> list:
    return ["base"] + (["base_ganho"] if getattr(circ, "compartimentos", None) is not None else [])


def _pegar(circ, nome):
    return circ.base if nome == "base" else circ.compartimentos["base_ganho"]


def _por(circ, nome, m):
    if nome == "base":
        circ.base = m
    else:
        circ.compartimentos["base_ganho"] = m


def ablar(circ: cc.Circuito, mortos: np.ndarray) -> cc.Circuito:
    """Zera a SAÍDA dos neurônios `mortos` (colunas das matrizes de pesos). Na leitura, a taxa deles vale 0 (decodificar)."""
    c = _copia_pesos(circ)
    m = np.ones(circ.n)
    m[mortos] = 0.0
    for nome in _matrizes(c):
        x = (_pegar(c, nome) @ sparse.diags(m)).tocsr()
        x.eliminate_zeros()
        _por(c, nome, x)
    c.mortos = np.asarray(mortos, dtype=int)
    return c


def mortos_aleatorio(circ: cc.Circuito, fracao: float, rng) -> np.ndarray:
    """Fração `fracao` de cada população (tipo x lado nos PFN; hΔB à parte), para nenhuma sumir por acaso."""
    n = circ.neuronios
    grupo = (n["tipo"] + "|" + n["side"].astype(str)).where(n["tipo"] != "hDeltaB", "hDeltaB").to_numpy()
    out = []
    for g in np.unique(grupo):
        idx = np.flatnonzero(grupo == g)
        out.append(rng.choice(idx, size=int(round(fracao * len(idx))), replace=False))
    return np.sort(np.concatenate(out))


def coluna_de(fase, n_colunas: int = 8) -> np.ndarray:
    return np.floor(np.mod(np.asarray(fase) + 180.0 / n_colunas, 360.0) / (360.0 / n_colunas)).astype(int) % n_colunas


def mortos_coluna(circ: cc.Circuito, k: int, rng, n_colunas: int = 8) -> np.ndarray:
    """Todos os neurônios (PFN e hΔB) de k das n_colunas, sorteadas. Coluna = setor de 45° da fase declarada."""
    if k == 0:
        return np.array([], dtype=int)
    col = coluna_de(circ.neuronios["fase"].to_numpy(), n_colunas)
    return np.flatnonzero(np.isin(col, rng.choice(n_colunas, size=k, replace=False)))


def mortos_populacao(circ: cc.Circuito, tipo: str, lado: str) -> np.ndarray:
    n = circ.neuronios
    return np.flatnonzero((n["tipo"] == tipo).to_numpy() & (n["side"] == lado).to_numpy())


def ruido_pesos(circ: cc.Circuito, sigma: float, rng) -> cc.Circuito:
    """Pesos internos × log-normal(0, σ), fixo no voo. O fator depende do par (pós, pré): D e B recebem o mesmo fator nas
    arestas em comum, e os dois compartimentos da mesma aresta também."""
    c = _copia_pesos(circ)
    fator = rng.lognormal(0.0, sigma, size=(circ.n, circ.n))
    for nome in _matrizes(c):
        x = _pegar(c, nome).tocoo()
        _por(c, nome, sparse.csr_matrix((x.data * fator[x.row, x.col], (x.row, x.col)), shape=x.shape))
    return c


def _quant_valores(v: np.ndarray, bits: int, esquema: str) -> np.ndarray:
    abso = np.abs(v)
    maximo = abso.max()
    if esquema == "uniforme":
        passo = maximo / (2 ** bits - 1)
        return np.sign(v) * np.round(abso / passo) * passo
    if esquema == "logaritmico":                 # níveis log-espaçados entre o menor e o maior peso não nulos
        lo, hi = np.log(abso.min()), np.log(maximo)
        if hi - lo < 1e-12:
            return v.copy()
        passo = (hi - lo) / (2 ** bits - 1)
        return np.sign(v) * np.exp(lo + np.round((np.log(abso) - lo) / passo) * passo)
    raise ValueError(f"esquema desconhecido: {esquema}")


def quantizar(circ: cc.Circuito, bits: int, esquema: str = "uniforme") -> cc.Circuito:
    """Pesos internos em 2^bits níveis de magnitude (sinal à parte, lei de Dale preservada), POR TENSOR, na faixa do próprio
    modelo. Pesos que arredondam para zero somem. Interface (bússola, velocidade) fora: igual para todos e em ponto flutuante."""
    c = _copia_pesos(circ)
    for nome in _matrizes(c):
        x = _pegar(c, nome).tocsr(copy=True)
        if x.nnz:
            x.data = _quant_valores(x.data, bits, esquema)
            x.eliminate_zeros()
        _por(c, nome, x)
    return c


class RuidoSaida:
    """Ruído gaussiano na SAÍDA de cada neurônio, sustentado por `bloco_s` (independe de dt). Chamada: (k, n, n_lote) -> ξ."""

    def __init__(self, sigma: float, rng, bloco_s: float):
        self.sigma, self.rng, self.bloco_s, self.xi = sigma, rng, bloco_s, None

    def __call__(self, k: int, n: int, n_lote: int) -> np.ndarray:
        bloco = max(1, int(round(self.bloco_s / CONFIG_SIM["dt_s"])))
        if k % bloco == 0 or self.xi is None:
            self.xi = self.rng.normal(0.0, self.sigma, size=(n, n_lote))
        return self.xi


# ---------------------------------------------------------------------------------------------- simulação e métricas
class Avaliador:
    """Um nível num conjunto de trajetórias: guarda as entradas da interface (não mudam com o dano) e simula cada dano."""

    def __init__(self, circ: cc.Circuito, p: dict, sementes: list, cfg: dict, c_t: dict | None = None):
        self.p, self.cfg, self.sementes = p, cfg, list(sementes)
        self.circ_g = d.com_ganho_bussola(circ, p, cfg)
        self.traj = {s: trajetoria(s, cfg, c_t) for s in self.sementes}
        self.lote = [(s, "V") for s in self.sementes]
        self.ent = d._entradas_lote(self.circ_g, p, self.lote, self.traj, cfg)
        self.res = cfg["dinamico"]["resolucao_entradas_s"]
        self.K = len(self.traj[self.sementes[0]]["t"])
        self.antes = (c_t or CFG["trajetorias"])["antes_s"]
        self.idx = self.circ_g.indices(cfg["leitura"])
        self.posicao = {int(i): q for q, i in enumerate(self.idx)}
        fase = np.radians(self.circ_g.neuronios["fase"].to_numpy()[self.idx])
        self.M = np.linalg.pinv(np.c_[np.ones_like(fase), np.cos(fase), np.sin(fase)]).T
        self.base = np.tile(pr.tonica(self.circ_g, p), (len(self.lote), 1))

    def simular(self, circ_dano: cc.Circuito | None = None, ruido=None, dt_s: float | None = None) -> tuple:
        c = self.circ_g if circ_dano is None else circ_dano
        k_de = lambda t: min(int(t / self.res + 1e-9), self.K - 1)
        atividade = {nome: (lambda t, a=a: a[k_de(t)]) for nome, a in self.ent.items()}
        dt_antigo = CONFIG_SIM["dt_s"]
        if dt_s is not None:
            CONFIG_SIM["dt_s"] = dt_s
        try:
            res = simular_lote(c, self.p["g_exc"], self.p["g_inh"], self.K * self.res, lambda t: self.base, len(self.lote),
                               atividade, g_no=self.p.get("g_no"), ruido_saida=ruido)
        finally:
            CONFIG_SIM["dt_s"] = dt_antigo
        r = res.r[:, :, self.idx].copy()
        mortos = getattr(c, "mortos", None)
        if mortos is not None and len(mortos):
            q = [self.posicao[int(i)] for i in mortos if int(i) in self.posicao]
            if q:
                r[:, :, q] = 0.0
        co = r @ self.M
        return res.t, co[:, :, 1] + 1j * co[:, :, 2]

    def verdade(self, t: np.ndarray) -> dict:
        kg = np.minimum(np.round(t / self.res).astype(int), self.K - 1)
        return {c: np.stack([self.traj[s][c][kg] for s in self.sementes], axis=1)
                for c in ("v_mundo", "theta", "D", "assentado", "rapidez")}

    def medir(self, t: np.ndarray, z: np.ndarray, ganho: float) -> pd.DataFrame:
        v = self.verdade(t)
        m = t >= self.antes
        dtr = float(t[1] - t[0])
        rt = v["v_mundo"][m].sum(axis=0) * dtr
        rh = ganho * z[m].sum(axis=0) * dtr
        L = np.abs(v["v_mundo"][m]).sum(axis=0) * dtr
        dir_ret = np.abs(pr.diferenca_angular(np.degrees(np.angle(rh)), np.degrees(np.angle(rt))))
        fase = np.degrees(np.angle(z))
        erro_inst = np.abs(pr.diferenca_angular(fase, np.nan_to_num(v["D"])))
        erro_inst = np.where(np.abs(z) > CFG["metricas"]["amplitude_numerica_min"], erro_inst, 90.0)
        disc = v["assentado"] & np.isfinite(v["theta"]) & (np.abs(np.nan_to_num(v["theta"])) >= 90.0)
        disc[~m] = False
        erro_fase = np.array([erro_inst[disc[:, j], j].mean() if disc[:, j].any() else np.nan for j in range(z.shape[1])])
        return pd.DataFrame({"semente": self.sementes, "erro_retorno": np.abs(rh - rt) / L * 100.0, "erro_direcao_retorno": dir_ret,
                             "erro_fase_disc": erro_fase, "caminho": L, "liquido": np.abs(rt),
                             "erro_nao_se_mover": np.abs(rt) / L * 100.0})


def ajustar_ganho(av: Avaliador, t: np.ndarray, z: np.ndarray) -> float:
    """1 parâmetro por modelo: v_mundo ≈ g·z, mínimos quadrados, sensores limpos, tudo depois de antes_s."""
    v = av.verdade(t)["v_mundo"]
    m = t >= av.antes
    den = float((np.abs(z[m]) ** 2).sum())
    return float((np.conj(z[m]) * v[m]).real.sum() / den) if den > 0 else 0.0


def casos_degradacao(circ: cc.Circuito, g: dict | None = None) -> list:
    """Lista [(família, intensidade, repetição, função(circ) -> (circ danificado, ruído))], com a MESMA lista para todos."""
    g = g or CFG["degradacoes"]
    res = CFG["execucao"]["bloco_ruido_s"]
    casos = []
    n_rep = g["repeticoes"]

    def sem(*p):
        return np.random.default_rng(_semente_dano(*p))
    for f in g["S7a_ablacao_aleatoria"]["grade"]:
        if f > 0:
            for k in range(n_rep):
                casos.append(("S7a_aleatoria", f, k, lambda c, f=f, k=k: (ablar(c, mortos_aleatorio(c, f, sem("S7a_al", f, k))), None)))
    for colunas in g["S7a_ablacao_coluna"]["colunas"]:
        if colunas > 0:
            for k in range(n_rep):
                casos.append(("S7a_coluna", colunas, k, lambda c, q=colunas, k=k: (ablar(c, mortos_coluna(c, q, sem("S7a_col", q, k))), None)))
    for s in g["S7b_ruido_pesos"]["grade"]:
        if s > 0:
            for k in range(n_rep):
                casos.append(("S7b_pesos", s, k, lambda c, s=s, k=k: (ruido_pesos(c, s, sem("S7b", s, k)), None)))
    for v in g["S7c_ruido_saida"]["variancias"]:
        if v > 0:
            for k in range(n_rep):
                casos.append(("S7c_saida", v, k, lambda c, v=v, k=k: (c, RuidoSaida(float(np.sqrt(v)), sem("S7c", v, k), res))))
    for b in g["S7d_quantizacao"]["bits"]:
        casos.append(("S7d_quant", b, 0, lambda c, b=b: (quantizar(c, b, g["S7d_quantizacao"]["esquema"]), None)))
    for b in g["S7d_quantizacao"]["bits"]:
        casos.append(("S7d_quant_log", b, 0, lambda c, b=b: (quantizar(c, b, "logaritmico"), None)))
    for t_, l in POPULACOES:
        casos.append(("S8_populacao", f"{t_}|{l}", 0, lambda c, t_=t_, l=l: (ablar(c, mortos_populacao(c, t_, l)), None)))
    return casos


# ---------------------------------------------------------------------------------------------- execução
def rodar_nivel(tarefa: tuple) -> dict:
    conjunto, nivel = tarefa
    cfg = config_conjunto(conjunto)
    c_t = CFG["trajetorias"]
    dest = pasta_nivel(conjunto, nivel)
    dest.mkdir(parents=True, exist_ok=True)
    circ = carregar_nivel(conjunto, nivel, cfg)
    p = parametros_nivel(conjunto, nivel, cfg)
    arq_ganho = dest / "ganho.json"
    if arq_ganho.exists():
        ganho = json.loads(arq_ganho.read_text(encoding="utf-8"))["ganho"]
    else:
        cal = Avaliador(circ, p, c_t["sementes_calibracao"], cfg)
        ganho = ajustar_ganho(cal, *cal.simular())
        arq_ganho.write_text(json.dumps({"ganho": ganho, "sementes": c_t["sementes_calibracao"], "commit_git": commit_git()}, indent=2), encoding="utf-8")
    av = Avaliador(circ, p, c_t["sementes_avaliacao_final"], cfg)
    arq = dest / "avaliacoes.csv"
    feitos = set()
    if arq.exists():
        ant = pd.read_csv(arq, dtype={"intensidade": str})
        feitos = set(zip(ant["familia"], ant["intensidade"], ant["repeticao"]))
    casos = [("limpo", 0, 0, lambda c: (c, None))] + casos_degradacao(av.circ_g)
    for fam, inten, rep, fn in casos:
        if (fam, str(inten), rep) in feitos:
            continue
        c_d, ru = fn(av.circ_g)
        t, z = av.simular(c_d, ru)
        df = av.medir(t, z, ganho).assign(familia=fam, intensidade=str(inten), repeticao=rep, conjunto=conjunto, nivel=nivel)
        df.to_csv(arq, mode="a", header=not arq.exists(), index=False)
    return {"conjunto": conjunto, "nivel": nivel, "casos": len(casos)}


def calibrar_A(conjunto: str, processos_info: str = "") -> dict:
    cfg = config_conjunto(conjunto)
    dest = pasta_nivel(conjunto, "A")
    dest.mkdir(parents=True, exist_ok=True)
    arq = dest / "calibracao_t2.json"
    if arq.exists():
        return json.loads(arq.read_text(encoding="utf-8"))
    circ = carregar_nivel(conjunto, "A", cfg)
    cand, linhas = d.calibrar(circ, cfg, rotulo=f"A {conjunto}")
    pd.DataFrame(linhas).to_csv(dest / "calibracao_t2.csv", index=False)
    saida = {"n_elegiveis": int(sum(l["elegivel"] for l in linhas)), "commit_git": commit_git(), "conjunto": conjunto}
    if cand is None:
        saida["sem_candidato"] = True
    else:
        p = {**cfg["dinamico"].get("parametros_fixos", {}), **d._parametros(cand, cfg)}
        a = d.avaliar(circ, p, "validacao_desenho", cfg)
        saida.update({"parametros": p, "validacao_desenho": a["resumo"], "criterio": d.criterio_portao(a["resumo"], cfg)})
    arq.write_text(json.dumps(saida, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    return saida


def portao_conjunto(conjunto: str) -> dict:
    """Só controles: nenhuma simulação de D com as trajetórias ou degradações da H2."""
    cfg = config_conjunto(conjunto)
    c_t = CFG["trajetorias"]
    g = CFG["portoes"]
    out = {"conjunto": conjunto, "calibracao_A": calibrar_A(conjunto)}
    # regressão: B com os parâmetros do T2 nas sementes finais do T2 reproduz o resultado gravado
    a_t2 = json.loads(arquivo_t2(conjunto, "B").read_text(encoding="utf-8"))
    cfg_r = copy.deepcopy(cfg)
    cfg_r["dinamico"]["trajetorias"]["sementes_avaliacao_final"] = sorted({int(x["semente"]) for x in a_t2["por_trajetoria"]})
    cfg_r["dinamico"]["congelado"] = {"data": "regressao"}
    b = carregar_nivel(conjunto, "B", cfg)
    p_b = parametros_t2(conjunto, "B", cfg)
    r = d.avaliar(b, p_b, "avaliacao_final", cfg_r)["resumo"]["erro_principal_graus"]
    out["regressao_t2"] = {"erro_reproduzido": r, "erro_gravado": a_t2["resumo"]["erro_principal_graus"],
                           "passa": bool(abs(r - a_t2["resumo"]["erro_principal_graus"]) <= g["regressao_tolerancia_graus"])}
    # trajetórias
    props = pd.DataFrame([propriedades_trajetoria(trajetoria(s, cfg)) for s in c_t["sementes_validacao_desenho"]])
    out["trajetorias"] = {"razao_min": float(props["razao"].min()), "setor_min": float(props["fracao_setor_min"].min()),
                          "passa": bool(props["razao"].min() >= g["razao_liquido_min"] and props["fracao_setor_min"].min() >= g["fracao_setor_min"])}
    ca = out["calibracao_A"]
    niveis = [("B", b, p_b)]
    if not ca.get("sem_candidato"):
        niveis.append(("A", carregar_nivel(conjunto, "A", cfg), ca["parametros"]))
    out["niveis"] = {}
    for nome, circ, p in niveis:
        cal = Avaliador(circ, p, c_t["sementes_calibracao"], cfg)
        ganho = ajustar_ganho(cal, *cal.simular())
        av = Avaliador(circ, p, c_t["sementes_validacao_desenho"], cfg)
        t, z = av.simular()
        lim = av.medir(t, z, ganho)
        t2, z2 = av.simular(dt_s=CONFIG_SIM["dt_s"] / 2)
        meio = av.medir(t2, z2, ganho)
        c_d = ablar(av.circ_g, mortos_aleatorio(av.circ_g, 0.5, np.random.default_rng(_semente_dano("portao", nome))))
        t3, z3 = av.simular(c_d)
        pes = av.medir(t3, z3, ganho)
        out["niveis"][nome] = {
            "ganho": ganho, "erro_retorno": float(lim["erro_retorno"].mean()),
            "erro_nao_se_mover": float(lim["erro_nao_se_mover"].mean()),
            "erro_fase_disc": float(lim["erro_fase_disc"].mean()),
            "diferenca_dt_meio": float((meio["erro_retorno"] - lim["erro_retorno"]).abs().max()),
            "erro_ablacao_50": float(pes["erro_retorno"].mean()),
            "passa_acima_de_nao_se_mover": bool(lim["erro_retorno"].mean() <= g["fracao_max_de_nao_se_mover"] * lim["erro_nao_se_mover"].mean()),
            "passa_dt_meio": bool((meio["erro_retorno"] - lim["erro_retorno"]).abs().max() <= g["dt_meio_tolerancia"]),
            "passa_sensibilidade": bool(pes["erro_retorno"].mean() > lim["erro_retorno"].mean()),
        }
    out["passa"] = bool(out["regressao_t2"]["passa"] and out["trajetorias"]["passa"] and not ca.get("sem_candidato")
                        and ca.get("criterio", {}).get("passa", False)
                        and all(v["passa_acima_de_nao_se_mover"] and v["passa_dt_meio"] and v["passa_sensibilidade"] for v in out["niveis"].values()))
    return out


def portao(processos: int) -> None:
    (SAIDA / "portao").mkdir(parents=True, exist_ok=True)
    res = {}
    with ProcessPoolExecutor(max_workers=processos) as ex:
        for f in as_completed([ex.submit(portao_conjunto, c) for c in CFG["execucao"]["conjuntos"]]):
            r = f.result()
            res[r["conjunto"]] = r
            print(json.dumps({k: v for k, v in r.items() if k != "calibracao_A"}, indent=1, ensure_ascii=False, default=float), flush=True)
    saida = {"gerado_em": datetime.now(timezone.utc).isoformat(), "commit_git": commit_git(),
             "sha256_h2_yaml": hashlib.sha256(ARQ_CFG.read_bytes()).hexdigest(), "por_conjunto": res,
             "passa": all(v["passa"] for v in res.values())}
    (SAIDA / "portao" / "portao.json").write_text(json.dumps(saida, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print("PORTÃO:", "PASSOU" if saida["passa"] else "FALHOU")


def rodar(processos: int) -> None:
    if CFG.get("status") != "congelado":
        raise SystemExit("config/h2.yaml precisa estar congelado (status: congelado) antes de --rodar")
    tarefas = [(c, n) for c in CFG["execucao"]["conjuntos"] for n in NIVEIS]
    with ProcessPoolExecutor(max_workers=processos) as ex:
        for f in as_completed([ex.submit(rodar_nivel, t) for t in tarefas]):
            print(f.result(), flush=True)


# ---------------------------------------------------------------------------------------------- análise pré-registrada
def holm(ps: dict) -> dict:
    """p ajustado de Holm (monótono) e nível α_k usado no IC de cada família."""
    ordem = sorted(ps, key=ps.get)
    m, ajust, acum, alfa = len(ps), {}, 0.0, {}
    for r, k in enumerate(ordem):
        acum = max(acum, min(1.0, (m - r) * ps[k]))
        ajust[k], alfa[k] = acum, CFG["metricas"]["alfa"] / (m - r)
    return {"p_holm": ajust, "alfa_ic": alfa}


def comparar_pareado(dif: np.ndarray, alfa: float, n_boot: int, rng) -> dict:
    boot = rng.choice(dif, size=(n_boot, len(dif)), replace=True).mean(axis=1)
    p = float(min(1.0, 2.0 * min((boot <= 0).mean() + 1.0 / (n_boot + 1), (boot >= 0).mean() + 1.0 / (n_boot + 1))))
    return {"media": float(dif.mean()), "ic": [float(np.quantile(boot, alfa / 2)), float(np.quantile(boot, 1 - alfa / 2))], "p": p}


def auc_por_trajetoria(df: pd.DataFrame, familia: str, metrica: str) -> pd.DataFrame:
    """Por trajetória: média das repetições em cada intensidade -> abs (média em i >= 1) e deg (idem menos o limpo)."""
    limpo = df[df["familia"] == "limpo"].set_index("semente")[metrica]
    sub = df[df["familia"] == familia]
    if sub.empty:
        return pd.DataFrame(columns=["abs", "deg"])
    por_i = sub.groupby(["semente", "intensidade"])[metrica].mean().unstack("intensidade")
    a = por_i.mean(axis=1)
    return pd.DataFrame({"abs": a, "deg": a - limpo.reindex(a.index)})


def tabela_h2(resultados: pd.DataFrame, conjunto: str, nivel_x: str, nivel_y: str, familias: list, metrica_auc: str) -> dict:
    """x − y por família (negativo = x tolera melhor). Holm sobre as famílias."""
    m = CFG["metricas"]
    rng = np.random.default_rng(m["semente_bootstrap"])
    df_x = resultados[(resultados["conjunto"] == conjunto) & (resultados["nivel"] == nivel_x)]
    df_y = resultados[(resultados["conjunto"] == conjunto) & (resultados["nivel"] == nivel_y)]
    difs = {}
    saida = {}
    for f in familias:
        ax, ay = auc_por_trajetoria(df_x, f, m["metrica_trajetoria"]), auc_por_trajetoria(df_y, f, m["metrica_trajetoria"])
        difs[f] = (ax[metrica_auc] - ay[metrica_auc]).dropna().to_numpy()
    ps = {f: comparar_pareado(v, m["alfa"], m["reamostragens"], rng)["p"] for f, v in difs.items()}
    h = holm(ps)
    for f, v in difs.items():
        c = comparar_pareado(v, h["alfa_ic"][f], m["reamostragens"], rng)
        saida[f] = {"media": c["media"], "ic_holm": c["ic"], "p": ps[f], "p_holm": h["p_holm"][f], "n": int(len(v))}
    return saida


def veredito_familia(c: dict, margem: float) -> str:
    lo, hi = c["ic_holm"]
    if hi < 0 and c["media"] <= -margem:
        return "x_melhor"
    if lo > 0 and c["media"] >= margem:
        return "x_pior"
    if lo >= -margem and hi <= margem:
        return "equivalente"
    return "inconclusivo"


def bits_minimos(df: pd.DataFrame, margem: float) -> dict:
    """Menor b tal que, para todo b' >= b da grade, erro médio(b') <= erro limpo + margem (média sobre trajetórias)."""
    metr = CFG["metricas"]["metrica_trajetoria"]
    lim = float(df[df["familia"] == "limpo"][metr].mean())
    s = df[df["familia"] == "S7d_quant"].groupby("intensidade")[metr].mean()
    s.index = s.index.astype(int)
    s = s.sort_index(ascending=False)
    out = None
    for b, e in s.items():
        if e <= lim + margem:
            out = int(b)
        else:
            break
    return {"bits_minimos": out, "erro_limpo": lim, "erro_por_bits": {int(k): float(v) for k, v in s.items()}}


def analisar() -> None:
    frames = []
    for c in CFG["execucao"]["conjuntos"]:
        for n in NIVEIS:
            arq = pasta_nivel(c, n) / "avaliacoes.csv"
            if arq.exists():
                frames.append(pd.read_csv(arq, dtype={"intensidade": str}))
    r = pd.concat(frames, ignore_index=True)
    dc = CFG["decisao"]
    familias = list(dc["familias"])
    fam_h2a = [f for f in familias if f != "S7d_quant"]
    margem = dc["margem_equivalencia"]
    principal = CFG["metricas"]["principal_auc"]
    relatorio = {"gerado_em": datetime.now(timezone.utc).isoformat(), "commit_git": commit_git(),
                 "sha256_h2_yaml": hashlib.sha256(ARQ_CFG.read_bytes()).hexdigest(), "metrica_principal": principal, "conjuntos": {}}
    for c in CFG["execucao"]["conjuntos"]:
        rel = {}
        for sub, x, y, fams in (("H2b", "D", "B", familias), ("H2a", "B", "A", fam_h2a)):
            rel[sub] = {}
            for aucs in ("deg", "abs"):
                t = tabela_h2(r, c, x, y, fams, aucs)
                for f in t:
                    t[f]["veredito"] = veredito_familia(t[f], margem)
                rel[sub][aucs] = t
        rel["H2c"] = {n: bits_minimos(r[(r["conjunto"] == c) & (r["nivel"] == n)], dc["margem_H2c"]) for n in NIVEIS}
        rel["limpo"] = {n: r[(r["conjunto"] == c) & (r["nivel"] == n) & (r["familia"] == "limpo")][
            ["erro_retorno", "erro_direcao_retorno", "erro_fase_disc", "erro_nao_se_mover"]].mean().to_dict() for n in NIVEIS}
        # previsões registradas: P_H2i (erro de fase em 4 bits menos o limpo, em graus) e P_H2h (|D−B| perto de |B−A|, por família)
        def fase(n, fam, inten=None):
            q = r[(r["conjunto"] == c) & (r["nivel"] == n) & (r["familia"] == fam)]
            return float((q if inten is None else q[q["intensidade"] == inten])["erro_fase_disc"].mean())
        rel["P_H2i"] = {n: fase(n, "S7d_quant", "4") - fase(n, "limpo") for n in NIVEIS}
        rel["P_H2h"] = {f: {"abs_D_menos_B": abs(rel["H2b"][principal][f]["media"]), "abs_B_menos_A": abs(rel["H2a"][principal][f]["media"])}
                        for f in fam_h2a}
        relatorio["conjuntos"][c] = rel

    def resumo_sub(sub, conj):
        v = {f: relatorio["conjuntos"][conj][sub][principal][f]["veredito"] for f in relatorio["conjuntos"][conj][sub][principal]}
        return v
    decisao = {}
    for sub, conj in (("H2b", dc["conjuntos_decisao_h2b"]), ("H2a", dc["conjuntos_decisao_h2b"])):
        por = {c: resumo_sub(sub, c) for c in conj}
        fams = list(next(iter(por.values())))
        melhor_ambos = [f for f in fams if all(por[c][f] == "x_melhor" for c in conj)]
        pior_algum = [f for f in fams if any(por[c][f] == "x_pior" for c in conj)]
        equiv_todos = all(por[c][f] == "equivalente" for c in conj for f in fams)
        maioria_pior = all(sum(v == "x_pior" for v in por[c].values()) > len(fams) / 2 for c in conj)
        if melhor_ambos and not pior_algum:
            final = "SUSTENTADA"
        elif maioria_pior:
            final = "NAO_SUSTENTADA"
        elif equiv_todos:
            final = "IGUALA"
        else:
            final = "INCONCLUSIVA"
        decisao[sub] = {"final": final, "melhor_em_ambos": melhor_ambos, "pior_em_algum": pior_algum, "por_conjunto": por}
    relatorio["decisao"] = decisao
    (SAIDA / "analise.json").write_text(json.dumps(relatorio, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print(json.dumps(decisao, indent=1, ensure_ascii=False))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--portao", action="store_true")
    ap.add_argument("--rodar", action="store_true")
    ap.add_argument("--analisar", action="store_true")
    ap.add_argument("--processos", type=int, default=3)
    args = ap.parse_args()
    if args.portao:
        portao(args.processos)
    if args.rodar:
        rodar(args.processos)
    if args.analisar:
        analisar()


if __name__ == "__main__":
    main()
