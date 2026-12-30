"""Erro de distância antes da H3 — diagnóstico EXPLORATÓRIO (config/erro_distancia_diagnostico.yaml).

Decompõe o erro limpo do vetor de retorno da H2 em direção x magnitude, procura a causa do erro de magnitude (ângulo no corpo,
rapidez, rumo, saturação, critério de ajuste do ganho) e mede, com parâmetros ajustados só nas sementes de calibração, quanto cada
decodificador simples recupera. Reaproveita trajetórias, níveis e parâmetros de h2_substrato; não usa as sementes finais da H2.

  python src/camada2/erro_distancia_diagnostico.py --processos 3
"""
import argparse
import hashlib
import json
import os
import platform
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import yaml

sys.path.insert(0, str(Path(__file__).parent))
import etapa3_dinamico as d  # noqa: E402
import etapa3_entradas as e3  # noqa: E402
import h2_substrato as h  # noqa: E402
import protocolos as pr  # noqa: E402
from etapa2_bussola import commit_git  # noqa: E402
from modelo_taxa import CONFIG as CONFIG_SIM, simular_lote  # noqa: E402

RAIZ = Path(__file__).resolve().parents[2]
ARQ = RAIZ / "config" / "erro_distancia_diagnostico.yaml"
CFG = yaml.safe_load(ARQ.read_text(encoding="utf-8"))
SAIDA = RAIZ / CFG["saida"]
GRAU = np.pi / 180.0


# ---------------------------------------------------------------------------------------------- simulação
def entradas(circ, p: dict, traj: dict, cfg: dict) -> dict:
    """Mesma conta de etapa3_dinamico._entradas_lote (condição V), com a bússola vetorizada em H. Igualdade testada em
    tests/test_erro_distancia.py. Só para o modo de bússola do T2 (Δ7 derivado)."""
    if cfg["bussola"]["atividade_delta7"] != "derivada":
        raise ValueError("entradas(): só o Δ7 derivado do T2")
    H = np.stack([tr["H"] for tr in traj.values()], axis=1)                     # [tempo, lote]
    epg = e3._von_mises(circ.entradas["EPG"].neuronios["fase"].to_numpy()[None, None, :] - H[:, :, None], cfg["bussola"]["largura_graus"])
    W, escala = e3._delta7_derivado(circ, cfg)
    d7 = (W @ epg.reshape(-1, epg.shape[2]).T).T.reshape(*H.shape, -1) / escala
    vf, vd = (np.stack([tr[c] for tr in traj.values()], axis=1)[:, :, None] for c in ("v_frente", "v_direita"))
    vel = e3.atividade_velocidade(e3.eixos_velocidade(circ, cfg), vf, vd, p)["VEL"]
    return {n: a.astype(np.float32) for n, a in (("EPG", epg), ("Delta7", d7), ("VEL", vel))}


def simular(circ, p: dict, traj: dict, cfg: dict, duracao_s: float | None = None) -> dict:
    """Simula em lote as trajetórias `traj` (chave -> dict da grade) e devolve z = fasor do hΔB, c0 e taxas máximas/saturação.
    duracao_s: com entradas constantes (1 ponto de grade), por quanto tempo simular."""
    chaves = list(traj)
    lote = chaves
    cg = d.com_ganho_bussola(circ, p, cfg)
    ent = entradas(cg, p, traj, cfg)
    res = cfg["dinamico"]["resolucao_entradas_s"]
    K = len(traj[chaves[0]]["t"])
    base = np.tile(pr.tonica(cg, p), (len(lote), 1))
    ativ = {n: (lambda t, a=a: a[min(int(t / res + 1e-9), K - 1)]) for n, a in ent.items()}
    r = simular_lote(cg, p["g_exc"], p["g_inh"], duracao_s or K * res, lambda t: base, len(lote), ativ, g_no=p.get("g_no"))
    idx = cg.indices(cfg["leitura"])
    pfn = np.flatnonzero(cg.neuronios["tipo"].isin(["PFNd", "PFNv"]).to_numpy())
    fase = cg.neuronios["fase"].to_numpy()[idx] * GRAU
    co = r.r[:, :, idx] @ np.linalg.pinv(np.c_[np.ones_like(fase), np.cos(fase), np.sin(fase)]).T
    lim = CFG["faixas"]["limiar_saturacao"]
    kg = np.minimum(np.round(r.t / res).astype(int), K - 1)
    v = {c: np.stack([traj[s][c][kg] for s in chaves], axis=1) for c in ("v_mundo", "theta", "rapidez", "assentado", "H")}
    return {"t": r.t, "z": co[:, :, 1] + 1j * co[:, :, 2], "c0": co[:, :, 0], "chaves": chaves, **v,
            "max_pfn": float(r.r[:, :, pfn].max()), "max_hdb": float(r.r[:, :, idx].max()),
            "sat_pfn": float((r.r[:, :, pfn] >= lim).mean()), "sat_hdb": float((r.r[:, :, idx] >= lim).mean()),
            # fração dos PFN ATIVOS que está saturada: o que comprime a rapidez
            "sat_pfn_ativos": float((r.r[:, :, pfn] >= lim).sum() / max(1, (r.r[:, :, pfn] > 0.05).sum()))}


def recorte(s: dict, chaves: list) -> dict:
    j = [s["chaves"].index(k) for k in chaves]
    return {**{k: (v[:, j] if isinstance(v, np.ndarray) and v.ndim == 2 else v) for k, v in s.items()}, "chaves": list(chaves)}


def voos_retos(cfg: dict, rapidez: list, thetas: list, passo: float | None = None) -> dict:
    """Direção atual fixa e deslocamento constante no ângulo theta do corpo; chave = (H, theta, rapidez)."""
    c = CFG["voo_reto"]
    sg = cfg["sigma_lateral"]
    ts = np.zeros(1)                              # entrada constante: 1 ponto de grade
    out = {}
    for H in np.arange(0.0, 360.0, passo or c["passo_rumo_graus"]):
        for th in thetas:
            for v in rapidez:
                um = np.ones_like(ts)
                out[(float(H), float(th), float(v))] = {
                    "t": ts, "H": H * um, "v_frente": v * np.cos(th * GRAU) * um, "v_direita": v * np.sin(th * GRAU) * um,
                    "theta": th * um, "rapidez": v * um, "assentado": ts >= 0, "v_mundo": v * np.exp(1j * (H + sg * th) * GRAU) * um}
    return out


def ponto_linear(circ, p: dict, cfg: dict, senoidal: bool = False) -> dict:
    """Canal de velocidade exatamente linear e taxas abaixo da saturação (CFG['linear']); nenhum critério de erro.
    senoidal: a tônica passa a ser o menor valor que impede o corte em zero da entrada de direção dos PFN, em qualquer rumo."""
    c = CFG["linear"]
    w = float(np.abs(circ.entradas["VEL"].base.data).mean())
    q = dict(p, base_vel=1.0, ganho_vel=1.0, g_no=1.0 / w)
    traj = voos_retos(cfg, [1.0], c["theta_graus"], c["passo_rumo_graus"])
    if senoidal:
        ent = entradas(circ, q, {k: v for k, v in traj.items() if k[1] == 0}, cfg)
        pfn = circ.neuronios["tipo"].isin(["PFNd", "PFNv"]).to_numpy()
        dir_ = sum(np.asarray(circ.entradas[n].base[pfn] @ ent[n][0].T) for n in ("EPG", "Delta7"))
        q["entrada_tonica"] = max(0.0, -float(dir_.min())) * p["g_bussola"]
    # sonda em escala pequena (sem corte em taxa_max, que esconderia a escala) e depois sobe até a folga; a recorrência do D e a
    # tônica no hΔB não são lineares na escala, por isso repete
    esc = c["escala_sonda"]
    q["g_bussola"], q["entrada_tonica"], q["g_exc"] = p["g_bussola"] * esc, q["entrada_tonica"] * esc, q["g_exc"] * esc
    alfa = CONFIG_SIM["vazamento_por_s"]
    s = simular(circ, q, traj, cfg, c["duracao_s"])
    for _ in range(c["iteracoes"]):
        f = c["folga"] / max(s["max_pfn"], 1e-12)
        q["g_bussola"], q["entrada_tonica"] = q["g_bussola"] * f, q["entrada_tonica"] * f
        s = simular(circ, q, traj, cfg, c["duracao_s"])
        rep = q["entrada_tonica"] / alfa                 # taxa do hΔB só com a tônica
        q["g_exc"] *= (c["folga"] - rep) / max(s["max_hdb"] - rep, 1e-12)
        s = simular(circ, q, traj, cfg, c["duracao_s"])
        if max(abs(s["max_pfn"] - c["folga"]), abs(s["max_hdb"] - c["folga"])) <= c["tolerancia"]:
            break
    q["_convergiu"] = float(max(abs(s["max_pfn"] - c["folga"]), abs(s["max_hdb"] - c["folga"])) <= c["tolerancia"])
    q["_max_pfn"], q["_max_hdb"] = s["max_pfn"], s["max_hdb"]
    return q


# ---------------------------------------------------------------------------------------------- decodificadores
def fasor(x):
    return x / np.maximum(np.abs(x), 1e-300)


def _grau(s):          # ângulo do deslocamento no corpo ESTIMADO pelo próprio circuito (fase do hΔB menos a direção atual)
    return np.angle(s["z"]) - s["H"] * GRAU


def _ls(bases: list, alvo: np.ndarray) -> np.ndarray:
    """Coeficientes reais c que minimizam |Σ c_i b_i − alvo|² (complexo)."""
    X = np.stack([b.ravel() for b in bases], axis=1)
    y = alvo.ravel()
    return np.linalg.lstsq(np.r_[X.real, X.imag], np.r_[y.real, y.imag], rcond=None)[0]


def _integral(x, dt):
    return x.sum(axis=0) * dt


def decodificadores(aj: dict, m_aj: np.ndarray) -> dict:
    """nome -> (nº de parâmetros, função(s) -> velocidade decodificada, coeficientes). Ajuste só em `aj` (calibração), por dois
    critérios: "inst" (o da H2: erro quadrático instante a instante) e "ret" (erro quadrático do vetor de retorno de cada voo)."""
    v = aj["v_mundo"][m_aj]
    dt = float(aj["t"][1] - aj["t"][0])
    crit = {"inst": lambda x: x, "ret": lambda x: _integral(x, dt)}
    out = {"hibrido_direcao_CX_rapidez_sensor": (0, lambda s: fasor(s["z"]) * s["rapidez"], [])}

    def ang(s, a):
        return [s["z"], s["z"] * np.cos(a), s["z"] * np.cos(2 * a)]
    familias = {"ganho_unico": lambda s: [s["z"]],
                "ganho_por_angulo_corpo": lambda s: ang(s, _grau(s)),
                "amplitude_normalizada_A_c0": lambda s: [s["z"] / np.maximum(s["c0"], 1e-3)],
                "hibrido_com_ganho": lambda s: [fasor(s["z"]) * s["rapidez"]],
                "direcao_CX_rapidez_constante": lambda s: [fasor(s["z"]) * (s["rapidez"] > 0)],
                "oraculo_direcao_verdadeira_amplitude_CX": lambda s: [np.abs(s["z"]) * fasor(s["v_mundo"])]}
    for ck, C in crit.items():
        for nome, bases in familias.items():
            g = _ls([C(b[m_aj]) for b in bases(aj)], C(v))
            out[f"{nome}|{ck}"] = (len(g), lambda s, g=g, f=bases: sum(x * b for x, b in zip(g, f(s))), g)
        melhor = None                                       # |z|^γ (inverte a compressão): γ por grade, ganho por mínimos quadrados
        for gm in np.arange(0.2, 5.01, 0.1):
            b = C((fasor(aj["z"]) * np.abs(aj["z"]) ** gm)[m_aj])
            g = _ls([b], C(v))[0]
            e = float((np.abs(g * b - C(v)) ** 2).sum())
            if melhor is None or e < melhor[0]:
                melhor = (e, g, gm)
        _, g, gm = melhor
        out[f"potencia|{ck}"] = (2, lambda s, g=g, gm=gm: g * fasor(s["z"]) * np.abs(s["z"]) ** gm, [g, gm])
    # viés de direção em função da própria fase (tabela por rumo): engenharia que corrige a fiação; rapidez pelo sensor
    nh = CFG["correcao_por_rumo"]["harmonicos"]

    def har(fi):
        return np.stack([g(k * fi) for k in range(1, nh + 1) for g in (np.cos, np.sin)], axis=-1)
    mm = aj["assentado"] & (aj["rapidez"] > 0.3) & m_aj[:, None]
    fi = np.angle(aj["z"][mm])
    c = np.linalg.lstsq(har(fi), np.angle(aj["v_mundo"][mm] * np.exp(-1j * fi)), rcond=None)[0]
    out["hibrido_corrigido_por_rumo"] = (2 * nh, lambda s, c=c: np.exp(1j * (np.angle(s["z"]) + har(np.angle(s["z"])) @ c)) * s["rapidez"], c)
    return out


def erro_retorno(s: dict, dec, antes: float) -> pd.DataFrame:
    m = s["t"] >= antes
    dt = float(s["t"][1] - s["t"][0])
    rt = _integral(s["v_mundo"][m], dt)
    rh = _integral(np.where(np.isfinite(vd := dec(s)), vd, 0.0)[m], dt)
    L = _integral(np.abs(s["v_mundo"][m]), dt)
    q = rh / rt                                   # razão complexa: |q| = magnitude, arg q = direção
    return pd.DataFrame({"semente": s["chaves"], "erro": np.abs(rh - rt) / L * 100, "razao_magnitude": np.abs(q),
                         "direcao_graus": np.degrees(np.angle(q)),
                         "erro_so_magnitude": np.abs(np.abs(q) - 1) * np.abs(rt) / L * 100,
                         "erro_so_direcao": np.abs(q / np.abs(q) - 1) * np.abs(rt) / L * 100,
                         "liquido_por_100": np.abs(rt) / L * 100})


def resumo_erro(df: pd.DataFrame) -> dict:
    r = df["razao_magnitude"]
    return {"erro": float(df["erro"].mean()), "so_magnitude": float(df["erro_so_magnitude"].mean()),
            "so_direcao": float(df["erro_so_direcao"].mean()), "direcao_abs_graus": float(df["direcao_graus"].abs().mean()),
            "direcao_media_graus": float(df["direcao_graus"].mean()),
            "razao_magnitude_media": float(r.mean()), "razao_magnitude_dp": float(r.std(ddof=1)),
            "fracao_quadratica_magnitude": float((df["erro_so_magnitude"] ** 2).sum() / (df["erro"] ** 2).sum()),
            "erro_max": float(df["erro"].max())}


def tabela_faixas(s: dict, ganho: float, antes: float) -> tuple:
    """Ganho instantâneo efetivo ganho·|z|/rapidez nos trechos assentados, por ângulo no corpo x rapidez, e eta² de cada fator."""
    m = (s["t"] >= antes)[:, None] & s["assentado"] & (s["rapidez"] > 0.3)
    f = CFG["faixas"]
    df = pd.DataFrame({"q": (ganho * np.abs(s["z"]) / np.maximum(s["rapidez"], 1e-9))[m], "rapidez": s["rapidez"][m],
                       "theta": np.mod(np.round(np.nan_to_num(s["theta"][m]) / f["theta_graus"]) * f["theta_graus"], 360),
                       "rumo": np.mod(np.round(np.degrees(np.angle(s["v_mundo"][m])) / 45) * 45, 360),
                       "direcao_atual": np.mod(np.round(s["H"][m] / 45) * 45, 360), "amp": np.abs(s["z"])[m] * ganho})
    df["faixa_rapidez"] = pd.cut(df["rapidez"], f["rapidez"], include_lowest=True).astype(str)
    eta = {k: float(df.groupby(k)["q"].transform("mean").var() / df["q"].var()) for k in ("faixa_rapidez", "theta", "rumo", "direcao_atual")}
    eta["theta_x_rapidez"] = float(df.groupby(["theta", "faixa_rapidez"])["q"].transform("mean").var() / df["q"].var())
    # expoente β de |z| ∝ rapidez^β (1 = fiel, 0 = não codifica rapidez)
    beta = float(np.polyfit(np.log(df["rapidez"]), np.log(np.maximum(df["amp"], 1e-9)), 1)[0])
    por = {k: {str(a): round(float(b), 3) for a, b in df.groupby(k)["q"].mean().items()} for k in ("faixa_rapidez", "theta", "rumo")}
    return {"eta2": eta, "expoente_rapidez": beta, "ganho_efetivo": por}, df


def rodar(tarefa: tuple) -> dict:
    conjunto, nivel, ponto = tarefa
    cfg = h.config_conjunto(conjunto)
    circ = h.carregar_nivel(conjunto, nivel, cfg)
    p = h.parametros_nivel(conjunto, nivel, cfg)
    if ponto != "t2":
        p = ponto_linear(circ, p, cfg, senoidal=ponto == "senoidal")
    antes = h.CFG["trajetorias"]["antes_s"]
    sm = CFG["sementes"]
    partes = ["ajuste", "diagnostico"] + (["portao_h2"] if ponto == "t2" and nivel != "D" else [])
    tudo = simular(circ, p, {s: h.trajetoria(s, cfg) for k in partes for s in sm[k]}, cfg)
    lote = {k: recorte(tudo, sm[k]) for k in partes}
    m_aj = lote["ajuste"]["t"] >= antes
    decs = decodificadores(lote["ajuste"], m_aj)
    s = lote["diagnostico"]
    ganho = float(decs["ganho_unico|inst"][2][0])
    out = {"conjunto": conjunto, "nivel": nivel, "ponto": ponto, "parametros": {k: float(v) for k, v in p.items()}, "ganho": ganho,
           **{k: s[k] for k in ("sat_pfn", "sat_pfn_ativos", "sat_hdb", "max_pfn", "max_hdb")}, "decodificadores": {}}
    por_traj = []
    for nome, (n_par, fn, coef) in decs.items():
        df = erro_retorno(s, fn, antes)
        por_traj.append(df.assign(conjunto=conjunto, nivel=nivel, ponto=ponto, decodificador=nome))
        out["decodificadores"][nome] = {"parametros": n_par, "coeficientes": [float(x) for x in coef], **resumo_erro(df)}
    out["instantaneo"], _ = tabela_faixas(s, ganho, antes)
    if ponto == "t2":                              # conferência com o Mac, sem as sementes finais da H2
        g_mac = json.loads((h.pasta_nivel(conjunto, nivel) / "ganho.json").read_text(encoding="utf-8"))["ganho"]
        conf = {"ganho_aqui": ganho, "ganho_mac": g_mac, "dif_rel_ganho": ganho / g_mac - 1}
        if "portao_h2" in lote:
            mac = json.loads((h.SAIDA / "portao" / "portao.json").read_text(encoding="utf-8"))["por_conjunto"][conjunto]["niveis"][nivel]
            e = float(erro_retorno(lote["portao_h2"], decs["ganho_unico|inst"][1], antes)["erro"].mean())
            conf.update({"erro_portao_aqui": e, "erro_portao_mac": mac["erro_retorno"], "dif_rel_erro": e / mac["erro_retorno"] - 1})
        out["conferencia_mac"] = conf
    # voo reto em regime: viés de direção e ganho por rumo (perfil de missão)
    c = CFG["voo_reto"]
    vr = simular(circ, p, voos_retos(cfg, c["rapidez"], c["theta_graus"]), cfg, c["duracao_s"])
    fim = vr["t"] >= c["duracao_s"] - c["janela_s"]
    reto = pd.DataFrame(vr["chaves"], columns=["H", "theta", "rapidez"]).assign(conjunto=conjunto, nivel=nivel, ponto=ponto)
    out["voo_reto"] = {}
    vm = vr["v_mundo"][fim].mean(axis=0)
    # erro em regime, em m por 100 m: num voo reto o viés não se cancela, e o erro de retorno é |v_decodificado/v − 1|
    # 1 ganho calibrado no próprio cruzeiro (frontal, rapidez 1, média dos rumos): otimista, separa rapidez comprimida de viés por rumo
    cr = (reto["theta"] == 0).to_numpy() & (reto["rapidez"] == 1.0).to_numpy()
    g_cr = _ls([vr["z"][fim].mean(axis=0)[cr]], vm[cr])[0]
    decs["ganho_unico|cruzeiro"] = (1, lambda s: g_cr * s["z"], [g_cr])
    for nome in ("ganho_unico|ret", "ganho_unico|cruzeiro", "hibrido_direcao_CX_rapidez_sensor", "hibrido_corrigido_por_rumo"):
        q = decs[nome][1](vr)[fim].mean(axis=0) / vm
        reto[f"erro|{nome}"], reto[f"direcao|{nome}"], reto[f"ganho|{nome}"] = np.abs(q - 1) * 100, np.degrees(np.angle(q)), np.abs(q)
        out["voo_reto"][nome] = {}
        for th in c["theta_graus"]:
            x = reto[(reto["theta"] == th) & (reto["rapidez"] == 1.0)]
            e_, d_ = x[f"erro|{nome}"], x[f"direcao|{nome}"].abs()
            out["voo_reto"][nome][str(th)] = {"erro_medio": float(e_.mean()), "erro_max": float(e_.max()), "direcao_abs_media": float(d_.mean()),
                                              "direcao_abs_max": float(d_.max()), "fracao_rumos_no_orcamento": float((e_ <= CFG["limite_m_por_100m"]).mean())}
    return {"json": out, "traj": pd.concat(por_traj), "reto": reto}


def orcamento() -> dict:
    """Quanto erro cabe em R: (d·ε)² + (d·δ)² <= R², para viés persistente (voo reto) e para erro aleatório com probabilidade P."""
    m = yaml.safe_load((RAIZ / "config" / "h3.yaml").read_text(encoding="utf-8"))["decisoes_autor"]["1_perfil_missao"]
    o, R, v = CFG["orcamento"], m["raio_recuperacao_R_m"], m["velocidade_cruzeiro_m_s"]
    k = np.sqrt(-2 * np.log(1 - o["probabilidade"]))          # raio de Rayleigh: P(|erro| <= k·σ), mesmo σ nos dois eixos
    out = {}
    for dist in m["distancias_m"]:
        rho, T = R / dist, dist / v
        out[str(dist)] = {
            "tempo_s": T, "limite_m_por_100m": 100 * rho,
            "direcao_max_graus_se_distancia_perfeita": float(np.degrees(2 * np.arcsin(rho / 2))),
            "distancia_max_pct_se_direcao_perfeita": 100 * rho,
            "divisao_igual": {"direcao_graus": float(np.degrees(rho / np.sqrt(2))), "distancia_pct": float(100 * rho / np.sqrt(2))},
            "gaussiano_P95": {"direcao_dp_graus": float(np.degrees(rho / k)), "distancia_dp_pct": float(100 * rho / k)},
            "distancia_max_pct_dado_erro_direcao": {str(g): (float(100 * (np.cos(np.radians(g)) - np.sqrt(np.cos(np.radians(g)) ** 2 - 1 + rho ** 2)) - 100) * -1
                                                             if rho >= np.sin(np.radians(g)) else None) for g in (1, 2, 5, 7, 11)},
            "beenav": {"dp_distancia_m": o["beenav_sigma_d_m"] * np.sqrt(dist),
                       # rumo = passeio aleatório com var = t·σ_ψ²: desvio lateral no fim = v·σ_ψ·sqrt(T³/3)
                       "dp_lateral_sem_bussola_m": float(v * np.radians(o["beenav_sigma_psi_graus"]) * np.sqrt(T ** 3 / 3))}}
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--processos", type=int, default=3)
    a = ap.parse_args()
    SAIDA.mkdir(parents=True, exist_ok=True)
    inicio = datetime.now(timezone.utc)
    tarefas = [(c, n, q) for q in reversed(CFG["pontos_operacao"]) for c in CFG["conjuntos"] for n in CFG["niveis"]]
    with ProcessPoolExecutor(max_workers=a.processos) as ex:
        futuros = {ex.submit(rodar, t): t for t in tarefas}
        feitos = {}
        for f in as_completed(futuros):
            feitos[futuros[f]] = f.result()
            print(*futuros[f], "ok", round((datetime.now(timezone.utc) - inicio).total_seconds()), "s", flush=True)
    res = [feitos[t] for t in tarefas]
    pd.concat([r["traj"] for r in res]).to_csv(SAIDA / "por_trajetoria.csv", index=False)
    pd.concat([r["reto"] for r in res]).to_csv(SAIDA / "voo_reto.csv", index=False)
    entradas_ = [ARQ, h.ARQ_CFG, RAIZ / "config" / "h3.yaml", RAIZ / "config" / "etapa3.yaml", RAIZ / "config" / "simulador.yaml", h.SAIDA / "portao" / "portao.json"]
    for c in CFG["conjuntos"]:
        cfg = h.config_conjunto(c)
        entradas_ += [RAIZ / "config" / f"{c}.yaml", RAIZ / "data" / "processed" / cfg["circuito"] / "arestas.csv",
                     RAIZ / "data" / "processed" / cfg["pasta_fases"] / "fases_fb.csv",
                     h.arquivo_t2(c, "D"), h.arquivo_t2(c, "B"), h.pasta_nivel(c, "A") / "calibracao_t2.json"]
    meta = {"gerado_em": inicio.isoformat(), "duracao_s": (datetime.now(timezone.utc) - inicio).total_seconds(), "commit_git": commit_git(),
            "plataforma": {"sistema": platform.platform(), "processador": platform.processor(), "python": platform.python_version(),
                           "numpy": np.__version__, "scipy": scipy.__version__, "omp": os.environ.get("OMP_NUM_THREADS")},
            "config": CFG, "sha256": {str(f.relative_to(RAIZ)): hashlib.sha256(f.read_bytes()).hexdigest() for f in entradas_ + [Path(__file__)]}}
    (SAIDA / "diagnostico.json").write_text(json.dumps({"metadados": meta, "orcamento": orcamento(), "resultados": [r["json"] for r in res]},
                                                       indent=1, ensure_ascii=False, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
