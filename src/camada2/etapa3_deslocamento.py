"""Etapa 3: soma de vetores PFN -> hΔB (config/etapa3.yaml).

Nesta versão: controle positivo de fasores ideais, validação da leitura no hΔB e a ANÁLISE ESTÁTICA
(réplica de Lu et al. 2022, sem parâmetros livres) para conectoma, controle e nulos do subcircuito.
O protocolo dinâmico (trajetórias, condições V/N/E, calibração e portão) vem depois.

Uso (na raiz do projeto):  python src/camada2/etapa3_deslocamento.py --estatica
"""

import argparse
import copy
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

import circuito as cc
import etapa3_entradas as e3
import protocolos as pr

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = e3.CONFIG
SAIDA = RAIZ / "resultados" / "camada2" / "etapa3"
PASTA_NULOS = cc.PROCESSED / CONFIG["circuito"] / "nulos_deslocamento"


def _vm(d_graus, largura):
    kappa = 1.0 / np.radians(largura) ** 2
    return np.exp(kappa * (np.cos(np.radians(d_graus)) - 1.0))


def fasores_ideais(circ: cc.Circuito, cfg: dict = CONFIG) -> cc.Circuito:
    """Cópia do circuito com o bloco PFN -> hΔB trocado pela soma de vetores ideal (mesmo total por hΔB)."""
    c = copy.deepcopy(circ)
    n = c.neuronios
    i_h = c.indices(cfg["leitura"])
    i_p = np.flatnonzero(n["tipo"].isin(cfg["controle_positivo"]["deslocamento_graus"]).to_numpy())
    desl = np.array([cfg["controle_positivo"]["deslocamento_graus"][t][l] * cfg["sigma_lateral"]
                     for t, l in zip(n["tipo"].to_numpy()[i_p], n["side"].to_numpy()[i_p])])
    alvo = n["fase"].to_numpy()[i_p] + desl                      # fase pelo axônio que cada PFN "deveria" atingir
    B = c.base.tolil()
    total = np.asarray(abs(c.base[i_h][:, i_p]).sum(axis=1)).ravel()   # total por hΔB no conectoma
    W = _vm(n["fase"].to_numpy()[i_h][:, None] - alvo[None, :], cfg["controle_positivo"]["largura_graus"])
    W *= (total / W.sum(axis=1))[:, None]
    if cfg["controle_positivo"].get("equalizar_populacoes"):
        # soma de fasores correta (Lyu 2022): cada população (tipo x lado) com o MESMO peso total; sem isso os
        # 40 PFNd pesam o dobro dos 21 PFNv e a soma pende para a frente
        pop = n["tipo"].to_numpy()[i_p] + "|" + n["side"].astype(str).to_numpy()[i_p]
        alvo_pop = W.sum() / len(np.unique(pop))
        for g in np.unique(pop):
            W[:, pop == g] *= alvo_pop / W[:, pop == g].sum()
    for a, i in enumerate(i_h):
        for b_, j in enumerate(i_p):
            B[i, j] = W[a, b_]
    c.base = B.tocsr()
    c.origem = dict(c.origem, circuito=c.origem["circuito"] + " | controle positivo: fasores ideais PFN->hΔB")
    return c


def eixos_pfn(circ: cc.Circuito, cfg: dict = CONFIG) -> tuple[np.ndarray, np.ndarray]:
    n = circ.neuronios
    i_p = np.flatnonzero(n["tipo"].isin(cfg["velocidade"]["eixos_pfn_graus"]).to_numpy())
    ang = np.array([cfg["velocidade"]["eixos_pfn_graus"][t][l] for t, l in zip(n["tipo"].to_numpy()[i_p], n["side"].to_numpy()[i_p])])
    return i_p, ang


def validar_leitura(circ: cc.Circuito, cfg: dict = CONFIG) -> dict:
    idx = circ.indices(cfg["leitura"])
    fase = np.radians(circ.neuronios["fase"].to_numpy()[idx])
    alvos = np.arange(0.0, 360.0, cfg["validacao_leitura"]["passo_graus"])
    out = {}
    for larg in cfg["validacao_leitura"]["larguras_graus"]:
        R = np.zeros((len(alvos), circ.n))
        R[:, idx] = _vm(np.degrees(fase)[None, :] - alvos[:, None], larg)
        e = pr.diferenca_angular(pr.ler_pico(circ, R, idx)[0], alvos)
        out[str(larg)] = {"erro_max_graus": float(np.abs(e).max()), "erro_rms_graus": float(np.sqrt((e ** 2).mean()))}
    return out


def analise_estatica(circ: cc.Circuito, cfg: dict = CONFIG) -> dict:
    a = cfg["analise_estatica"]
    i_p, eixo = eixos_pfn(circ, cfg)
    fase_p = circ.neuronios["fase"].to_numpy()[i_p]
    i_h = circ.indices(cfg["leitura"])
    W = circ.base[i_h][:, i_p].toarray()
    Hs = np.arange(0.0, 360.0, a["H_passo_graus"])
    linhas = []
    for th in a["theta_graus"]:
        ganho = np.maximum(0.0, np.cos(np.radians(th - eixo)))          # v·eixo com rapidez 1
        for H in Hs:
            r_pfn = ganho * (1 + np.cos(np.radians(H - fase_p))) / 2
            x = np.zeros((1, circ.n))
            x[0, i_h] = W @ r_pfn
            f, amp = pr.ler_pico(circ, x, i_h)
            D = H + cfg["sigma_lateral"] * th
            linhas.append({"theta": th, "H": H, "erro": float(abs(pr.diferenca_angular(f[0], D))), "amplitude": float(amp[0])})
    df = pd.DataFrame(linhas)
    disc = df[df["theta"].abs() >= a["discriminantes_abs_min_graus"]]
    frente = df[df["theta"].abs() < a["discriminantes_abs_min_graus"]]
    return {"erro_discriminantes_graus": float(disc["erro"].mean()), "erro_frente_graus": float(frente["erro"].mean()),
            "erro_por_theta": df.groupby("theta")["erro"].mean().round(2).to_dict(),
            "referencia_copiar_direcao_graus": float(disc["theta"].abs().map(lambda t: min(t, 360 - t)).mean())}


def estatica() -> None:
    SAIDA.mkdir(parents=True, exist_ok=True)
    con = e3.carregar()
    modelos = [("conectoma", "conectoma", con), ("controle_fasores_ideais", "controle", fasores_ideais(con))]
    for fam in sorted(p.name for p in PASTA_NULOS.iterdir() if p.is_dir()):
        for sem in sorted((PASTA_NULOS / fam).glob("semente_*"), key=lambda q: int(q.name.split("_")[1])):
            modelos.append((f"{fam}/{sem.name}", fam, e3.carregar(arestas_csv=sem / "arestas.csv")))
    linhas = []
    for nome, fam, circ in modelos:
        r = analise_estatica(circ)
        linhas.append({"modelo": nome, "familia": fam, **{k: v for k, v in r.items() if k != "erro_por_theta"}})
        if fam in ("conectoma", "controle"):
            print(nome, {k: v for k, v in r.items()})
    df = pd.DataFrame(linhas)
    df.to_csv(SAIDA / "estatica.csv", index=False)
    resumo = df.groupby("familia")[["erro_discriminantes_graus", "erro_frente_graus"]].agg(["median", "min", "max"]).round(1)
    print(resumo.to_string())
    v_con = float(df.loc[df["modelo"] == "conectoma", "erro_discriminantes_graus"].iloc[0])
    comp = {fam: {"fracao_nulos_com_erro_menor_ou_igual": float((g["erro_discriminantes_graus"] <= v_con).mean()), "n": int(len(g))}
            for fam, g in df[~df["familia"].isin(["conectoma", "controle"])].groupby("familia")}
    print("conectoma: erro discriminantes", round(v_con, 1), "| fração de nulos com erro <= conectoma:", comp)
    (SAIDA / "estatica.json").write_text(json.dumps(
        {"gerado_em": datetime.now(timezone.utc).isoformat(), "config": CONFIG, "validacao_leitura": validar_leitura(con),
         "comparacao": comp, "por_modelo": linhas}, indent=2, ensure_ascii=False, default=float), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--estatica", action="store_true")
    args = ap.parse_args()
    if args.estatica:
        estatica()


if __name__ == "__main__":
    main()
