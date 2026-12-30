"""Camada 2, etapa 2: avalia um modelo do anel da bússola (persistência P1 e rotação P2).

Gera em resultados/camada2/etapa2/{modelo}/{conjunto}/:
  metricas.json   — validação da leitura/pista, P1 e P2 (resumo e por ângulo/omega), escore
  exemplo.npz     — traços de um ângulo de P1 (taxas, fase e força do pico)
  p1_exemplo.png/pdf, p2_rotacao.png/pdf
  metadados.json  — parâmetros, configurações, origem do circuito (checksums), commit do git

Modelos: "conectoma" (config/etapa2.yaml -> circuito) e "controle" (anel idealizado).
Parâmetros: config/etapa2.yaml -> parametros, sobrescritos por --param nome=valor.

Uso (na raiz do projeto):
  python src/camada2/etapa2_bussola.py --modelo controle --conjunto avaliacao --param g_exc=20 --param g_inh=20
"""

import argparse
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import yaml

import circuito as cc
import controle_positivo as cp
import protocolos as pr
from modelo_taxa import CONFIG as CONFIG_SIM

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((RAIZ / "config" / "etapa2.yaml").read_text(encoding="utf-8"))
RESULTADOS = RAIZ / "resultados" / "camada2" / "etapa2"


def carregar_modelo(nome: str, arestas_csv: Path | None = None) -> cc.Circuito:
    if nome == "controle":
        return cp.construir()
    return cc.carregar(CONFIG["circuito"], CONFIG["tipos"], arestas_csv=arestas_csv,
                       camadas_entrada=CONFIG["camadas_entrada"])


def avaliar(circ: cc.Circuito, p: dict, nome_conjunto: str, sempre_p2: bool = False) -> dict:
    cfg = pr.conjunto(CONFIG, nome_conjunto)
    out = {"conjunto": nome_conjunto, "validacao": pr.validar_leitura_e_pista(circ, cfg)}
    p1 = pr.persistencia(circ, p, cfg)
    out["p1"] = {"resumo": p1["resumo"], "por_angulo": p1["por_angulo"]}
    out["_exemplo_p1"] = p1["exemplo"]
    if sempre_p2 or p1["resumo"]["fracao_angulos_manteve"] > 0:
        p2 = pr.rotacao(circ, p, cfg)
        out["p2"] = {"resumo": p2["resumo"], "por_omega": p2["por_omega"]}
    else:
        out["p2"] = None  # sem pico mantido não há o que girar (objetivo, item 2)
    out["escore"] = list(escore(out))
    return out


def escore(aval: dict) -> tuple:
    """Objetivo lexicográfico congelado em config/etapa2.yaml -> calibracao.objetivo (maior é melhor)."""
    r1 = aval["p1"]["resumo"]
    p2 = aval["p2"]
    termo2 = 0.0   # só conta com resposta angular VÁLIDA (sentido, magnitude, deriva em omega=0)
    if p2 is not None and p2["resumo"]["resposta_valida"] and np.isfinite(p2["resumo"]["r2_linear"]):
        termo2 = p2["resumo"]["fracao_omegas_manteve_pico"] * max(p2["resumo"]["r2_linear"], 0.0)
    deriva = r1["deriva_mediana_abs_graus_por_s"]
    return (r1["fracao_angulos_manteve"], termo2, -deriva if np.isfinite(deriva) else -np.inf)


def commit_git() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=RAIZ, capture_output=True, text=True, check=True).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "indisponível"


def figuras(circ: cc.Circuito, aval: dict, destino: Path, titulo: str) -> None:
    ex = aval["_exemplo_p1"]
    idx = circ.indices(CONFIG["leitura"])
    fase_emb = (circ.neuronios["fase"].to_numpy()[idx] + 180.0) % 360.0 - 180.0   # mesma escala da leitura
    ordem = idx[np.argsort(fase_emb)]
    fig, axs = plt.subplots(2, 1, figsize=(9, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    im = axs[0].imshow(ex["r"][:, ordem].T, aspect="auto", origin="lower", cmap="Greys", vmin=0, vmax=CONFIG_SIM["taxa_max"],
                       extent=[ex["t"][0], ex["t"][-1], -0.5, len(ordem) - 0.5])
    fases = np.sort(fase_emb)
    pos = np.interp(((ex["fase"] + 180) % 360) - 180, fases, np.arange(len(fases)))
    axs[0].plot(ex["t"], pos, ".", ms=1.5, color="#eb6834", label="fase lida")
    axs[0].axvspan(ex["t_on"], ex["t_off"], color="#2a78d6", alpha=0.12, label="pista")
    axs[0].set(ylabel="EPG (ordenados pela fase)", title=f"{titulo} — P1, pista em {ex['angulo']}°")
    axs[0].legend(loc="upper right", frameon=False, fontsize=8)
    fig.colorbar(im, ax=axs[0], label="taxa", pad=0.01)
    axs[1].plot(ex["t"], ex["forca"], color="#2a78d6")
    axs[1].axhline(CONFIG["persistencia"]["amplitude_min_pico"], color="#52514e", ls="--", lw=0.8)
    axs[1].set(xlabel="tempo (s)", ylabel="força do pico")
    fig.tight_layout()
    for fmt in ("png", "pdf"):
        fig.savefig(destino / f"p1_exemplo.{fmt}", dpi=200, bbox_inches="tight")
    plt.close(fig)

    if aval["p2"] is None:
        return
    po = aval["p2"]["por_omega"]
    fig, ax = plt.subplots(figsize=(5, 4))
    om = np.array([x["omega"] for x in po])
    vel = np.array([x["velocidade_graus_por_s"] for x in po])
    ok = np.array([x["manteve_pico"] for x in po])
    ax.plot(om[ok], vel[ok], "o", color="#2a78d6", label="pico mantido")
    ax.plot(om[~ok], np.zeros((~ok).sum()), "x", color="#eb6834", label="falha de manutenção")
    r = aval["p2"]["resumo"]
    if np.isfinite(r["ganho_graus_por_s_por_omega"]):
        x = np.linspace(om.min(), om.max(), 50)
        ax.plot(x, r["ganho_graus_por_s_por_omega"] * x + r["vies_graus_por_s"], color="#52514e", lw=0.8)
    ax.set(xlabel="omega (entrada nos PEN)", ylabel="velocidade do pico (°/s)",
           title=f"P2: ganho {r['ganho_graus_por_s_por_omega']:.2f}, R² {r['r2_linear']:.2f}")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    for fmt in ("png", "pdf"):
        fig.savefig(destino / f"p2_rotacao.{fmt}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def salvar(nome_modelo: str, circ: cc.Circuito, p: dict, aval: dict, raiz: Path = RESULTADOS) -> Path:
    destino = raiz / nome_modelo / aval["conjunto"]
    destino.mkdir(parents=True, exist_ok=True)
    ex = aval.pop("_exemplo_p1")
    np.savez_compressed(destino / "exemplo.npz", t=ex["t"], r=ex["r"], fase=ex["fase"], forca=ex["forca"],
                        root_id=circ.neuronios["root_id"].to_numpy())
    (destino / "metricas.json").write_text(json.dumps(aval, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    meta = {"gerado_em": datetime.now(timezone.utc).isoformat(), "modelo": nome_modelo, "parametros": p,
            "commit_git": commit_git(), "config_etapa2": CONFIG, "config_simulador": CONFIG_SIM,
            "origem_circuito": circ.origem}
    (destino / "metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    aval["_exemplo_p1"] = ex
    figuras(circ, aval, destino, nome_modelo)
    aval.pop("_exemplo_p1")
    return destino


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--modelo", choices=["conectoma", "controle"], required=True)
    ap.add_argument("--conjunto", choices=["calibracao", "avaliacao"], required=True)
    ap.add_argument("--param", action="append", default=[], help="sobrescreve parâmetro: nome=valor")
    args = ap.parse_args()
    p = dict(CONFIG["parametros"])
    for kv in args.param:
        k, v = kv.split("=", 1)
        if k not in p:
            raise SystemExit(f"parâmetro desconhecido: {k} (válidos: {sorted(p)})")
        p[k] = float(v)
    circ = carregar_modelo(args.modelo)
    aval = avaliar(circ, p, args.conjunto, sempre_p2=True)
    destino = salvar(args.modelo, circ, p, aval)
    r1 = aval["p1"]["resumo"]
    print(f"{args.modelo} [{args.conjunto}] P1: manteve {r1['fracao_angulos_manteve']:.0%} dos ângulos, "
          f"deriva mediana {r1['deriva_mediana_abs_graus_por_s']:.2f} °/s")
    r2 = aval["p2"]["resumo"]
    print(f"  P2: ganho {r2['ganho_graus_por_s_por_omega']:.2f} °/s por omega, R² {r2['r2_linear']:.3f}, "
          f"pico mantido em {r2['fracao_omegas_manteve_pico']:.0%} dos omegas")
    print(f"  escore {tuple(round(x, 3) for x in aval['escore'])} -> {destino}")


if __name__ == "__main__":
    main()
