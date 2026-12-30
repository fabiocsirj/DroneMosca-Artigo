"""P3 — "seguir a pista" no anel da bússola (config/p3_seguir_pista.yaml).

Uma pista fraca acompanha uma trajetória de direção H(t). Condições (config -> condicoes): pista
contínua, com lacunas ou só no início; entrada angular ausente, coerente ou invertida. Mede-se o
erro entre a fase lida nos EPG e H(t). Métrica principal (nas lacunas):
    benefício direcional = min(erro_L0 - erro_L+, erro_L- - erro_L+)
Seleção dos parâmetros de cada modelo: só candidatos ELEGÍVEIS (pico disponível e acompanhamento
razoável em L+ em todas as trajetórias de calibração); entre eles, o maior benefício.

Todas as condições e trajetórias de um candidato rodam juntas (modelo_taxa.simular_lote), com
entradas pré-calculadas (trajetória, pista e entrada angular vetorizadas).

Modos:
  --portao                 calibra o CONTROLE POSITIVO em cada amplitude e avalia nas trajetórias de
                           VALIDAÇÃO DO DESENHO (escolha da amplitude antes de congelar)
Saídas em resultados/camada2/p3/.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.special import i0e

import calibracao
import etapa2_bussola as e2
import protocolos as pr
from modelo_taxa import CONFIG as CONFIG_SIM, simular_lote

RAIZ = Path(__file__).resolve().parents[2]
CONFIG = yaml.safe_load((RAIZ / "config" / "p3_seguir_pista.yaml").read_text(encoding="utf-8"))
SAIDA = RAIZ / "resultados" / "camada2" / "p3"
CONJUNTOS = {"calibracao": "sementes_calibracao", "validacao_desenho": "sementes_validacao_desenho",
             "avaliacao_final": "sementes_avaliacao_final"}


def trajetoria(semente: int, cfg: dict = CONFIG) -> tuple:
    """Funções H(t) e omega(t) (graus, graus/s), aceitam escalar ou vetor de tempos. omega é feito de
    trechos de valor ~constante (sentido sorteado) com rampas lineares; H = H0 + integral de omega.
    Antes de cfg["antes_s"] a direção fica parada em H0."""
    c = cfg["trajetorias"]
    rng = np.random.default_rng(semente)
    h0 = rng.uniform(-180.0, 180.0)
    t0, dur, rampa = c["antes_s"], c["duracao_s"], c["rampa_s"]
    # trechos: (início relativo, valor de omega)
    inicios, valores, tr = [], [], 0.0
    while tr < dur:
        inicios.append(tr)
        valores.append(rng.choice([-1.0, 1.0]) * rng.uniform(c["omega_abs_graus_por_s"]["min"], c["omega_abs_graus_por_s"]["max"]))
        tr += rng.uniform(c["trecho_s"]["min"], c["trecho_s"]["max"])
    inicios, valores = np.array(inicios), np.array(valores)
    grade = np.arange(0.0, t0 + dur + 0.002, 0.0005)
    rel = grade - t0
    k = np.clip(np.searchsorted(inicios, rel, side="right") - 1, 0, len(valores) - 1)
    anterior = np.where(k > 0, valores[np.maximum(k - 1, 0)], 0.0)
    frac = np.clip((rel - inicios[k]) / rampa, 0.0, 1.0)          # rampa linear no começo de cada trecho
    w_grade = np.where(rel >= 0, anterior + (valores[k] - anterior) * frac, 0.0)
    h_grade = h0 + np.concatenate([[0.0], np.cumsum((w_grade[1:] + w_grade[:-1]) / 2 * np.diff(grade))])

    def H(t):
        v = np.interp(np.asarray(t, dtype=float), grade, h_grade)
        return float(v) if np.ndim(t) == 0 else v

    def omega(t):
        v = np.interp(np.asarray(t, dtype=float), grade, w_grade)
        return float(v) if np.ndim(t) == 0 else v
    return H, omega


def _pista_vetorizada(fases_cue: np.ndarray, angulos: np.ndarray, cp: dict) -> np.ndarray:
    """[tempo, neurônio da pista]: mesma forma de protocolos.vetor_pista, para vários ângulos."""
    kappa = 1.0 / np.radians(cp["largura_graus"]) ** 2
    d = np.radians(pr.diferenca_angular(fases_cue[None, :], angulos[:, None]))
    v = cp["amplitude"] * np.exp(kappa * (np.cos(d) - 1.0))
    if cp["soma_constante"]:
        v *= cp["amplitude"] * len(fases_cue) * i0e(kappa) / v.sum(axis=1, keepdims=True)
    return v.astype(np.float32)


def avaliar(circ, p: dict, conjunto: str, amplitude: float, condicoes: list | None = None, cfg: dict = CONFIG) -> dict:
    if conjunto == "avaliacao_final" and not cfg["congelado"]["data"]:
        raise RuntimeError("as trajetórias da avaliação final só podem ser usadas depois do congelamento")
    cfg_e2 = e2.CONFIG
    sementes = cfg["trajetorias"][CONJUNTOS[conjunto]]
    conds = condicoes or (cfg["condicoes_calibracao"] if conjunto == "calibracao" else list(cfg["condicoes"]))
    t0, dur = cfg["trajetorias"]["antes_s"], cfg["trajetorias"]["duracao_s"]
    dt = CONFIG_SIM["dt_s"]
    ts = np.arange(int(round((t0 + dur) / dt))) * dt
    cp = dict(cfg_e2["pista"], amplitude=amplitude)
    idx_cue = circ.indices(cp["tipos"])
    fases_cue = circ.neuronios["fase"].to_numpy()[idx_cue]
    idx_pen = circ.indices(cfg_e2["rotacao"]["tipos_pen"])
    s_dir = np.where(circ.neuronios["lado_pb"].to_numpy()[idx_pen] == "right", 1.0, -1.0)   # + gira p/ ângulos positivos
    lacuna = np.zeros(len(ts), dtype=bool)
    for a, b in cfg["pista"]["lacunas_s"]:
        lacuna |= (ts >= t0 + a) & (ts < t0 + b)

    lote, cue, pista_on, w_in, alvos = [], [], [], [], {}
    for s in sementes:
        H, omega = trajetoria(s, cfg)
        Hs, ws = H(ts), omega(ts)
        alvos[s] = Hs
        pista_s = _pista_vetorizada(fases_cue, Hs, cp)
        for c in conds:
            spec = cfg["condicoes"][c]
            on = {"continua": np.ones(len(ts), bool), "lacunas": ~lacuna, "so_antes": ts < t0}[spec["pista"]]
            lote.append((s, c))
            cue.append(pista_s)
            pista_on.append(on)
            w_in.append(float(spec["omega"]) * p["ganho_pen"] * ws / cfg["omega_ref_graus_por_s"])
    cue, pista_on, w_in = np.stack(cue), np.stack(pista_on), np.stack(w_in)
    B = len(lote)
    base = np.tile(pr.tonica(circ, p), (B, 1))
    fundo = {k: (lambda t, f=f: np.tile(f(t), (B, 1))) for k, f in pr.fundo_entradas(circ, p).items()}

    def entrada(t):
        k = min(int(round(t / dt)), len(ts) - 1)
        I = base.copy()
        I[:, idx_cue] += cue[:, k, :] * pista_on[:, k][:, None]
        I[:, idx_pen] += w_in[:, k][:, None] * s_dir[None, :]
        return I
    res = simular_lote(circ, p["g_exc"], p["g_inh"], t0 + dur, entrada, B, fundo)

    idx_l = circ.indices(cfg_e2["leitura"])
    k_grav = np.minimum(np.round(res.t / dt).astype(int), len(ts) - 1)
    linhas = []
    for j, (s, c) in enumerate(lote):
        r = res.r[:, j, :]
        fase, forca = pr.ler_pico(circ, r, idx_l)
        valido = pr.pico_valido(forca, pr.fracao_ativa(r[:, idx_l]), cfg_e2["persistencia"])
        dif = np.abs(pr.diferenca_angular(fase, alvos[s][k_grav]))
        erro = np.where(valido, dif, cfg["erro_sem_pico_graus"])
        spec = cfg["condicoes"][c]
        janela = lacuna[k_grav] if spec["janela"] == "lacunas" else res.t >= t0 + cfg["assentar_s"]
        linhas.append({"semente": s, "condicao": c, "erro_medio_graus": float(erro[janela].mean()),
                       "fracao_valido": float(valido[janela].mean()),
                       "erro_nos_validos_graus": float(dif[janela & valido].mean()) if (janela & valido).any() else float("nan")})
    return resumir(pd.DataFrame(linhas), conjunto, amplitude, cfg)


def resumir(df: pd.DataFrame, conjunto: str, amplitude: float, cfg: dict = CONFIG) -> dict:
    E = df.pivot(index="semente", columns="condicao", values="erro_medio_graus")
    V = df.pivot(index="semente", columns="condicao", values="fracao_valido")
    benef = np.minimum(E["L0"] - E["L+"], E["L-"] - E["L+"])
    sel = cfg["selecao"]
    elegivel = bool((V["L+"] >= sel["fracao_valido_Lmais_min"]).all() and E["L+"].mean() <= sel["erro_Lmais_max_graus"])
    resumo = {"elegivel": elegivel, "beneficio_direcional_graus": float(benef.mean()),
              "beneficio_positivo_trajetorias": int((benef > 0).sum()), "n_trajetorias": int(len(benef)),
              "lacunas_vs_sem_entrada_graus": float((E["L0"] - E["L+"]).mean()),
              "lacunas_vs_invertida_graus": float((E["L-"] - E["L+"]).mean()),
              **{f"erro_{k}": float(E[k].mean()) for k in E.columns},
              **{f"valido_min_{k}": float(V[k].min()) for k in V.columns}}
    if {"A", "B", "C"} <= set(E.columns):
        resumo["beneficio_continua_graus"] = float(np.minimum(E["A"] - E["B"], E["C"] - E["B"]).mean())
    if {"I0", "I+"} <= set(E.columns):
        resumo["integracao_pura_I0_menos_Imais_graus"] = float((E["I0"] - E["I+"]).mean())
    return {"conjunto": conjunto, "amplitude_pista": amplitude, "resumo": resumo,
            "por_trajetoria": df.to_dict("records"),
            "escore": [float(elegivel), resumo["beneficio_direcional_graus"], -resumo["erro_L+"]]}


def _ordenar(avaliados: list, chave) -> list:
    return [c for _, c in sorted(avaliados, key=chave)]


def _chave_escore(x):
    return (tuple(-v for v in x[0]["escore"]), x[1]["indice"])


def _chave_qualidade(x):
    return (-x[0]["resumo"]["valido_min_L+"], x[0]["resumo"]["erro_L+"], x[1]["indice"])


def calibrar(circ, amplitude: float, cfg: dict = CONFIG, rotulo: str = "") -> tuple:
    """Etapa 1 (candidatos da etapa 2) + etapa 2 (refino em volta de centros por escore e por qualidade).
    Devolve (melhor candidato ou None se nenhum elegível, linhas de todos os avaliados)."""
    avaliados, linhas = [], []   # avaliados: (resultado, candidato)

    def rodar(lista, etapa):
        for k, cand in enumerate(lista):
            a = avaliar(circ, cand, "calibracao", amplitude, cfg=cfg)
            avaliados.append((a, cand))
            linhas.append({"etapa": etapa, "indice": cand["indice"], "estrato": cand["estrato"], **a["resumo"]})
            if (k + 1) % 50 == 0:
                print(f"  [{rotulo}] {etapa}: {k + 1}/{len(lista)}", flush=True)

    rodar(calibracao.amostrar_candidatos(e2.CONFIG), "aleatoria")
    k = cfg["busca"]["refino"]["top_k"]
    centros, vistos = [], set()
    # metade dos centros pelo escore, o resto pela qualidade do acompanhamento, sem repetir
    for lista, limite in ((_ordenar(avaliados, _chave_escore), k // 2), (_ordenar(avaliados, _chave_qualidade), k)):
        for c in lista:
            if len(centros) >= limite:
                break
            if c["indice"] not in vistos:
                centros.append(c)
                vistos.add(c["indice"])
    rodar(calibracao.refinar(centros, e2.CONFIG["calibracao"]["espaco"], cfg["busca"]["refino"]), "refino")
    elegiveis = [(a, c) for a, c in avaliados if a["resumo"]["elegivel"]]
    if not elegiveis:
        return None, linhas
    return _ordenar(elegiveis, _chave_escore)[0], linhas


def criterio_portao(r: dict, cfg: dict = CONFIG) -> dict:
    g = cfg["portao"]
    chk = {"beneficio": r["beneficio_direcional_graus"] >= g["beneficio_min_controle_graus"],
           "consistencia": r["beneficio_positivo_trajetorias"] >= g["beneficio_positivo_min_trajetorias"],
           "erro_Lmais": r["erro_L+"] <= g["erro_max_Lmais_controle_graus"],
           "validade_Lmais": r["valido_min_L+"] >= g["validade_min"],
           "prontidao_A": r["valido_min_A"] >= g["validade_min"],
           "prontidao_L0": r["valido_min_L0"] >= g["validade_min"]}
    chk["passa"] = all(chk.values())
    return chk


def _portao_uma(amplitude: float) -> dict:
    circ = e2.carregar_modelo("controle")
    cand, linhas = calibrar(circ, amplitude, rotulo=f"controle amp {amplitude}")
    pd.DataFrame(linhas).to_csv(SAIDA / f"portao3_calibracao_amp{amplitude}.csv", index=False)
    n_eleg = int(sum(l["elegivel"] for l in linhas))
    if cand is None:
        return {"amplitude": amplitude, "sem_candidato_elegivel": True, "criterio_passa": False,
                "n_elegiveis_calibracao": n_eleg}
    a = avaliar(circ, cand, "validacao_desenho", amplitude)
    chk = criterio_portao(a["resumo"])
    return {"amplitude": amplitude, "sem_candidato_elegivel": False, "indice_melhor": cand["indice"],
            "origem_melhor": cand.get("origem", "aleatoria"), "n_elegiveis_calibracao": n_eleg,
            "parametros_melhor": {k: cand[k] for k in e2.CONFIG["calibracao"]["espaco"]},
            **a["resumo"], **{f"criterio_{k}": v for k, v in chk.items()}}


def portao(processos: int) -> None:
    SAIDA.mkdir(parents=True, exist_ok=True)
    amps = CONFIG["pista"]["amplitudes_testadas"]
    with ProcessPoolExecutor(max_workers=min(processos, len(amps))) as ex:
        res = sorted((f.result() for f in as_completed([ex.submit(_portao_uma, a) for a in amps])), key=lambda r: r["amplitude"])
    passam = [r["amplitude"] for r in res if r.get("criterio_passa")]
    escolha = min(passam) if passam else None
    (SAIDA / "portao3_controle.json").write_text(json.dumps(
        {"gerado_em": datetime.now(timezone.utc).isoformat(), "commit_git": e2.commit_git(),
         "amplitude_escolhida": escolha, "resultados": res, "config_p3": CONFIG}, indent=2, ensure_ascii=False, default=float),
        encoding="utf-8")
    cols = ["amplitude", "n_elegiveis_calibracao", "beneficio_direcional_graus", "beneficio_positivo_trajetorias",
            "erro_L0", "erro_L+", "erro_L-", "valido_min_L+", "valido_min_A", "valido_min_L0",
            "integracao_pura_I0_menos_Imais_graus", "criterio_passa"]
    print(pd.DataFrame(res).reindex(columns=cols).round(2).to_string(index=False))
    print(f"Amplitude escolhida: {escolha}")


def _comparar_um(modelo: dict) -> dict:
    amp = CONFIG["pista"]["amplitude"]
    circ = e2.carregar_modelo(modelo["tipo"], arestas_csv=modelo["arestas"])
    cand, linhas = calibrar(circ, amp, rotulo=modelo["id"])
    destino = SAIDA / "comparacao" / modelo["id"]
    destino.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(linhas).to_csv(destino / "calibracao.csv", index=False)
    base = {"modelo": modelo["id"], "familia": modelo["familia"],
            "n_elegiveis_calibracao": int(sum(l["elegivel"] for l in linhas))}
    if cand is None:
        (destino / "avaliacao_final.json").write_text(json.dumps({**base, "sem_candidato_elegivel": True}, indent=2), encoding="utf-8")
        return {**base, "sem_candidato_elegivel": True}
    a = avaliar(circ, cand, "avaliacao_final", amp)
    (destino / "avaliacao_final.json").write_text(json.dumps(
        {**base, "parametros": {k: cand[k] for k in e2.CONFIG["calibracao"]["espaco"]}, "origem": cand.get("origem", "aleatoria"),
         **a}, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    return {**base, "sem_candidato_elegivel": False, **a["resumo"]}


def comparar(processos: int) -> None:
    """Calibração com elegibilidade e avaliação FINAL (sementes nunca vistas) para conectoma, nulos do anel
    e controle positivo. Só roda com a P3 congelada."""
    import calibrar_comparar as cc25
    if not CONFIG["congelado"]["data"] or CONFIG["pista"]["amplitude"] is None:
        raise SystemExit("a P3 precisa estar congelada (amplitude e data) antes da comparação")
    modelos = cc25.lista_modelos()
    (SAIDA / "comparacao").mkdir(parents=True, exist_ok=True)
    inicio = datetime.now(timezone.utc)
    res = []
    with ProcessPoolExecutor(max_workers=processos) as ex:
        futuros = {ex.submit(_comparar_um, m): m["id"] for m in modelos}
        for f in as_completed(futuros):
            r = f.result()
            res.append(r)
            print(f"  [{len(res)}/{len(modelos)}] {r['modelo']}: elegíveis {r['n_elegiveis_calibracao']}, "
                  f"benefício final {r.get('beneficio_direcional_graus', float('nan')):.1f}", flush=True)
    df = pd.DataFrame(res).sort_values("modelo")
    df.to_csv(SAIDA / "comparacao" / "resumo.csv", index=False)
    con = df[df["modelo"] == "conectoma"].iloc[0]
    v_con = con.get("beneficio_direcional_graus", np.nan) if not con["sem_candidato_elegivel"] else -np.inf
    comp = {}
    for fam, g in df[~df["familia"].isin(["conectoma", "controle"])].groupby("familia"):
        v = np.where(g["sem_candidato_elegivel"], -np.inf, g.get("beneficio_direcional_graus", np.nan))
        comp[fam] = {"conectoma": float(v_con), "nulos": [float(x) for x in v], "n": int(len(v)),
                     "fracao_nulos_maior_ou_igual": float(np.mean(v >= v_con)),
                     "nulos_sem_candidato": int(g["sem_candidato_elegivel"].sum())}
    (SAIDA / "comparacao" / "resumo.json").write_text(json.dumps(
        {"gerado_em": datetime.now(timezone.utc).isoformat(), "duracao_s": (datetime.now(timezone.utc) - inicio).total_seconds(),
         "commit_git": e2.commit_git(), "config_p3": CONFIG, "comparacao": comp}, indent=2, ensure_ascii=False, default=float),
        encoding="utf-8")
    print(json.dumps(comp, indent=1, default=float))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--portao", action="store_true")
    ap.add_argument("--comparar", action="store_true")
    ap.add_argument("--processos", type=int, default=5)
    args = ap.parse_args()
    if args.portao:
        portao(args.processos)
    if args.comparar:
        comparar(args.processos)


if __name__ == "__main__":
    main()
