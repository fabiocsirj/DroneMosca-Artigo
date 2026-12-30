"""Etapa 3, protocolo DINÂMICO: a fase do hΔB acompanha a direção de deslocamento? (config/etapa3.yaml -> dinamico)

Trajetórias com direção atual H(t) (giros sustentados) e translação do corpo em trechos de direção
theta (referencial do corpo) e rapidez constantes, ou parado. A bússola é ideal (EPG/Delta7 impostos,
etapa3_entradas.bussola_ideal) e a velocidade entra pelas camadas LNO1/LNO2/SpsP (desinibição,
etapa3_entradas.atividade_velocidade). Condições V (velocidade verdadeira), N (sem velocidade) e E
(componente lateral espelhada). Leitura: fase do hΔB pelo axônio; alvo D(t) = H(t) + sigma*theta(t).

Métrica principal: erro em V nos trechos discriminantes (|theta| >= 90°). Benefício = min(erro_N −
erro_V nos discriminantes, erro_E − erro_V nos trechos laterais). Seleção: elegibilidade (validade do
pico em movimento) antes do erro. Mesma lista de candidatos e mesmo ruído de refino para todos.

Modos:
  --portao        calibra o CONTROLE POSITIVO (fasores ideais) e avalia na validação do desenho,
                  com checagem de convergência dt/2
  --comparar      (só depois do congelamento) conectoma, controle e 30 nulos; avaliação final
Saídas em resultados/camada2/etapa3/dinamico/.
"""

import argparse
import copy
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr

import calibracao
import circuito as cc
import compartimentos
import etapa3_deslocamento as e3d
import etapa3_entradas as e3
import p3_seguir_pista as p3
import protocolos as pr
from etapa2_bussola import commit_git
from modelo_taxa import CONFIG as CONFIG_SIM, simular_lote

CONFIG = e3.CONFIG
SAIDA = e3d.SAIDA / "dinamico" / f"rodada{CONFIG['dinamico']['rodada']}"
CONJUNTOS = {"calibracao": "sementes_calibracao", "validacao_desenho": "sementes_validacao_desenho",
             "avaliacao_final": "sementes_avaliacao_final"}


def translacao(semente: int, cfg: dict = CONFIG) -> dict:
    """Grade temporal (resolucao_entradas_s) com v_frente, v_direita, theta do trecho (NaN se parado) e
    máscara "assentado" (dentro do trecho, depois de assentar_trecho_s). Antes de antes_s: parado.
    Sequência aleatória própria (semente, 1), independente da direção H(t)."""
    d = cfg["dinamico"]
    c = d["trajetorias"]["translacao"]
    t0, dur = d["trajetorias"]["antes_s"], d["trajetorias"]["duracao_s"]
    rng = np.random.default_rng([semente, 1])
    opcoes = list(c["theta_graus"]) + ([None] if c["incluir_parado"] else [])
    inicios, vel, thetas, tr = [], [], [], 0.0
    ordem = list(rng.permutation(len(opcoes))) if c.get("balanceada") else None
    while tr < dur:
        if ordem is not None and not ordem:
            th = None                                    # sequência esgotada: parado até o fim
        else:
            th = opcoes[ordem.pop(0) if ordem is not None else rng.integers(len(opcoes))]
        rap = rng.uniform(c["rapidez"]["min"], c["rapidez"]["max"])
        inicios.append(tr)
        thetas.append(np.nan if th is None else float(th))
        vel.append((0.0, 0.0) if th is None else (rap * np.cos(np.radians(th)), rap * np.sin(np.radians(th))))
        tr += rng.uniform(c["trecho_s"]["min"], c["trecho_s"]["max"])
    inicios, vel, thetas = np.array(inicios), np.array(vel), np.array(thetas)
    ts = np.arange(int(round((t0 + dur) / d["resolucao_entradas_s"]))) * d["resolucao_entradas_s"]
    rel = ts - t0
    k = np.clip(np.searchsorted(inicios, rel, side="right") - 1, 0, len(inicios) - 1)
    anterior = np.where((k > 0)[:, None], vel[np.maximum(k - 1, 0)], 0.0)
    frac = np.clip((rel - inicios[k]) / c["rampa_s"], 0.0, 1.0)[:, None]
    v = np.where((rel >= 0)[:, None], anterior + (vel[k] - anterior) * frac, 0.0)
    assentado = (rel >= 0) & (rel - inicios[k] >= d["assentar_trecho_s"])
    return {"t": ts, "v_frente": v[:, 0], "v_direita": v[:, 1], "theta": np.where(rel >= 0, thetas[k], np.nan),
            "rapidez": np.hypot(v[:, 0], v[:, 1]), "assentado": assentado}


def direcao(semente: int, cfg: dict = CONFIG):
    """H(t) em graus: mesma função de giros sustentados da P3, com os parâmetros desta etapa."""
    d = cfg["dinamico"]["trajetorias"]
    H, _ = p3.trajetoria(semente, {"trajetorias": {"antes_s": d["antes_s"], "duracao_s": d["duracao_s"], **d["direcao"]}})
    return H


def controle_dinamico(circ, cfg: dict = CONFIG):
    """Controle positivo do protocolo dinâmico: fasores ideais PFN->hΔB e sem recorrência nos PFN (Lyu 2022)."""
    c = e3d.fasores_ideais(circ, cfg)
    compartimentos.zerar_linhas(c, c.indices(cfg["dinamico"]["controle_sem_recorrencia_pfn"]))
    c.base.eliminate_zeros()
    c.origem = dict(c.origem, circuito=c.origem["circuito"] + " | sem recorrência nos PFN")
    return c


def com_ganho_bussola(circ, p: dict, cfg: dict = CONFIG):
    """Cópia rasa do circuito em que as camadas da BÚSSOLA IDEAL (EPG, Delta7) têm ganho próprio g_bussola,
    no lugar de g_exc/g_inh. A bússola é imposta (engenharia), e a sua escala é um parâmetro da interface,
    como a amplitude da pista na P3. Sem isso, um g_exc alto o bastante para a bússola mover os PFN faz a
    recorrência PFNv->PFNv (49% das entradas) passar de ganho 1 e saturar (exploração 2026-10-12)."""
    c = copy.copy(circ)
    c.entradas = dict(circ.entradas)
    for nome in cfg["camadas_internas"]:
        cam = circ.entradas[nome]
        g = p["g_exc"] if cam.base.data.min() > 0 else p["g_inh"]
        c.entradas[nome] = cc.CamadaEntrada(cam.neuronios, cam.base * (p["g_bussola"] / g), cam.cinetica)
    return c


def _entradas_lote(circ, p: dict, lote: list, traj: dict, cfg: dict) -> dict:
    """Camada -> array [tempo da grade, lote, neurônios da camada] (float32)."""
    eixos = e3.eixos_velocidade(circ, cfg)
    vel_nomes = e3.camadas_velocidade(circ, cfg)
    camadas = {nome: [] for nome in list(cfg["camadas_internas"]) + vel_nomes}
    cache_bussola = {}
    for s, cnd in lote:
        tr = traj[s]
        if s not in cache_bussola:
            b = [e3.bussola_ideal(circ, h, cfg) for h in tr["H"]]
            cache_bussola[s] = {nome: np.array([x[nome] for x in b]) for nome in cfg["camadas_internas"]}
        for nome in cfg["camadas_internas"]:
            camadas[nome].append(cache_bussola[s][nome])
        spec = cfg["dinamico"]["condicoes"][cnd]
        vel = e3.atividade_velocidade(eixos, spec["frente"] * tr["v_frente"][:, None],
                                      spec["direita"] * tr["v_direita"][:, None], p)
        for nome in vel_nomes:
            camadas[nome].append(vel[nome])
    return {nome: np.stack(lst, axis=1).astype(np.float32) for nome, lst in camadas.items()}


def ler_pico_com_media(circ, r: np.ndarray, idx: np.ndarray) -> tuple:
    """Como protocolos.ler_pico (mínimos quadrados r ≈ c0 + A cos(fase − φ)), devolvendo também a média c0."""
    fase = np.radians(circ.neuronios["fase"].to_numpy()[idx])
    co = r[:, idx] @ np.linalg.pinv(np.c_[np.ones_like(fase), np.cos(fase), np.sin(fase)]).T
    return np.degrees(np.arctan2(co[:, 2], co[:, 1])), np.hypot(co[:, 1], co[:, 2]), co[:, 0]


def pico_valido(amp: np.ndarray, c0: np.ndarray, c: dict) -> np.ndarray:
    """Rodada 2: circuito vivo (c0 >= atividade_min) e modulado (A >= modulacao_min_relativa * c0)."""
    return (c0 >= c["atividade_min"]) & (amp >= c["modulacao_min_relativa"] * c0)


def simular_trajetorias(circ, p: dict, traj: dict, lote: list, cfg: dict = CONFIG, dt_s: float | None = None) -> tuple:
    """Monta as entradas (bússola ideal + velocidade) e simula em lote. traj: semente -> {t, H, v_frente, v_direita, ...}
    na grade de resolucao_entradas_s (mesmo K para todas); lote: [(semente, condição)]. Devolve (circuito com o ganho da
    bússola, Resultado). Separado de avaliar() em 2026-11-08 (fase 4: a cadeia T2 -> anel usa trajetórias próprias);
    a regressão contra o T2 congelado está em tests/test_integrador_cadeia.py."""
    d = cfg["dinamico"]
    B = len(lote)
    circ = com_ganho_bussola(circ, p, cfg)
    ent = _entradas_lote(circ, p, lote, traj, cfg)
    res_g = d["resolucao_entradas_s"]
    K = len(traj[lote[0][0]]["t"])
    base = np.tile(pr.tonica(circ, p), (B, 1))

    def k_de(t):
        return min(int(t / res_g + 1e-9), K - 1)
    atividade = {nome: (lambda t, a=a: a[k_de(t)]) for nome, a in ent.items()}
    dt_antigo = CONFIG_SIM["dt_s"]
    if dt_s is not None:
        CONFIG_SIM["dt_s"] = dt_s
    try:
        res = simular_lote(circ, p["g_exc"], p["g_inh"], K * res_g, lambda t: base, B, atividade, g_no=p.get("g_no"))
    finally:
        CONFIG_SIM["dt_s"] = dt_antigo
    return circ, res


def avaliar(circ, p: dict, conjunto: str, cfg: dict = CONFIG, dt_s: float | None = None) -> dict:
    d = cfg["dinamico"]
    if conjunto == "avaliacao_final" and not d["congelado"]["data"]:
        raise RuntimeError("as trajetórias da avaliação final só podem ser usadas depois do congelamento")
    sementes = d["trajetorias"][CONJUNTOS[conjunto]]
    conds = list(d["condicoes"])
    traj = {}
    for s in sementes:
        tr = translacao(s, cfg)
        tr["H"] = direcao(s, cfg)(tr["t"])
        tr["D"] = tr["H"] + cfg["sigma_lateral"] * tr["theta"]
        traj[s] = tr
    lote = [(s, c) for s in sementes for c in conds]
    res_g = d["resolucao_entradas_s"]
    K = len(traj[sementes[0]]["t"])
    circ, res = simular_trajetorias(circ, p, traj, lote, cfg, dt_s)

    idx_l = circ.indices(cfg["leitura"])
    fase_l = circ.neuronios["fase"].to_numpy()[idx_l]
    dist_max = d["validade_dist_leitura_fator_espacamento"] * 360.0 / len(idx_l)
    kg = np.minimum(np.round(res.t / res_g).astype(int), K - 1)
    linhas, guardado = [], {}
    sec = d["metricas_secundarias"]
    for j, (s, cnd) in enumerate(lote):
        tr = traj[s]
        fase, amp, c0 = ler_pico_com_media(circ, res.r[:, j, :], idx_l)
        valido = pico_valido(amp, c0, d["pico_valido"])
        th, ass = tr["theta"][kg], tr["assentado"][kg]
        dif = np.abs(pr.diferenca_angular(fase, tr["D"][kg]))
        erro = np.where(valido, dif, d["erro_sem_pico_graus"])
        mov = ass & np.isfinite(th)
        rap = tr["rapidez"][kg]
        perto = np.abs(pr.diferenca_angular(np.nan_to_num(tr["D"][kg])[:, None], fase_l[None, :])).min(axis=1) <= dist_max
        mov_val = (mov & (rap >= d["validade_rapidez_min"])
                   & (np.abs(np.nan_to_num(th)) <= d["validade_theta_abs_max_graus"]) & perto)
        disc = mov & (np.abs(th) >= d["discriminantes_abs_min_graus"])
        lat = mov & (np.abs(np.sin(np.radians(np.nan_to_num(th)))) > 1e-6)
        fr = mov & (np.abs(th) <= d["frente_abs_max_graus"])
        rho = spearmanr(amp[ass], rap[ass]).statistic if ass.any() and np.ptp(rap[ass]) > 0 and np.ptp(amp[ass]) > 0 else np.nan

        def media(m):
            return float(erro[m].mean()) if m.any() else float("nan")

        def media_de(x, m):
            return float(x[m].mean()) if m.any() else float("nan")
        # SECUNDÁRIAS (só relato; não entram na seleção nem no portão): separam PRECISÃO da fase de DISPONIBILIDADE
        definida = amp > sec["amplitude_numerica_min"]          # fase existe numericamente (mesmo com sinal pequeno)
        guardado[(s, cnd)] = (dif, valido, lat)
        linhas.append({"semente": s, "condicao": cnd, "erro_disc": media(disc), "erro_lateral": media(lat),
                       "erro_frente": media(fr), "validade_mov": float(valido[mov_val].mean()) if mov_val.any() else float("nan"),
                       "fracao_mov_fora_da_leitura": float((mov & ~perto).mean() / max(mov.mean(), 1e-12)),
                       "amplitude_media_mov": float(amp[mov].mean()), "spearman_amp_rapidez": float(rho),
                       "erro_fase_validos_disc": media_de(dif, disc & valido),
                       "erro_fase_definida_disc": media_de(dif, disc & definida),
                       "cobertura_valida_disc": media_de(valido.astype(float), disc),
                       "fase_indefinida_disc": media_de((~definida).astype(float), disc),
                       "amplitude_mediana_mov": float(np.median(amp[mov])) if mov.any() else float("nan"),
                       "modulacao_rel_mediana_mov": float(np.median((amp / np.maximum(c0, 1e-12))[mov & (c0 > 0)]))
                       if (mov & (c0 > 0)).any() else float("nan")})
    # benefício contra E só pela FASE, nos instantes laterais em que V E E têm pico válido (pareado por instante)
    for linha in linhas:
        s = linha["semente"]
        linha["beneficio_E_fase"] = float("nan")
        linha["n_instantes_beneficio_E_fase"] = 0
        if linha["condicao"] == "V" and (s, "E") in guardado:
            dv, vv, lt = guardado[(s, "V")]
            de, ve, _ = guardado[(s, "E")]
            m = lt & vv & ve
            linha["n_instantes_beneficio_E_fase"] = int(m.sum())
            if m.any():
                linha["beneficio_E_fase"] = float((de[m] - dv[m]).mean())
    return resumir(pd.DataFrame(linhas), conjunto, cfg)


def resumir(df: pd.DataFrame, conjunto: str, cfg: dict = CONFIG) -> dict:
    d = cfg["dinamico"]
    P = {m: df.pivot(index="semente", columns="condicao", values=m) for m in
         ("erro_disc", "erro_lateral", "erro_frente", "validade_mov", "spearman_amp_rapidez")}
    b_n = P["erro_disc"]["N"] - P["erro_disc"]["V"]
    b_e = P["erro_lateral"]["E"] - P["erro_lateral"]["V"]
    benef = np.minimum(b_n, b_e)
    est = d["selecao"].get("estatistica", "minima")      # "minima" (FlyWire, rodadas 1–3) | "media" (hemibrain, T2)
    vv = P["validade_mov"]["V"]
    elegivel = bool((vv.mean() if est == "media" else vv.min()) >= d["selecao"]["validade_min"])
    r = {"elegivel": elegivel, "erro_principal_graus": float(P["erro_disc"]["V"].mean()),
         "beneficio_graus": float(benef.mean()), "beneficio_positivo_trajetorias": int((benef > 0).sum()),
         "beneficio_N_graus": float(b_n.mean()), "beneficio_E_graus": float(b_e.mean()),
         "n_trajetorias": int(len(benef)), "erro_frente_V_graus": float(P["erro_frente"]["V"].mean()),
         "validade_min_V": float(P["validade_mov"]["V"].min()),
         "spearman_amp_rapidez_V": float(P["spearman_amp_rapidez"]["V"].mean()),
         **{f"erro_disc_{c}": float(P["erro_disc"][c].mean()) for c in P["erro_disc"].columns},
         **{f"validade_min_{c}": float(P["validade_mov"][c].min()) for c in P["validade_mov"].columns}}
    if "erro_fase_validos_disc" in df:
        Q = {m: df.pivot(index="semente", columns="condicao", values=m) for m in
             ("erro_fase_validos_disc", "erro_fase_definida_disc", "cobertura_valida_disc", "fase_indefinida_disc",
              "amplitude_mediana_mov", "modulacao_rel_mediana_mov", "beneficio_E_fase")}
        bef = Q["beneficio_E_fase"]["V"]
        r.update({"sec_erro_fase_validos_disc_V": float(np.nanmean(Q["erro_fase_validos_disc"]["V"])),
                  "sec_erro_fase_definida_disc_V": float(np.nanmean(Q["erro_fase_definida_disc"]["V"])),
                  "sec_cobertura_valida_disc_V": float(Q["cobertura_valida_disc"]["V"].mean()),
                  "sec_cobertura_valida_disc_V_min": float(Q["cobertura_valida_disc"]["V"].min()),
                  "sec_fase_indefinida_disc_V": float(Q["fase_indefinida_disc"]["V"].mean()),
                  "sec_amplitude_mediana_V": float(Q["amplitude_mediana_mov"]["V"].median()),
                  "sec_modulacao_rel_mediana_V": float(Q["modulacao_rel_mediana_mov"]["V"].median()),
                  "sec_beneficio_E_fase": float(np.nanmean(bef)) if bef.notna().any() else float("nan"),
                  "sec_beneficio_E_fase_positivo_trajetorias": int((bef > 0).sum())})
    return {"conjunto": conjunto, "resumo": r, "por_trajetoria": df.to_dict("records"),
            "escore": [float(elegivel), -r["erro_principal_graus"], r["beneficio_graus"]]}


def _chave_escore(x):
    return (tuple(-v for v in x[0]["escore"]), x[1]["indice"])


def _chave_qualidade(x):
    return (-x[0]["resumo"]["validade_min_V"], x[0]["resumo"]["erro_principal_graus"], x[1]["indice"])


def calibrar(circ, cfg: dict = CONFIG, rotulo: str = "") -> tuple:
    """Etapa 1 (candidatos aleatórios) + etapa 2 (refino em volta de centros por escore e por qualidade).
    Devolve (melhor candidato elegível ou None, linhas de todos os avaliados)."""
    cal = cfg["dinamico"]["calibracao"]
    avaliados, linhas = [], []

    def rodar(lista, etapa):
        for k, cand in enumerate(lista):
            a = avaliar(circ, cand, "calibracao", cfg)
            avaliados.append((a, cand))
            linhas.append({"etapa": etapa, "indice": cand["indice"], **{n: cand[n] for n in cal["espaco"]}, **a["resumo"]})
            if (k + 1) % 25 == 0:
                print(f"  [{rotulo}] {etapa}: {k + 1}/{len(lista)}", flush=True)

    rodar(calibracao.amostrar_espaco(cal, base=cfg["dinamico"].get("parametros_fixos")), "aleatoria")
    k = cal["refino"]["top_k"]
    centros, vistos = [], set()
    for chave, limite in ((_chave_escore, k // 2), (_chave_qualidade, k)):
        for _, c in sorted(avaliados, key=chave):
            if len(centros) >= limite:
                break
            if c["indice"] not in vistos:
                centros.append(c)
                vistos.add(c["indice"])
    rodar(calibracao.refinar(centros, cal["espaco"], cal["refino"]), "refino")
    elegiveis = [x for x in avaliados if x[0]["resumo"]["elegivel"]]
    if not elegiveis:
        return None, linhas
    return sorted(elegiveis, key=_chave_escore)[0][1], linhas


def criterio_portao(r: dict, cfg: dict = CONFIG) -> dict:
    g = cfg["dinamico"]["portao"]
    chk = {"erro": r["erro_principal_graus"] <= g["erro_max_graus"],
           "beneficio": r["beneficio_graus"] >= g["beneficio_min_graus"],
           "consistencia": r["beneficio_positivo_trajetorias"] >= g["beneficio_positivo_min_trajetorias"],
           "validade": r["validade_min_V"] >= cfg["dinamico"]["selecao"]["validade_min"]}
    chk["passa"] = all(chk.values())
    return chk


def _parametros(cand: dict, cfg: dict = CONFIG) -> dict:
    return {n: cand[n] for n in cfg["dinamico"]["calibracao"]["espaco"]}


def portao() -> None:
    destino = SAIDA / "portao"
    destino.mkdir(parents=True, exist_ok=True)
    circ = controle_dinamico(e3.carregar())
    inicio = datetime.now(timezone.utc)
    cand, linhas = calibrar(circ, rotulo="controle")
    pd.DataFrame(linhas).to_csv(destino / "calibracao_controle.csv", index=False)
    saida = {"gerado_em": inicio.isoformat(), "commit_git": commit_git(), "config": CONFIG,
             "n_elegiveis_calibracao": int(sum(l["elegivel"] for l in linhas))}
    if cand is None:
        saida["sem_candidato_elegivel"] = True
        print("Controle: nenhum candidato elegível na calibração -> portão FALHA")
    else:
        a = avaliar(circ, cand, "validacao_desenho")
        chk = criterio_portao(a["resumo"])
        meio = avaliar(circ, cand, "validacao_desenho", dt_s=CONFIG_SIM["dt_s"] / 2)
        dif = abs(meio["resumo"]["erro_principal_graus"] - a["resumo"]["erro_principal_graus"])
        conv = {"erro_principal_dt_meio_graus": meio["resumo"]["erro_principal_graus"], "diferenca_graus": dif,
                "decisao_igual": criterio_portao(meio["resumo"])["passa"] == chk["passa"],
                "passa": bool(dif <= CONFIG["dinamico"]["convergencia_tolerancia_graus"]
                              and criterio_portao(meio["resumo"])["passa"] == chk["passa"])}
        saida.update({"sem_candidato_elegivel": False, "indice_melhor": cand["indice"],
                      "origem_melhor": cand.get("origem", "aleatoria"), "parametros_melhor": _parametros(cand),
                      "validacao_desenho": a, "criterio": chk, "convergencia_dt_meio": conv})
        print(json.dumps({"parametros": _parametros(cand), **a["resumo"], "criterio": chk, "convergencia": conv},
                         indent=1, ensure_ascii=False, default=float))
    saida["duracao_s"] = (datetime.now(timezone.utc) - inicio).total_seconds()
    (destino / "portao_controle.json").write_text(json.dumps(saida, indent=2, ensure_ascii=False, default=float),
                                                  encoding="utf-8")


def lista_modelos() -> list[dict]:
    modelos = [{"id": "conectoma", "familia": "conectoma", "arestas": None, "controle": False},
               {"id": "controle_fasores_ideais", "familia": "controle", "arestas": None, "controle": True}]
    for fam in sorted(q.name for q in e3d.PASTA_NULOS.iterdir() if q.is_dir()):
        for sem in sorted((e3d.PASTA_NULOS / fam).glob("semente_*"), key=lambda q: int(q.name.split("_")[1])):
            modelos.append({"id": f"{fam}/{sem.name}", "familia": fam, "arestas": sem / "arestas.csv", "controle": False})
    return modelos


def _comparar_um(m: dict) -> dict:
    circ = e3.carregar(arestas_csv=m["arestas"])
    if m["controle"]:
        circ = controle_dinamico(circ)
    cand, linhas = calibrar(circ, rotulo=m["id"])
    destino = SAIDA / "comparacao" / m["id"]
    destino.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(linhas).to_csv(destino / "calibracao.csv", index=False)
    base = {"modelo": m["id"], "familia": m["familia"], "n_elegiveis_calibracao": int(sum(l["elegivel"] for l in linhas))}
    if cand is None:
        (destino / "avaliacao_final.json").write_text(json.dumps({**base, "sem_candidato_elegivel": True}, indent=2), encoding="utf-8")
        return {**base, "sem_candidato_elegivel": True}
    a = avaliar(circ, cand, "avaliacao_final")
    (destino / "avaliacao_final.json").write_text(json.dumps(
        {**base, "parametros": _parametros(cand), "origem": cand.get("origem", "aleatoria"), **a},
        indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    return {**base, "sem_candidato_elegivel": False, **_parametros(cand), **a["resumo"]}


def _por_trajetoria_V(modelo: str) -> pd.DataFrame | None:
    arq = SAIDA / "comparacao" / modelo / "avaliacao_final.json"
    dados = json.loads(arq.read_text(encoding="utf-8"))
    if dados.get("sem_candidato_elegivel"):
        return None
    df = pd.DataFrame(dados["por_trajetoria"])
    return df[df["condicao"] == "V"].set_index("semente")


def comparacao_pareada(df: pd.DataFrame, cfg: dict = CONFIG) -> dict:
    """SECUNDÁRIO (relato): diferenças POR TRAJETÓRIA entre cada nulo e o conectoma, nas mesmas sementes finais
    (positivo = conectoma melhor), com IC 95% por bootstrap sobre trajetórias. Métricas: erro principal (penalizado)
    e erro só da fase nos instantes válidos. Sem candidato no conectoma -> não calculável."""
    b = cfg["dinamico"]["metricas_secundarias"]["bootstrap"]
    con = _por_trajetoria_V("conectoma")
    if con is None:
        return {"calculavel": False, "motivo": "conectoma sem candidato elegível"}
    rng = np.random.default_rng(b["semente"])
    saida, por_familia = {}, {}
    for _, linha in df[~df["familia"].isin(["conectoma", "controle"])].iterrows():
        nul = _por_trajetoria_V(linha["modelo"])
        if nul is None:
            continue
        reg = {}
        for col in ("erro_disc", "erro_fase_validos_disc"):
            if col not in nul or col not in con:
                continue
            dif = (nul[col] - con[col]).dropna().to_numpy()
            if len(dif) == 0:
                continue
            boot = rng.choice(dif, size=(b["n"], len(dif)), replace=True).mean(axis=1)
            reg[col] = {"media": float(dif.mean()), "ic95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
                        "trajetorias_conectoma_melhor": int((dif > 0).sum()), "n": int(len(dif))}
        saida[linha["modelo"]] = reg
        por_familia.setdefault(linha["familia"], []).append(reg.get("erro_disc", {}).get("media", np.nan))
    return {"calculavel": True, "por_nulo": saida,
            "por_familia": {f: {"media_das_diferencas": float(np.nanmean(v)), "n_nulos": len(v),
                                "nulos_com_conectoma_melhor_em_media": int(np.sum(np.array(v) > 0))}
                            for f, v in por_familia.items()}}


def comparar(processos: int) -> None:
    if not CONFIG["dinamico"]["congelado"]["data"]:
        raise SystemExit("o protocolo dinâmico precisa estar congelado antes da comparação")
    modelos = lista_modelos()
    (SAIDA / "comparacao").mkdir(parents=True, exist_ok=True)
    inicio = datetime.now(timezone.utc)
    res = []
    with ProcessPoolExecutor(max_workers=processos) as ex:
        futuros = [ex.submit(_comparar_um, m) for m in modelos]
        for f in as_completed(futuros):
            r = f.result()
            res.append(r)
            print(f"  [{len(res)}/{len(modelos)}] {r['modelo']}: elegíveis {r['n_elegiveis_calibracao']}, "
                  f"erro principal {r.get('erro_principal_graus', float('nan')):.1f}", flush=True)
    df = pd.DataFrame(res).sort_values("modelo")
    df.to_csv(SAIDA / "comparacao" / "resumo.csv", index=False)
    erro = np.where(df["sem_candidato_elegivel"], np.inf, df.get("erro_principal_graus", np.nan))
    df["erro_comparacao"] = erro
    v_con = float(df.loc[df["modelo"] == "conectoma", "erro_comparacao"].iloc[0])
    comp = {fam: {"conectoma": v_con, "nulos": [float(x) for x in g["erro_comparacao"]], "n": int(len(g)),
                  "fracao_nulos_com_erro_menor_ou_igual": float(np.mean(g["erro_comparacao"] <= v_con)),
                  "nulos_sem_candidato": int(g["sem_candidato_elegivel"].sum())}
            for fam, g in df[~df["familia"].isin(["conectoma", "controle"])].groupby("familia")}
    pareado = comparacao_pareada(df)
    (SAIDA / "comparacao" / "resumo.json").write_text(json.dumps(
        {"gerado_em": inicio.isoformat(), "duracao_s": (datetime.now(timezone.utc) - inicio).total_seconds(),
         "commit_git": commit_git(), "config": CONFIG, "comparacao": comp, "pareado_secundario": pareado},
        indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print(json.dumps(pareado.get("por_familia", pareado), indent=1, default=float))
    print(json.dumps(comp, indent=1, default=float))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--portao", action="store_true")
    ap.add_argument("--comparar", action="store_true")
    ap.add_argument("--processos", type=int, default=8)
    args = ap.parse_args()
    if args.portao:
        portao()
    if args.comparar:
        comparar(args.processos)


if __name__ == "__main__":
    main()
