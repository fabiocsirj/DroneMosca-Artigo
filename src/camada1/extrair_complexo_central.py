"""Camada 1, passo 2: extrai o circuito do complexo central do FlyWire v783.

Gera, para cada limiar de sinapses da configuração:
  data/processed/cx_v783_lim{N}/neuronios.csv
  data/processed/cx_v783_lim{N}/arestas.csv
  data/processed/cx_v783_lim{N}/metadados.json
  data/processed/cx_v783_lim{N}/entradas/{camada}/neuronios.csv e arestas.csv  (camadas de entrada)
e imprime verificações de sanidade (contagem por tipo e lado, matriz tipo→tipo).
O neurotransmissor de cada neurônio segue config/extracao.yaml (modo_neurotransmissor e
nt_por_tipo); a previsão original do FlyWire é mantida na coluna top_nt_neuronio e a fonte de
cada decisão (medido_neuronio, medido_tipo, maioria_tipo, ...) na coluna fonte_nt.

Uso (na raiz do projeto):  python src/camada1/extrair_complexo_central.py
"""

import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

RAIZ = Path(__file__).resolve().parents[2]
RAW = RAIZ / "data" / "raw"
PROCESSED = RAIZ / "data" / "processed"
CONFIG = yaml.safe_load((RAIZ / "config" / "extracao.yaml").read_text(encoding="utf-8"))

NTS = ["gaba_avg", "ach_avg", "glut_avg", "oct_avg", "ser_avg", "da_avg"]


def carregar_anotacoes() -> pd.DataFrame:
    ann = pd.read_csv(RAW / "neuron_annotations.tsv", sep="\t", low_memory=False)
    print(f"Anotações: {len(ann):,} neurônios. Colunas: {ann.columns.tolist()}\n")
    return ann


def selecionar_complexo_central(ann: pd.DataFrame) -> pd.DataFrame:
    return selecionar(ann, CONFIG["padrao_tipos"])


def selecionar(ann: pd.DataFrame, padrao: str) -> pd.DataFrame:
    ct = ann["cell_type"].fillna("").astype(str)
    hb = ann["hemibrain_type"].fillna("").astype(str)
    casa_ct = ct.str.match(padrao)
    casa_hb = hb.str.match(padrao)

    cx = ann.loc[casa_ct | casa_hb].copy()
    # Usa o tipo do FlyWire quando ele casa com o padrão; senão, o da hemibrain.
    cx["tipo"] = ct[casa_ct | casa_hb].where(casa_ct[casa_ct | casa_hb], hb[casa_ct | casa_hb])
    cx["top_nt"] = cx["top_nt"].astype(str).str.lower()
    colunas = ["root_id", "tipo", "cell_type", "hemibrain_type", "side", "top_nt", "top_nt_conf",
               "known_nt", "known_nt_source", "super_class"]
    return cx[[c for c in colunas if c in cx.columns]].reset_index(drop=True)


def ler_known_nt(texto) -> tuple:
    """Interpreta a coluna known_nt (medição experimental). Devolve (nt ou None, leitura)."""
    if pd.isna(texto) or not str(texto).strip():
        return None, "sem_medida"
    # Várias fontes vêm separadas por ";" e os marcadores de cada fonte por ",".
    tokens = [t.strip().lower() for t in re.split(r"[,;]", str(texto)) if t.strip()]
    negativos = {t.removesuffix("-negative") for t in tokens if t.endswith("-negative")}
    positivos = {t for t in tokens if not t.endswith("-negative")}
    rapidos_cfg, aminas_cfg = set(CONFIG["nt_rapidos"]), set(CONFIG["nt_aminas"])
    # Transmissor positivo numa fonte e negativo em outra (ex.: Delta7, octopamina por imuno em
    # 2006/2009 e octopamine-negative por EASI-FISH): sai da conta, sem invalidar o resto.
    conflito = sorted(positivos & negativos & (rapidos_cfg | aminas_cfg))
    positivos -= set(conflito)
    nota = f" (contestado: {conflito})" if conflito else ""
    rapidos = sorted(positivos & rapidos_cfg)
    aminas = sorted(positivos & aminas_cfg)
    if len(rapidos) == 1:
        return rapidos[0], "medido" + nota
    if len(rapidos) > 1:
        return None, f"ambiguo: {rapidos}"
    if len(aminas) == 1:
        return aminas[0], "medido" + nota
    if len(aminas) > 1:
        return None, f"ambiguo: {aminas}"
    return None, "sem_transmissor_na_medida" + nota


def definir_neurotransmissor(cx: pd.DataFrame, rotulo: str = "seleção") -> pd.DataFrame:
    """Define o top_nt usado no sinal e grava a fonte de cada decisão em fonte_nt.

    A previsão original do classificador fica em top_nt_neuronio.
    """
    cx = cx.copy()
    cx["top_nt_neuronio"] = cx["top_nt"]
    modo = CONFIG["modo_neurotransmissor"]
    # sort_index antes do idxmax: em caso de empate, vence a ordem alfabética (determinístico).
    maioria = cx["tipo"].map(cx.groupby("tipo")["top_nt"].agg(lambda s: s.value_counts().sort_index().idxmax()))

    if modo == "neuronio":
        cx["fonte_nt"] = "previsto_neuronio"
    elif modo == "tipo_majoritario":
        cx["top_nt"] = maioria
        cx["fonte_nt"] = "maioria_tipo"
    elif modo == "medido_depois_maioria":
        if "known_nt" not in cx.columns:
            raise ValueError("medido_depois_maioria exige a coluna known_nt nas anotações")
        lidos = cx["known_nt"].map(ler_known_nt)
        cx["nt_medido"] = lidos.str[0]
        cx["leitura_known_nt"] = lidos.str[1]
        # Medida do tipo: só quando todos os neurônios medidos do tipo concordam.
        consenso = cx.groupby("tipo")["nt_medido"].agg(lambda s: s.dropna().iloc[0] if s.dropna().nunique() == 1 else None)
        nt_tipo = cx["tipo"].map(consenso)
        cx["top_nt"] = cx["nt_medido"].fillna(nt_tipo).fillna(maioria)
        cx["fonte_nt"] = np.select(
            [cx["nt_medido"].notna(), nt_tipo.notna()], ["medido_neuronio", "medido_tipo"], "maioria_tipo"
        )
        ambiguos = cx[cx["leitura_known_nt"].str.startswith("ambiguo")]
        if len(ambiguos):
            print("Medidas ambíguas (caem para o passo seguinte):")
            print(ambiguos.groupby(["tipo", "leitura_known_nt"]).size().to_string(), "\n")
    else:
        raise ValueError(f"modo_neurotransmissor desconhecido: {modo}")

    for tipo, nt in (CONFIG.get("nt_por_tipo") or {}).items():
        if not (cx["tipo"] == tipo).any():
            raise ValueError(f"nt_por_tipo: tipo inexistente na seleção: {tipo}")
        cx.loc[cx["tipo"] == tipo, ["top_nt", "fonte_nt"]] = [nt, "sobrescrita_config"]

    print(f"Neurotransmissor [{rotulo}] ({modo}; sobrescritas: {CONFIG.get('nt_por_tipo') or 'nenhuma'}):")
    print(cx["fonte_nt"].value_counts().to_string())
    alterados = cx[cx["top_nt"] != cx["top_nt_neuronio"]]
    print(f"{len(alterados)} neurônios com neurotransmissor diferente da previsão individual:")
    if len(alterados):
        print(alterados.groupby(["tipo", "top_nt_neuronio", "top_nt", "fonte_nt"]).size().to_string())
    print()
    return cx


def correcoes_neurotransmissor(cx: pd.DataFrame) -> list:
    alterados = cx[cx["top_nt"] != cx["top_nt_neuronio"]]
    return [
        {"root_id": int(r.root_id), "tipo": r.tipo, "previsto": r.top_nt_neuronio, "usado": r.top_nt,
         "fonte": r.fonte_nt}
        for r in alterados.itertuples()
    ]


def resumir_variantes_sinal(sel: pd.DataFrame) -> dict:
    """Sinapses excitatórias, inibitórias e de sinal 0 no padrão e em cada variante de sinal."""
    base = CONFIG["sinal_neurotransmissor"]
    variantes = {"padrao": {}, **(CONFIG.get("variantes_sinal") or {})}
    resumo = {}
    for nome, sobrescrita in variantes.items():
        sinal = sel["nt_pre"].map({**base, **sobrescrita}).fillna(0)
        resumo[nome] = {
            "sinapses_excitatorias": int(sel.loc[sinal > 0, "syn_count"].sum()),
            "sinapses_inibitorias": int(sel.loc[sinal < 0, "syn_count"].sum()),
            "sinapses_sinal_zero": int(sel.loc[sinal == 0, "syn_count"].sum()),
        }
    return resumo


def carregar_conexoes(ids: set, ids_entrada: dict) -> tuple:
    """Lê o arquivo uma vez e devolve: conexões dentro da seleção, conexões de cada camada de
    entrada para a seleção, e TODAS as conexões que chegam à seleção (para o total de entradas)."""
    colunas = ["pre_pt_root_id", "post_pt_root_id", "neuropil", "syn_count", *NTS]
    con = pd.read_feather(RAW / "proofread_connections_783.feather", columns=colunas)
    print(f"Conexões (par x neurópilo) no arquivo: {len(con):,}")
    chegam = con[con["post_pt_root_id"].isin(ids)]
    del con
    dentro = chegam[chegam["pre_pt_root_id"].isin(ids)]
    print(f"Conexões dentro do complexo central: {len(dentro):,}")
    print(f"Neurópilos envolvidos: {sorted(dentro['neuropil'].unique())}\n")
    entradas = {nome: chegam[chegam["pre_pt_root_id"].isin(ids_c)] for nome, ids_c in ids_entrada.items()}
    pares_chegam = chegam.groupby(["pre_pt_root_id", "post_pt_root_id"], as_index=False)["syn_count"].sum()
    return dentro, entradas, pares_chegam


def total_entradas(pares_chegam: pd.DataFrame, limiar: int) -> pd.Series:
    """Sinapses de entrada de cada neurônio da seleção, vindas do CÉREBRO INTEIRO, contando só
    pares com >= limiar sinapses (mesmo critério das arestas). Base da normalização "fração das
    entradas" (peso relativo, como em Hulse et al. 2021)."""
    p = pares_chegam[pares_chegam["syn_count"] >= limiar]
    return p.groupby("post_pt_root_id")["syn_count"].sum()


def agregar_por_par(con: pd.DataFrame) -> pd.DataFrame:
    """Soma sinapses de todos os neurópilos e faz a média ponderada dos neurotransmissores."""
    con = con.copy()
    for c in NTS:
        con[c] = con[c] * con["syn_count"]
    arestas = (
        con.groupby(["pre_pt_root_id", "post_pt_root_id"], as_index=False)[["syn_count", *NTS]].sum()
    )
    for c in NTS:
        arestas[c] = arestas[c] / arestas["syn_count"]
    return arestas


def atribuir_sinal(arestas: pd.DataFrame, cx: pd.DataFrame) -> pd.DataFrame:
    """Sinal vem do neurotransmissor principal do neurônio PRÉ-sináptico (como em Shiu et al.)."""
    nt_pre = cx.set_index("root_id")["top_nt"]
    arestas = arestas.copy()
    arestas["nt_pre"] = arestas["pre_pt_root_id"].map(nt_pre)
    sinais = CONFIG["sinal_neurotransmissor"]
    desconhecidos = sorted(set(arestas["nt_pre"].dropna()) - set(sinais))
    if desconhecidos:
        print(f"ATENÇÃO: neurotransmissores sem sinal definido (sinal 0): {desconhecidos}")
    arestas["sinal"] = arestas["nt_pre"].map(sinais).fillna(0).astype(int)
    arestas["peso"] = arestas["sinal"] * arestas["syn_count"]
    cineticas = CONFIG["cinetica_neurotransmissor"]
    sem_cinetica = sorted(set(arestas["nt_pre"].dropna()) - set(cineticas))
    if sem_cinetica:
        raise ValueError(f"neurotransmissores sem cinética definida em cinetica_neurotransmissor: {sem_cinetica}")
    arestas["cinetica"] = arestas["nt_pre"].map(cineticas)
    return arestas


def verificar(cx: pd.DataFrame, arestas: pd.DataFrame) -> None:
    print("Neurônios por tipo e lado:")
    print(cx.pivot_table(index="tipo", columns="side", values="root_id", aggfunc="count", fill_value=0))
    print("\nNeurotransmissor principal por tipo:")
    print(cx.groupby("tipo")["top_nt"].agg(lambda s: s.value_counts().to_dict()))

    tipo = cx.set_index("root_id")["tipo"]
    m = arestas.assign(
        tipo_pre=arestas["pre_pt_root_id"].map(tipo), tipo_pos=arestas["post_pt_root_id"].map(tipo)
    )
    # Matriz do anel da bússola: deve mostrar EPG<->PEN, EPG->Delta7 e Delta7 de volta (inibitório).
    anel = m[m["tipo_pre"].str.match("^(EPG|PEG|PEN|Delta7)") & m["tipo_pos"].str.match("^(EPG|PEG|PEN|Delta7)")]
    if len(anel):
        print("\nSinapses tipo -> tipo no anel da bússola (linhas = pré):")
        print(anel.pivot_table(index="tipo_pre", columns="tipo_pos", values="syn_count",
                               aggfunc="sum", fill_value=0))
    print()


def exportar(cx: pd.DataFrame, arestas: pd.DataFrame, limiar: int, pares_chegam: pd.DataFrame,
             camadas: dict) -> None:
    sel = arestas[arestas["syn_count"] >= limiar]
    ids_usados = set(sel["pre_pt_root_id"]) | set(sel["post_pt_root_id"])
    destino = PROCESSED / f"cx_v{CONFIG['versao_flywire']}_lim{limiar}"
    destino.mkdir(parents=True, exist_ok=True)

    neur = cx[cx["root_id"].isin(ids_usados)].copy()
    neur["sinapses_entrada_total"] = neur["root_id"].map(total_entradas(pares_chegam, limiar)).fillna(0).astype(int)
    neur.to_csv(destino / "neuronios.csv", index=False)
    sel.to_csv(destino / "arestas.csv", index=False)

    # Camadas de entrada: só as arestas DELAS para a seleção (a dinâmica delas não é simulada;
    # a atividade é dada pelo protocolo). Ficam fixas nos modelos nulos.
    resumo_camadas = {}
    for nome, (neur_c, arestas_c) in camadas.items():
        sc = arestas_c[(arestas_c["syn_count"] >= limiar) & arestas_c["post_pt_root_id"].isin(ids_usados)]
        nc = neur_c[neur_c["root_id"].isin(set(sc["pre_pt_root_id"]))]
        dc = destino / "entradas" / nome
        dc.mkdir(parents=True, exist_ok=True)
        nc.to_csv(dc / "neuronios.csv", index=False)
        sc.to_csv(dc / "arestas.csv", index=False)
        resumo_camadas[nome] = {"padrao": CONFIG["camadas_entrada"][nome], "n_neuronios": int(len(nc)),
                                "n_arestas": int(len(sc)), "n_sinapses": int(sc["syn_count"].sum()),
                                "fontes_nt": nc["fonte_nt"].value_counts().to_dict(),
                                "sinapses_por_nt": {k: int(v) for k, v in sc.groupby("nt_pre")["syn_count"].sum().items()}}
        print(f"  camada de entrada {nome}: {len(nc)} neurônios, {len(sc)} arestas, {int(sc['syn_count'].sum())} sinapses")

    checksums_path = RAW / "CHECKSUMS.json"
    meta = {
        "gerado_em": datetime.now(timezone.utc).isoformat(),
        "limiar_sinapses": limiar,
        "n_neuronios": len(ids_usados),
        "n_arestas": len(sel),
        "n_sinapses": int(sel["syn_count"].sum()),
        "n_sinapses_sinal_zero": int(sel.loc[sel["sinal"] == 0, "syn_count"].sum()),
        "variantes_sinal": resumir_variantes_sinal(sel),
        "sinapses_por_cinetica": {k: int(v) for k, v in sel.groupby("cinetica")["syn_count"].sum().items()},
        "fontes_nt": cx.loc[cx["root_id"].isin(ids_usados), "fonte_nt"].value_counts().to_dict(),
        "correcoes_neurotransmissor": correcoes_neurotransmissor(cx[cx["root_id"].isin(ids_usados)]),
        "camadas_entrada": resumo_camadas,
        "config": CONFIG,
        "entradas": json.loads(checksums_path.read_text(encoding="utf-8")) if checksums_path.exists() else None,
    }
    (destino / "metadados.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Limiar {limiar}: {meta['n_neuronios']} neurônios, {meta['n_arestas']} arestas -> {destino}")


def main() -> None:
    ann = carregar_anotacoes()
    cx = selecionar_complexo_central(ann)
    print(f"Neurônios do complexo central selecionados: {len(cx)}")
    print(cx["tipo"].value_counts().to_string(), "\n")
    cx = definir_neurotransmissor(cx)

    neur_camadas = {}
    for nome, padrao in (CONFIG.get("camadas_entrada") or {}).items():
        nc = selecionar(ann, padrao)
        nc = nc[~nc["root_id"].isin(cx["root_id"])]  # nunca duplicar neurônios da seleção
        neur_camadas[nome] = definir_neurotransmissor(nc, rotulo=f"entrada {nome}")

    con, con_camadas, pares_chegam = carregar_conexoes(
        set(cx["root_id"]), {nome: set(nc["root_id"]) for nome, nc in neur_camadas.items()})
    arestas = atribuir_sinal(agregar_por_par(con), cx)
    camadas = {nome: (neur_camadas[nome], atribuir_sinal(agregar_por_par(c), neur_camadas[nome]))
               for nome, c in con_camadas.items()}
    verificar(cx, arestas)
    for limiar in CONFIG["limiares_sinapses"]:
        exportar(cx, arestas, limiar, pares_chegam, camadas)


if __name__ == "__main__":
    main()
