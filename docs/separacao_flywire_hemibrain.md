# Separar FlyWire × hemibrain (exploratório, 2026-10-22)

**A diferença entre os dois conectomas na etapa 3 é de DADOS, não do protocolo, e o que se consegue
identificar nos dados é MÉTODO/REVISÃO, não indivíduo.** Mesmo com a regra de elegibilidade do T2
(validade média), o FlyWire não sustenta a H1a dinâmica. O LNO2 assimétrico é um defeito de
segmentação marcado pelo próprio FlyWire. Também, as contagens de sinapses diferem por neurópilo:
batem no FB e caem 2–10× na PB e nos nódulos do FlyWire. É ali que ficam as entradas dos PFN.

Tudo aqui é exploratório e não altera decisões congeladas (rodadas 1–3 do FlyWire; T1/T2 do hemibrain).
Desenho em `config/separacao_flywire_hemibrain.yaml`, commitado em `403dedb` antes de qualquer execução;
A3 e os detalhes de implementação do A2 foram acrescentados depois e estão declarados no `historico`.

## A1 — FlyWire com a regra de validade média

Rodada 3 do FlyWire (modelo de dois compartimentos, mesma busca, mesmas trajetórias), trocando só a
elegibilidade para a do T2 do hemibrain (validade MÉDIA ≥ 0,9 nas trajetórias de calibração).
A regra é PÓS-HOC para o FlyWire. As sementes finais são as da rodada 3 (401–410), pareadas e já vistas.
O pipeline reproduz o resultado congelado com os parâmetros da rodada 3 (79,696°). Os nulos
`religado_graus_ei` são cópias de `religado_graus` (sha256 idêntico, todo o subcircuito é colinérgico).
Execução: 3,5 h, 4 processos. Saída em `resultados/separacao_flywire_hemibrain/A1_flywire_validade_media/`.

| Modelo | Elegíveis (de 300) | Erro final |
|---|---|---|
| Controle (fasores ideais) | 87 | 26,0° |
| **Conectoma FlyWire** | 76 (rodada 3: 49) | **72,2°** (rodada 3: 79,7°) |
| Pesos embaralhados (10) | 38–86 | 45,9–83,3° (mediana ~51°) |
| Religados (10) | 63–112 | 67,4–90,9° |

- Fração de nulos com erro ≤ conectoma: pesos embaralhados **0,9**; religados **0,3**. A H1a dinâmica
  NÃO seria sustentada no FlyWire com a regra do hemibrain.
- Pareado por trajetória: o conectoma é pior que 9/10 embaralhados, com IC 95% abaixo de zero
  (média −17,4°), e melhor que 7/10 religados em média (+8,1°).
- O conectoma selecionado tem benefício 15,9° (positivo em 10/10), erro só da fase 69,7° e cobertura 0,90.
  Com pico disponível, ainda é o regime pouco sensível das rodadas 2–3. O melhor candidato do conectoma
  na calibração erra 68°: o regime útil visto antes (~38–47°, validade baixa em uma trajetória) segue inelegível.
- Contraste com o hemibrain (T2, mesma regra): conectoma 18,0°, < todos os nulos.

**Leitura:** a regra de seleção não explica a divergência. O FlyWire falha porque os dados levam a outro regime.

## A2 — a assimetria do LNO2 vem da revisão?

O FlyWire v783 dá LNO2 → PFNd 3.434 sinapses de um lado e 548 do outro; o hemibrain é simétrico (3.743 vs 3.812).
Fontes (Zenodo bloqueado na nuvem): conexões v630 e v783 de Shiu et al. 2024 (repositório no GitHub,
commit `91bdd1e`, reproduz nossas contagens: 3.434 / 551) e anotações `flywire_annotations` v3.2.0.
Checksums em `data/raw_local/flywire_publico/CHECKSUMS.json`. Script `src/camada1/lno2_revisao.py`.

| Evidência | Resultado |
|---|---|
| Anotação de revisão | LNO2 **direito** = `outlier_seg` ("segmentation issues, often due to dark cytosol") |
| Déficit geral ou só nos PFNd? | **Geral**: esq./dir. = 5,4× nas saídas, 2,0× nas entradas, menor em todos os alvos (LNO1 297 vs 62; FB4B 74 vs 10); fração das saídas para PFNd parecida (86% vs 75%) |
| Mesma mosca, v630 × v783 | Quase sem mudança (saídas 736 → 738; razão 5,43 → 5,41). A revisão entre versões não o corrigiu |
| Correspondência v783 → v630 | Cosseno das saídas: o LNO2 esquerdo recupera a si mesmo (0,97, validação); direito ↔ `720575940622527582` (0,95; entradas 0,76) |
| Referência L/R no FlyWire | 24º mais assimétrico de 3.986 tipos com 1 neurônio por lado (> 99,4%); 31% dos pares com \|log2\| > 2 têm status de outlier, contra 2,3% dos simétricos |
| Hemibrain | LNO2 L/R com 959/939 sítios pré e 6.457/6.044 conexões de saída |

**Leitura:** a assimetria é um **defeito de reconstrução** (segmentação incompleta do LNO2 direito), não do indivíduo.
No modelo dinâmico a velocidade é ideal, então o LNO2 só entra pelos DENOMINADORES da normalização: o LNO2 é
42,7% das entradas dos PFNd de um lado e 9,5% do outro no FlyWire, contra 17–19% no hemibrain. Isso distorce os pesos
internos normalizados dos PFNd por lado. Outros `outlier_seg` nas seleções do FlyWire: 2 Δ7 e 1 FC2C.

## A3 — contagens por neurópilo (pós-hoc)

Surgiu no A2. A entrada total por PFNd é ~350 sinapses no FlyWire e ~1.050 no hemibrain, com a mesma definição
(pares ≥ 5 sinapses, cérebro/volume inteiro) nos dois extratores. Sinapses por neurônio pós-sináptico, sem limiar,
por par de tipos e neurópilo (`src/camada1/comparar_neuropilos.py`):

| Neurópilo | Razão hemibrain/FlyWire (ponderada) | Faixa entre pares |
|---|---|---|
| FB (PFN→hΔB, hΔB↔hΔB, hΔB→PFN, PFN→PFN) | **1,03** | 0,85–1,54 |
| NO (PFN↔PFN, LNO1/LNO2→PFN) | **1,9** | 1,06–3,8 |
| PB (Δ7→PFN, EPG→PFN, SpsP→PFNd) | **4,4** | 2,9–10 |

Uma diferença tão regional e repetida em vários pares é MÉTODO (detecção de sinapses ou reconstrução de
ramos finos), não biologia de um indivíduo. Schlegel et al. 2024 tratam diferenças ≤ 30% como ruído técnico.
Daqui não dá para saber qual conjunto está mais perto do real. A razão também não é uma escala única: varia
2,9–6,8× entre pares dentro da PB, então uma correção por neurópilo não resolveria tudo.

Isso combina com o histórico. A análise estática (só pesos no FB) replicou nos dois conjuntos (18,2° e 11,8°). A
dinâmica depende da bússola (PB), da recorrência e do ganho (NO) e dos denominadores de normalização (que somam
tudo), e divergiu. Hipótese (não testada): os pesos internos normalizados do FlyWire estão distorcidos pela
subcontagem na PB/NO e pelo LNO2, o que explicaria por que embaralhar os pesos ajuda no FlyWire e prejudica no hemibrain.

## Decisão: qual conectoma vira a base?

**APROVADA pelo autor em 2026-10-25.** **Os dois seguem lado a lado, com papéis definidos:**

1. **FlyWire continua a base do PIPELINE.** É o único com o cérebro inteiro: camadas de entrada (LNO, ER),
   tangenciais, e o caminho PFL → LAL → DN que a camada 5 precisa. Tem neurotransmissor medido por neurônio,
   e as etapas 2.1, 2b e P3 estão nele. O hemibrain é parcial (volume cortado, LAL esquerdo incompleto) e
   não tem neurotransmissor previsto.
2. **Hemibrain vira a REFERÊNCIA para testes que dependem de pesos na PB e nos nódulos** (entradas dos PFN,
   bússola, recorrência, ganho). Ali o FlyWire subconta 2–10×, e o LNO2 tem defeito de segmentação documentado.
3. **Regra para a H1a:** um resultado só conta como "fiação da espécie" se replicar nos dois conjuntos. Se divergir,
   vale como resultado do conjunto, com o defeito de método/revisão que explica a divergência declarado. Situação
   atual: estática PFN→hΔB = espécie (replica); dinâmica = só hemibrain (divergência ligada a PB/NO, não à regra).
4. **Lista de defeitos conhecidos do FlyWire** a declarar em toda análise que os use: LNO2 direito, 2 Δ7 e
   1 FC2C `outlier_seg`; subcontagem na PB/NO.

Próximos passos possíveis (não executados):
(a) terceiro conectoma (male CNS ou BANC, como Biswas et al.) para desempatar as contagens na PB/NO. Exige
neuPrint/rede, fora da nuvem;
(b) FlyWire dinâmico com os denominadores dos PFNd sem o LNO2 (ou com o LNO2 espelhado), como sensibilidade declarada.

Limitação geral: uma mosca por conjunto. "Revisão" e "indivíduo" só se separam aqui de forma indireta, por
anotações de qualidade, comparação entre versões da mesma mosca e consistência regional das diferenças.

## C1: terceiro e quarto conectomas (male CNS e BANC), 2026-10-25

Exploratório, com desenho e regra de leitura escritos no config (`C1_quatro_conectomas_pb_no`) antes de extrair.
Pergunta: a subcontagem do FlyWire na PB e nos nódulos (A3) é do FlyWire ou do hemibrain?

**Dados.** Uma fonte só para os quatro conjuntos: as tabelas compiladas pela Lee lab (bucket público
`lee-lab_brain-and-nerve-cord-fly-connectome`, geração de cada objeto fixada). Os conjuntos são:

- male CNS v0.9 (FIB-SEM, Janelia, macho);
- BANC v888 (TEM em cortes seriados, Harvard, fêmea);
- hemibrain v1.2.1 e FAFB/FlyWire v783, como calibração.

A leitura foi em fluxo, só com as sinapses que chegam a PFNd, PFNv e hΔB (script `src/camada1/quatro_conectomas.py`).

**Calibração.** Passou. O hemibrain e o FAFB compilados reproduzem o A3 com até 15% de diferença:

| Neurópilo | C1 (compilado) | A3 |
|---|---|---|
| FB | 0,84 | 0,94 |
| NO | 2,00 | 1,90 |
| PB | 4,54 | 4,68 |

**Sinapses por neurônio pós, razão sobre o FAFB.** Mediana dos pares de tipos do A3:

| | male CNS (FIB-SEM) | hemibrain (FIB-SEM) | BANC (TEM) |
|---|---|---|---|
| PB | 3,28 | 4,54 | 1,02 |
| NO | 3,06 | 2,00 | 1,22 |
| FB | 1,20 | 0,84 | 0,69 (faixa 0,22–23) |

Entrada total em PB + NO + FB, que não depende de onde cada conjunto traça as fronteiras dos neurópilos:

| | male CNS | hemibrain | BANC |
|---|---|---|---|
| PFNd | 2,84 | 2,65 | 1,23 |
| PFNv | 2,97 | 2,88 | 1,81 |
| hΔB | 1,33 | 1,16 | 0,38 |

**Regra pré-declarada.** Ela usa Q = razão do neurópilo dividida pela razão do FB do mesmo conjunto. Na PB, o male CNS
fica como o hemibrain e o BANC como o FlyWire: **caso (ii)**. No NO, os dois ficam como o hemibrain: **caso (i)**. Mas o
caso (i) no NO só aparece por causa da normalização. A suposição de que o FB é comparável entre conjuntos falhou no
BANC, que põe no FB sinapses que os outros três põem no NO (LNO1→PFNv: 36 por PFNv no FB do BANC, 0 nos outros;
PFNv→PFNv: 59 contra 2–6). Isso puxa o FB do BANC para baixo e infla o Q dele. Sem normalizar, e na entrada total
(livre de fronteiras), o BANC fica com o FlyWire também no NO (1,22 e 1,36).

**Leitura.** É a do caso (ii) nos dois neurópilos, por método de imagem e detecção. Os dois FIB-SEM (hemibrain, fêmea,
e male CNS, macho) contam 2,6–3× mais entrada nos PFN que os dois TEM (FAFB e BANC, fêmeas), que concordam entre si.
Sexo e indivíduo não explicam o padrão: o hemibrain, fêmea, se agrupa com o macho. O FB dos PFN para o hΔB
(estática) varia menos entre FIB-SEM e FAFB (0,8–1,3). O BANC é mais baixo no hΔB (0,38), um ponto a parte não
investigado.

O que isso diz sobre a H1a: a divergência dinâmica FlyWire × hemibrain acompanha o MÉTODO de reconstrução, não a mosca.
Não há gabarito para dizer qual método conta "certo" em números absolutos. A regra aprovada ("da espécie" só se
replicar nos dois) continua valendo, com a dependência de método declarada. Um teste que use pesos na PB ou nos NO
deve ser lido como "FIB-SEM" ou "TEM", e o resultado dinâmico do hemibrain (T2) ainda precisa de replicação no male
CNS, do mesmo método, para valer como "do método FIB-SEM" e não "de uma mosca".

Resultados: `resultados/separacao_flywire_hemibrain/C1_quatro_conectomas_pb_no/`
(`resumo.json`, `por_par_neuropilo.csv`, `entrada_total_por_neuropilo.csv`, `extracao.log`). Os extratos, de 3,4 MB e
fora do git, ficam em `data/raw_local/leelab_compiled/extratos/`, com sha256 em `{conjunto}.json`.

## B1: FlyWire sem o LNO2 nos denominadores dos PFNd (2026-10-25)

Exploratório. O desenho e a leitura foram escritos no config (`B1_flywire_sem_lno2_denominador`) antes de rodar. Rodou
na nuvem, 3,4 h por braço. Código: `src/camada2/separacao_b1.py`. Resultados:
`resultados/separacao_flywire_hemibrain/B1_flywire_sem_lno2_denominador/` (`RESUMO.md` do agente, `media/` e `minima/`).

**O que mudou.** Só o denominador de cada PFNd, que passa a excluir as sinapses do LNO2, e só nas linhas da matriz
interna. A interface ficou igual: bússola equalizada e peso da VEL ideal 0,3829, conferido por asserção. O LNO2 projeta
para o lado oposto, e é o LNO2 direito, com defeito, que dá poucas sinapses aos PFNd esquerdos. Por isso os fatores
foram 1,11 nos PFNd esquerdos e 1,78 nos direitos, em média.

| | Braço `media` (principal) | Braço `minima` (secundário) |
|---|---|---|
| Referência (com LNO2) | A1 | rodada 3 congelada |
| Conectoma, com LNO2 → sem LNO2 | 72,2° → 72,3° | 79,7° → 71,6° |
| Pesos embaralhados com erro ≤ conectoma | 0,9 → 0,9 | 0,7 → 0,4 |
| Religados com erro ≤ conectoma | 0,3 → 0,3 | 0,2 → 0,1 |
| Pareado (embaralhados / religados) | −17,0° / +7,9° | +2,0° / +15,5° |
| Nulos que mudam mais de 2° | 1 de 20 (máx. 2,4°) | 4 de 20 (máx. 22,3°) |
| Leitura declarada | caso 3, sem melhora | caso 2, melhora parcial |

**Leitura oficial: caso 3.** Vale o braço principal, que foi pré-designado. Tirar o LNO2 com defeito dos denominadores
não explica a divergência dinâmica FlyWire × hemibrain. A hipótese que sobra é a subcontagem na PB e nos nódulos (A3),
que este teste não corrige e que o C1 (acima) liga ao método de reconstrução (FIB-SEM × TEM).

**Ressalva sobre o braço `minima`.** A melhora de 8° no conectoma não deve ser lida como efeito do LNO2. No mesmo braço,
4 de 20 nulos mudaram mais de 2° sem nenhuma mudança própria além dos mesmos denominadores (embaralhados semente 6:
−22,3°; semente 9: +6,4°; semente 2: +2,9°; religados semente 1: +15,7°). Pela regra da validade mínima (pior
trajetória), uma correção pequena troca o candidato selecionado. O valor novo do conectoma (71,6°) é quase o mesmo que
ele tem pela regra média, com ou sem LNO2 (72,2–72,3°). Isso reforça que a regra mínima é instável, um dos motivos que
já tinham levado à regra média no T2 do hemibrain.
