# Generalização da soma vetorial: resultados (27/12/2026)

**Agente B2, nuvem (Linux, Python 3.13).** O [pré-registro](generalizacao_soma_protocolo.md) foi registrado em `0b3fd78`
antes de calcular qualquer erro do FlyWire, de D perturbado ou de fiações com as sementes novas. O código foi congelado em `54d0632`.
A decisão do regime foi gravada em `8e7da61`, antes de as missões começarem. Os valores estão em
[`config/generalizacao_soma.yaml`](../config/generalizacao_soma.yaml) e os dados em [`resultados/generalizacao_soma/`](../resultados/generalizacao_soma/).
O protocolo de origem é o do [PR #89](interface_fiacao_final.md). **Fabio autorizou a tarefa, mas não revisou este protocolo
antes do congelamento.** Nenhuma regra foi alterada depois dos dados.

> **Errata de P2 (27/12/2026, revisão do Agente A no PR #96).** Até `9b4b8e9`, o código calculava P2 como D − mediana(D perturbado),
> com o sinal oposto ao pré-registrado. A análise derivada foi refeita com o sinal correto, mediana(D perturbado) − D, a partir do
> `regime.csv.gz` gravado. Nenhuma simulação, semente ou fiação foi refeita. Em todas as direções, a conjunção de P2 passa de
> inconclusiva a **não inferior**. Em voo frontal, continua equivalente. As missões não dependiam de P2. Detalhes e hashes estão na
> [errata](generalizacao_soma_errata.md). A decisão original está preservada byte a byte em `decisao_regime_pre_errata.json`.
> Em `11c8cdb`, o registro `errata_p2.P2_antes` saiu igual ao P2 novo, por um alias no código. Ele foi corrigido sem recálculo e agora
> guarda o P2 original.

## Resumo

| Pergunta | Natureza | Decisão pela regra registrada | Leitura |
|---|---|---|---|
| **G** · o resultado vale no FlyWire v783? | generalização biológica | **Generaliza em parte.** Em voo frontal, D é superior às duas famílias que embaralham pesos e só não inferior às duas que religam. Em todas as direções, é superior às quatro. Nas missões, D erra menos que os nulos e os uniformes, mas a permanência no raio não o separa deles. | O terceiro animal repete a vantagem sobre os pesos embaralhados, mas não sobre as religações em voo frontal. D do FlyWire erra 15,3 m/100 m em voo frontal, contra 2,3 e 2,7 nos outros dois. |
| **P** · a vantagem resiste a ±30% nos pesos? | sensibilidade metodológica | **Resiste.** P1 é superior nas quatro famílias, nas duas métricas e nos dois conectomas, com AUC ≥ 0,99. P2 (corrigido pela errata) é equivalente em voo frontal e não inferior em todas as direções. | Erros de peso da ordem do ruído técnico não apagam a vantagem. Em todas as direções, D perturbado erra 1–2 m/100 m a mais que D. Não inferior se refere ao D original e não significa que a perturbação seja equivalente. |
| **L** · a vantagem depende da fase anatômica na leitura? | sensibilidade metodológica | **Depende em parte.** L3 replicou F1–F4 com sementes novas. Com LW, D é superior nas quatro famílias só em todas as direções. Em voo frontal, é não inferior. Com LF, é superior em todas as direções e não superior em voo frontal, como previsto. | Em todas as direções, a vantagem não depende de supor a fase anatômica. Em voo frontal, uma parte dela vem dessa suposição. |
| **M** · que propriedades sustentam a vantagem? | exploratória | Sem decisão. | A vantagem está no bloco PFN → hΔB. Trocar só esse bloco leva D ao nível dos nulos. Devolver esse bloco medido aos religados recupera quase toda a diferença. As recorrências quase não importam. |

**P e L não são evidência de generalização biológica, e G não diz nada sobre a robustez do método.** Três animais não estimam a
variação na espécie.

## Como ler

- A **soma vetorial** é a computação em que os PFNd e os PFNv carregam a direção da bússola com amplitudes moduladas pela velocidade
  e os hΔB somam essas senoides para representar a direção e a rapidez do deslocamento. Os hΔB são neurônios colunares do corpo em
  leque (FB). Eles recebem os PFN e não integram: dão a velocidade instantânea (Lyu et al. 2022; Lu et al. 2022).
- **D** é o circuito PFN → hΔB com a fiação medida. **B** usa pesos ideais nas fases medidas e **A**, oito colunas ideais. As
  **fiações nulas** mantêm os neurônios e mexem nas ligações: pesos embaralhados entre as arestas existentes, religação que preserva
  os graus, e as duas operações dentro de cada par de tipos (em blocos). Neste subcircuito todo neurônio é colinérgico, então religar
  por graus já preserva o sinal E/I.
- Toda fiação recebe o **mesmo orçamento de calibração** do PR #89: a grade de 9 células de entrada, o ponto de operação, as
  80 sementes 15001–15080, o custo J e o desempate. Uma fiação sem célula utilizável recebe erro 100 e não é descartada.
- `erro_cruzeiro` mede o vetor de velocidade lido em voo frontal a 12 m/s e `erro_geral`, em todas as direções até 12 m/s, na grade
  regular fora da calibração. Ambos estão em m/100 m.
- O **FlyWire** foi reconstruído por microscopia de transmissão em cortes seriados (ssTEM). O Hemibrain e o Male CNS usaram FIB-SEM.
  O FlyWire tem contagens 2–10× menores na ponte protocerebral (PB) e nos nódulos (NO). O LNO2 direito é `outlier_seg`. O subcircuito
  tem 40 PFNd, 21 PFNv, 18 hΔB e 780 arestas, contra 1.343 e 1.433 nos outros dois.

## G · FlyWire v783

### Regime

200 fiações novas por família. Holm entre as quatro famílias. Ganho = mediana dos nulos − D, com IC95 por reamostragem.

| Métrica | Família | D | Mediana dos nulos | Ganho [IC95] | Nulos ≤ D | p de Holm | Classe |
|---|---|---:|---:|---:|---:|---:|---|
| voo frontal | pesos embaralhados | 15,34 | 31,14 | 15,8 [14,1; 18,3] | 1/200 | 0,030 | superior |
| | religado por graus | | 21,42 | 6,1 [5,0; 6,7] | 34/200 | 0,174 | não inferior |
| | embaralhado em blocos | | 30,26 | 14,9 [13,6; 17,1] | 0/200 | 0,020 | superior |
| | religado em blocos | | 28,51 | 13,2 [10,7; 14,1] | 13/200 | 0,139 | não inferior |
| todas as direções | pesos embaralhados | 42,01 | 149,6 | 107,6 [103,0; 111,3] | 0/200 | 0,020 | superior |
| | religado por graus | | 135,4 | 93,4 [86,9; 99,2] | 0/200 | 0,020 | superior |
| | embaralhado em blocos | | 145,5 | 103,5 [99,4; 107,8] | 0/200 | 0,020 | superior |
| | religado em blocos | | 140,0 | 98,0 [93,0; 100,4] | 0/200 | 0,020 | superior |

O ganho contra os religados é grande na mediana, mas 34 e 13 religados erraram menos que D em voo frontal, o melhor com 6,6 m/100 m.
Com 200 nulos e Holm, essas posições não passam no teste por posição. Pela regra registrada, a vantagem em voo frontal **generaliza em
parte**. Em todas as direções, D é superior às quatro famílias, e esse resultado é lido à parte.

Relato do regime (mesma calibração):

| Modelo | Voo frontal | Todas as direções | Ponto de operação |
|---|---:|---:|---|
| D medido | 15,34 | 42,01 | fração 1, alvo PFN |
| D com pesos uniformes globais | 25,67 | 159,9 | fração 0, alvo todos |
| D com pesos uniformes por bloco | 26,78 | 151,9 | fração 0, alvo todos |
| B (pesos ideais nas fases medidas) | 11,11 | 47,59 | fração 1, alvo PFN |
| A (oito colunas ideais) | 0,005 | 0,005 | fração 1, alvo todos |

No FlyWire, B erra menos que D em voo frontal, ao contrário dos outros dois animais no PR #76. Em todas as direções, D erra menos que B.

Falhas de calibração no FlyWire: nenhuma fiação ficou sem célula, 251 de 800 nulos não atingiram a folga pela regra e 30 saturaram.
No Hemibrain foram 11 sem folga e no Male CNS, 33, com 3 biestáveis e 25 saturados. Essas fiações seguem na análise com o erro que tiveram.

### Missões

Voo reto de 2 km a 12 m/s, filtro robusto, folga de energia de 1,3 e raio de recuperação de 100 m. As famílias superiores em voo
frontal no regime foram as duas que embaralham pesos. As 20 primeiras fiações de cada uma voaram 50 voos, e os uniformes voaram 400.
Decidem o erro do vetor de retorno (m/100 m) e a permanência por 60 s no raio, com margens de 1 e 0,05.

| Condição | Comparador de D | Erro: ganho [IC95] | Classe | Permanência: ganho [IC95] | Classe |
|---|---|---:|---|---:|---|
| C1 (ruído) | pesos embaralhados (20 × 50) | 16,7 [11,6; 22,5] | superior | 0,039 [−0,002; 0,100] | não inferior |
| | embaralhado em blocos (20 × 50) | 18,4 [12,8; 24,7] | superior | 0,039 [−0,002; 0,100] | não inferior |
| | uniforme global (400) | 10,6 [8,7; 12,5] | superior | 0,040 [0,019; 0,060] | não inferior |
| | uniforme por bloco (400) | 11,4 [9,5; 13,4] | superior | 0,040 [0,019; 0,060] | não inferior |
| C4 (falhas) | pesos embaralhados | 16,6 [11,5; 22,3] | superior | 0,000 [0,000; 0,000] | equivalente |
| | embaralhado em blocos | 18,2 [12,7; 24,5] | superior | −0,001 [−0,006; 0,000] | equivalente |
| | uniforme global | 10,7 [8,8; 12,7] | superior | 0,043 [0,021; 0,063] | não inferior |
| | uniforme por bloco | 11,4 [9,5; 13,4] | superior | 0,043 [0,021; 0,063] | não inferior |

Médias por modelo ([tabela](../resultados/generalizacao_soma/tabela_G_missoes_medias.csv)):

| Modelo | Erro C1 | Entrada C1 | Permanência C1 | Erro C4 | Entrada C4 | Permanência C4 |
|---|---:|---:|---:|---:|---:|---:|
| D medido | 15,9 | 23% | 4,0% | 15,9 | 25% | 4,2% |
| nulos embaralhados | 32,7–34,3 | 22–28% | 0,1% | 32,5–34,1 | 24–28% | 0–0,1% |
| uniformes | 26,4–27,3 | 26% | 0% | 26,6–27,3 | 24–30% | 0% |
| B | 11,5 | 41% | 10,2% | 11,6 | 39% | 10,8% |
| A | 2,81 | 95% | 90,2% | 3,56 | 81% | 75,8% |
| convencional | 2,82 | 95% | 90,8% | 3,56 | 81% | 76,0% |

Na missão, D erra menos que todos os comparadores, como no regime. A permanência não separa D dos nulos porque D quase nunca
permanece no raio: 4% dos voos, contra 0–0,1% dos nulos. É um efeito de piso, não uma equivalência funcional. Pela regra, D não é
superior em permanência, e a missão também **generaliza em parte**. Os uniformes repetem o padrão: os pesos medidos reduzem o erro
do vetor em 10,6–11,4 m/100 m, mas a permanência fica na classe não inferior.

Relato: D erra 4,4 m/100 m a mais que B em C1 e 4,3 em C4 (classe inferior), e 13 a mais que a convencional. A e a convencional são
equivalentes nas três métricas. No FlyWire, a soma vetorial com a fiação medida não serve como reserva de navegação, mesmo superando os nulos.

## P · ±30% nos pesos

Cada uma das 100 versões de D multiplica cada aresta interna por um fator independente U(0,7; 1,3) e é recalibrada. As referências
são os 100 nulos novos por família de L, com leitura L3.

**P1 · vantagem** (ganho = mediana dos nulos − mediana de D perturbado; superior exige IC acima de 1 e limite inferior da AUC acima de 0,95):

| Métrica | Conectoma | Ganho mínimo entre as famílias [IC95] | AUC mínima [IC95] | Classe nas quatro |
|---|---|---:|---:|---|
| voo frontal | Hemibrain | 15,8 [13,4; 18,8] (religado por graus) | 0,997 [0,990; 1,000] | superior |
| | Male CNS | 15,4 [13,5; 19,8] (religado em blocos) | 1,000 [0,999; 1,000] | superior |
| todas as direções | Hemibrain | 88,8 [82,4; 99,7] (religado por graus) | 1,000 | superior |
| | Male CNS | 101,8 [96,8; 112,9] (religado por graus) | 1,000 | superior |

**P2 · estabilidade** (mediana de D perturbado − D, margem 1; corrigido pela [errata](generalizacao_soma_errata.md)). Uma diferença
positiva significa que a perturbação piora D, isto é, favorece o D original:

| Métrica | Conectoma | D | Mediana perturbada | q05–q95 | Diferença [IC95] | Classe | Conjunção |
|---|---|---:|---:|---|---:|---|---|
| voo frontal | Hemibrain | 2,31 | 2,63 | 1,74–3,50 | +0,32 [+0,27; +0,48] | equivalente | **equivalente** |
| | Male CNS | 2,72 | 3,06 | 2,03–4,18 | +0,33 [+0,14; +0,46] | equivalente | |
| todas as direções | Hemibrain | 21,10 | 22,11 | 18,83–25,42 | +1,01 [+0,57; +1,54] | não inferior | **não inferior** |
| | Male CNS | 13,56 | 15,41 | 12,60–19,34 | +1,86 [+1,10; +2,40] | superior | |

Antes da errata, as classes em todas as direções eram inconclusiva (Hemibrain), inferior (Male CNS) e inconclusiva (conjunção).

**Como ler as classes de P2.** As classes vêm do PR #89 e se referem ao **D original** contra as versões perturbadas.
- *Equivalente* é a única classe que indica estabilidade: a perturbação não muda D além de 1 m/100 m.
- *Não inferior* significa que o D original não é pior que as versões perturbadas além da margem. **Não significa que a perturbação
  seja equivalente:** o IC admite uma piora maior que a margem.
- *Superior* significa que a perturbação piora D além da margem.

A vantagem sobre os nulos **resiste** pela regra registrada (P1). D é estável sob ±30% em voo frontal. Em todas as direções, a
estabilidade não foi demonstrada: ±30% piora D em 1 a 2 m/100 m, e no Male CNS a piora passa da margem. Mesmo assim, a pior versão
perturbada fica muito abaixo da mediana dos nulos.

Relato (50 versões cada; [tabela](../resultados/generalizacao_soma/tabela_P_variantes.csv)):

| Variante | Hemibrain, voo frontal (mediana) | Male CNS, voo frontal | Hemibrain, todas | Male CNS, todas |
|---|---:|---:|---:|---:|
| ±15% por aresta | 2,33 | 2,70 | 21,4 | 14,0 |
| ±30% por aresta (principal) | 2,63 | 3,06 | 22,1 | 15,4 |
| ±50% por aresta | 2,99 | 3,33 | 24,9 | 19,0 |
| ±30% por par de tipos (viés de detector) | 2,34 | 2,75 | 21,3 (q95 34,3) | 15,4 (q95 28,3) |

A degradação cresce com a amplitude. O fator único por par de tipos quase não muda o voo frontal, mas em todas as direções produz uma
cauda: no Hemibrain, 2 de 50 versões ficam acima do melhor nulo (35,5) e, no Male CNS, 4 de 50 (27,5). No FlyWire, ±30% por aresta
mantém D em 15,6 (voo frontal) e 42,9 (todas as direções), com q95 de 17,2 e 45,7.

![Perturbação](../resultados/generalizacao_soma/fig_perturbacao.png)

## L · leitura anatômica × alternativas

As três leituras são lineares no estado da rede e escolhem a própria célula na mesma grade, com o mesmo J e as mesmas amostras.
**L3** usa a fase anatômica de cada hΔB (a posição da coluna no FB). **LW** usa a fase implícita na própria fiação: a média das fases
dos PFN que chegam ao hΔB, ponderada pelos pesos, com 180° a mais para os PFNv. **LF** usa a fase funcional medida nas amostras
de cruzeiro da calibração, com um parâmetro a mais por hΔB. Cem nulos novos por família e conectoma. Holm entre as quatro famílias e
conjunção nos dois conectomas.

| Leitura | Métrica | Hemibrain: D, mediana dos nulos, classes | Male CNS: D, mediana dos nulos, classes | Conjunção |
|---|---|---|---|---|
| L3 (réplica) | voo frontal | 2,31; 18,4–27,5; 4 superiores | 2,72; 18,5–31,9; 4 superiores | **superior** nas 4 |
| | todas | 21,1; 111–145; 4 superiores | 13,6; 117–147; 4 superiores | **superior** nas 4 |
| LW | voo frontal | 2,98; 4,1–8,2; 4 não inferiores (2–17 nulos ≤ D) | 2,23; 4,7–8,3; 3 superiores, religado em blocos não inferior (5 ≤ D) | **não inferior** nas 4 |
| | todas | 20,9; 64–81; 4 superiores | 11,9; 56–79; 4 superiores | **superior** nas 4 |
| LF | voo frontal | 4,20; 4,0–10,2; pesos embaralhados não inferior, embaralhado em blocos superior, religados equivalentes (51 e 54 ≤ D) | 6,82; 4,7–8,4; embaralhados não inferiores, religados inferiores (86 e 89 ≤ D) | embaralhados **não inferior**, religados **inconclusiva** |
| | todas | 29,1; 86–90; 4 superiores | 31,0; 79–91; 4 superiores | **superior** nas 4 |

- **L3** replica o F1–F4 do PR #89 com sementes novas: nenhum nulo igualou D em nenhuma métrica.
- **LW** confirma a previsão em todas as direções. Em voo frontal, os nulos com a fase da sua própria fiação erram 4–8 m/100 m,
  muito menos que os 18–32 com a fase anatômica de D. Parte da vantagem de L3 em voo frontal vem, portanto, de os nulos serem lidos
  com uma fase que não é a deles. D continua com a menor mediana em LW, mas não passa no teste por posição no Hemibrain.
- **LF** confirma as duas previsões. O resultado em voo frontal já era conhecido no PR #89.
- Ruído de 1% e 5% nas taxas e o linear ótimo estão na [tabela de relato](../resultados/generalizacao_soma/tabela_L_ruido_relato.csv).
  Com L3, D segue sem nenhum nulo à frente nos dois conectomas com ruído. Com o linear ótimo sem ruído, D erra 0,44 e 0,83 m/100 m em
  voo frontal, e 13 e 68 nulos igualam D. Com 1% de ruído, nenhum nulo iguala D.
- Na célula escolhida por L3, LW piora D (6,6 contra 3,0 no Hemibrain; 5,0 contra 2,2 no Male CNS), e LF quase não muda. A comparação só é justa com
  cada leitura na sua própria célula, como registrado.

Relato do FlyWire (200 nulos): com LW, D é superior às quatro famílias em todas as direções. Em voo frontal, é não inferior aos
embaralhados, inferior ao religado por graus (151 de 200 ≤ D) e inconclusivo contra o religado em blocos. Com LF, D é inferior às
quatro em voo frontal e não inferior em todas as direções. No FlyWire, a vantagem frontal de D só aparece com a fase anatômica.

![Leitura LW](../resultados/generalizacao_soma/fig_regime_LW.png)

## M · propriedades da fiação (exploratório)

**M2 · necessidade.** Embaralhar os pesos de um só bloco de D (20 sementes) ou uniformizá-los, mantendo o resto medido:

| Bloco manipulado | FlyWire (frontal; todas) | Hemibrain | Male CNS |
|---|---|---|---|
| nenhum (D) | 15,3; 42,0 | 2,31; 21,1 | 2,72; 13,6 |
| PFN → hΔB embaralhado | **30,2; 152** | **29,4; 143** | **30,7; 147** |
| PFN → hΔB uniforme | **26,3; 151** | **11,3; 114** | **18,6; 145** |
| PFN → PFN embaralhado | 15,3; 42,2 | 2,66; 22,5 | 3,41; 15,1 |
| hΔB → hΔB embaralhado | 15,5; 41,5 | 2,71; 21,2 | 2,68; 13,4 |
| hΔB → PFN embaralhado | 15,3; 42,0 | 2,31; 21,1 | 2,71; 13,6 |

Os valores são medianas. Só o bloco PFN → hΔB é necessário: embaralhar os pesos dentro de cada par de tipos desse bloco, mantendo
quem se liga a quem, leva D ao nível dos nulos nos três animais. As recorrências mudam D em até 0,7 m/100 m em voo frontal.

**M3 · suficiência.** Vinte religados por graus recebem de volta o bloco PFN → hΔB medido (transplante) ou passam a ter o mesmo
total de entrada por hΔB. Comparação pareada com o mesmo nulo:

| Conjunto | Religados (frontal; todas) | Com o bloco medido | Melhora pareada mediana | Fração que melhora | Totais iguais por hΔB | D |
|---|---|---|---|---|---|---|
| FlyWire | 17,1; 142 | 14,2; 50,1 | 4,4; 92,9 | 0,85; 1,00 | 17,6; 140 | 15,3; 42,0 |
| Hemibrain | 19,8; 115 | 3,70; 38,3 | 15,1; 77,3 | 1,00; 1,00 | 21,5; 125 | 2,31; 21,1 |
| Male CNS | 24,1; 118 | 3,96; 33,0 | 20,4; 85,1 | 0,95; 1,00 | 25,0; 115 | 2,72; 13,6 |

Devolver o bloco medido recupera quase toda a diferença em voo frontal no Hemibrain e no Male CNS. No FlyWire, o transplante chega a
14,2, abaixo de D. Igualar os totais por hΔB não ajuda. O que resta entre o transplante e D em todas as direções vem do resto da fiação.

**M1 · associações.** Nos nulos dos três animais, o erro em voo frontal cai com o alinhamento vetorial PFNd → hΔB
(ρ de −0,26, −0,24 e −0,26, IC95 sem o zero). O alinhamento PFNv → hΔB tem o sinal oposto (ρ de +0,36, +0,20 e +0,18). A fração de
arestas originais e o peso das recorrências se associam a mais erro, mas essas associações misturam as famílias: os embaralhados
preservam todas as arestas e erram mais que os religados. Em D perturbado, no Hemibrain e no Male CNS, o alinhamento PFNd associa-se a mais erro em todas as
direções (ρ 0,46 e 0,38), com o sinal oposto ao dos nulos. As demais associações em D perturbado têm |ρ| ≤ 0,2. Associação não é causa.

**Leitura de M.** A vantagem da fiação medida nesta soma vetorial está na atribuição dos pesos medidos às ligações PFN → hΔB. Essas
intervenções não separam topologia de pesos dentro do bloco, mas embaralhar só os pesos, mantendo a topologia, já basta para perdê-la.

![Mecanismo](../resultados/generalizacao_soma/fig_mecanismo.png)

## Controles e conferências

| Controle | Resultado |
|---|---|
| Reprodução: D e a semente 17101 de cada família do PR #89, nos dois conectomas | passou (`D_recalibrado_igual_ao_publicado`); diferenças ≤ 5e-8 nas métricas |
| Dinâmica: ponto fixo × 12 s simulados em D, B e A do FlyWire e D dos outros dois | passou (diferença relativa 0) |
| Controle negativo: bússola parada em D | passou; 100,3 m/100 m nos três (limite 50) |
| Integridade: células completas, erros finitos, fiações distintas, nenhuma igual a uma publicada, religado por graus = graus e E/I, perturbadas ≠ D | passou |
| Pareamento das missões: mesma assinatura dos sinais filtrados em todos os modelos | passou (`sinais_identicos`); também `completa`, `erro_finito` e permanência ⇒ parada ⇒ entrada |
| Conferência independente (`scripts/generalizacao_soma_conferencia.py`, sem importar `src/`) | passou: 258 pares de fiação e leitura com maior diferença de 3,4e-13 nas métricas e 0 divergências nas decisões do regime e das missões. Até `9b4b8e9`, o conferidor repetia o sinal invertido de P2 e não detectou o erro. Corrigido, passou a comparar classe e estimativa por conectoma e a ler a definição do sinal no pré-registro. Contra a decisão original, acusa as 4 estimativas e a conjunção de P2 |

As métricas exatas da conferência vêm de `metricas_exatas` em `fiacoes.json.gz`, porque o CSV grava 9 algarismos e não permite
verificar a tolerância de 1e-9. Essa mudança de implementação está no `historico` do YAML.

## Custo, plataforma e reprodutibilidade

- **Plataforma:** nuvem do Claude Code, Linux 6.18 x86_64, glibc 2.39, Python 3.13.18, numpy 2.5.3, scipy 1.18.1, pandas 3.0.5,
  `OMP_NUM_THREADS=1`, 4 processos. As comparações confirmatórias usam só fiações calculadas aqui.
- **Regime:** 2.603 fiações em 3 h 18 min (01:22–04:40 UTC). Calibração de 5 a 52 s por fiação. Missões: 184 lotes de 50 voos em 43 min (04:41–05:24 UTC). Conferência independente: 40 s.
- **Conectomas:** FlyWire v783 (lim5, anotações v3.2.0), Hemibrain v1.2 e Male CNS **v0.9**, como no PR #89. Os sha256 das entradas,
  do código e das saídas estão em `decisao_regime.json` e `decisao_missoes.json`.
- **Sementes:** 19001–21400, inéditas (verificadas em `config/`, `src/`, `scripts/`, `tests/` e em toda coluna de semente de
  `resultados/`). Calibração 15001–15080 em toda fiação, como no PR #89. Reprodução com a 17101, já publicada. Ensaio só com sementes
  já vistas. Bootstrap com a semente 19699.
- **Parâmetros ajustados:** cada leitura tem 12 parâmetros lineares e LF tem mais um por hΔB (18 no FlyWire e 19 no Hemibrain e no
  Male CNS). A célula de entrada e o ponto de operação são escolhidos pela regra do PR #89 em cada fiação. Nenhum peso sináptico é treinado.
- Os lotes intermediários (`regime/` e `missoes/`, 39 MB) não foram versionados. Os arquivos consolidados permitem refazer as decisões e a conferência.

## Testes

Suíte completa no commit `bc0c2ba` (o mesmo código congelado em `54d0632`), na nuvem descrita acima, com `OMP_NUM_THREADS=1`:
**652 passaram e 1 foi ignorado, em 8 min 42 s.** Os 5 avisos são de `fork()` em processo com threads, de testes anteriores a esta tarefa.
Os 18 testes de `tests/test_generalizacao_soma.py` cobrem as faixas de sementes, as perturbações, as manipulações por bloco, o
transplante, os totais iguais, LW = L3 com a fase anatômica, as classes do PR #89, as regras do estágio 1, P1 e P2, o ganho cruzado,
o bloqueio do estágio final em rascunho, a recusa do ensaio na pasta de resultados, a lista fixa de tarefas e a conferência
independente das métricas. A mesma suíte passou antes do congelamento (652 e 1, 609 s). Não houve execução no Mac nem no Linux de referência.

**Depois da errata de P2:** suíte completa no commit `aed35fc` (código corrigido), na mesma nuvem: **653 passaram e 1 foi ignorado,
em 9 min 57 s.** O teste novo `test_p2_usa_o_sinal_preregistrado` exige a definição do pré-registro e cobre piora, melhora e o caso
não inferior. Os 19 testes do módulo passam.

**Depois da correção do registro `P2_antes`:** suíte completa no commit `fd60ceb`, com o registro já corrigido:
**655 passaram e 1 foi ignorado, em 9 min 15 s.** Os 21 testes do módulo passam, entre eles os dois de integridade da errata
(veja a [errata](generalizacao_soma_errata.md#correção-do-registro-p2_antes-revisão-do-agente-a-em-11c8cdb)).

## Limitações

- **Uma conclusão de P ou L não é evidência biológica, e G não testa o método.** A conclusão de G se apoia num único animal reconstruído
  por ssTEM, com subcontagem conhecida na PB e no NO e o LNO2 direito defeituoso.
- O FlyWire tem metade das arestas dos outros dois no subcircuito e D erra 6× mais em voo frontal. A comparação com os nulos é relativa
  ao próprio animal.
- Holm corrige as quatro famílias dentro de cada conjunto, métrica e leitura, não entre perguntas. Com 100 nulos, o p mínimo é 0,0099
  e, no pior caso de Holm, nenhum nulo à frente de D é tolerado.
- LW depende das fases dos PFN, que vêm da bússola medida. LF usa um parâmetro a mais por hΔB.
- M é exploratória. As intervenções por bloco não separam topologia de pesos, e as associações de M1 misturam famílias.
- A simulação de missão é cinemática, sem vento, curvas ou PX4. Os erros de sensores de C1 e C4 são os do PR #76 e não foram validados
  com logs do M30.
- **O [T2 negativo do FlyWire](separacao_flywire_hemibrain.md) e a H2 continuam válidos.** Eles usaram outra interface, outra leitura
  e outra pergunta.
- O protocolo não foi revisado por Fabio antes do congelamento. A plataforma é só a nuvem; não houve conferência no Mac.

## O que este resultado não muda

O estado de H1a e H1c no `CLAUDE.md` e no panorama fica para Fabio e o Agente A. A H3 e a bússola não foram tocadas.
