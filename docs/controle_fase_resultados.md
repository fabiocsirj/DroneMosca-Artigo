# Controle angular das contagens PFN → hΔB: resultados (experimento 2.3 do artigo 1)

**Com as contagens permutadas só dentro de faixas de 30° de diferença de fase, as redes mantiveram 86% e 91% da vantagem de D sobre a
referência sem faixa angular no voo frontal, e 97% e 93% na grade multidirecional (Hemibrain e Male CNS). Restou um erro adicional de
2,3 a 9,3 p.p. em relação a D. No voo frontal, esse resíduo variou com a largura e a posição das faixas e foi equivalente a zero em
algumas variantes. Na grade multidirecional, ficou acima da margem em todas.**

[Protocolo](controle_fase_protocolo.md) (registrado em `2a1300d`, custo em `06dea1f`, ambos antes do lote) · [configuração](../config/controle_fase.yaml) ·
[código](../src/camada2/controle_fase.py) · [testes](../tests/test_controle_fase.py) · dados em [`resultados/controle_fase/`](../resultados/controle_fase/)

Erros em porcentagem da distância percorrida. Diferenças em pontos percentuais (p.p.). IC de 95% com 10 mil reamostragens de redes.
Dois valores separados por "e" são Hemibrain v1.2 e Male CNS v0.9.

## O que foi comparado

| Rede | Contagens no bloco PFN → hΔB | Demais conexões, entradas, $N_i$, fases e calibração |
|---|---|---|
| **D** | Medidas | Medidas, recalibração L3 da análise principal |
| **Angular 30°** | Permutadas dentro de tipo × lado do PFN × faixa de 30° de $\Delta$, centrada no alvo de B | Iguais a D |
| **Referência** | Permutadas dentro de tipo × lado do PFN, sem faixa | Iguais a D |
| Sensibilidade | Faixas de 15°, 60° e 30° deslocada de 15° | Iguais a D |

Duzentas redes por família e conjunto, 2.002 recalibrações ao todo. Todas calibraram, nenhuma ficou sem folga e nenhuma foi descartada.

## Execução

| Etapa | Quando (UTC) | Conteúdo |
|---|---|---|
| Registro | 31/12, antes de 03h52 | Protocolo, sementes, critérios, código e testes em `2a1300d` |
| Piloto | 03h53 | 8 redes de custo, sem gravar erros: 2,9 s por rede e 170 MB por processo. Previsão de 25 min, limite de 1 h (`06dea1f`) |
| Lote | 03h53 a 04h21 | 2.002 redes em 28 min com 4 processos, 1,9 h de CPU |
| Análise | 04h22 | `controle_fase.py analisar`, sem mudança de regra |

**Conferências obrigatórias, todas aprovadas:** cobertura completa, D igual ao publicado com tolerância relativa de $10^{-6}$,
métricas finitas, fiações distintas em cada família e nenhuma igual a D.

## Decisões registradas

![Erro por rede](../resultados/controle_fase/fig_controle_fase.png)

### Voo frontal

| | Hemibrain | Male CNS |
|---|---:|---:|
| D | 2,31 | 2,72 |
| Mediana do controle angular | 5,7 | 5,0 |
| Mediana da referência | 26,3 | 27,2 |
| **Q1** angular − D | +3,4 [3,2; 3,6], superior, $p_{\mathrm{Holm}}$ = 0,010 | +2,3 [2,1; 2,5], superior, $p_{\mathrm{Holm}}$ = 0,040 |
| **Q2** referência − D | +24,0 [20,1; 28,4], superior | +24,5 [20,7; 29,9], superior |
| **Q3** referência − angular | +20,6 [16,7; 24,9], superior | +22,2 [18,5; 27,7], superior |
| **Q4** fração explicada | **0,86** [0,83; 0,88] | **0,91** [0,89; 0,92] |
| Leitura registrada | explica parte | explica parte |

**Leitura geral: explica parte.** Nenhuma rede angular do Hemibrain igualou D. No Male CNS, 7 de 200 (3,5%) igualaram ou superaram D.

### Grade multidirecional

| | Hemibrain | Male CNS |
|---|---:|---:|
| D | 21,10 | 13,56 |
| Mediana do controle angular | 24,0 | 22,9 |
| Mediana da referência | 132,8 | 139,1 |
| **Q1** angular − D | +2,9 [2,5; 3,5], **não inferior**, $p_{\mathrm{Holm}}$ = 0,21 | +9,3 [8,1; 10,4], superior, $p_{\mathrm{Holm}}$ = 0,015 |
| **Q2** referência − D | +111,7 [99,9; 121,4], superior | +125,6 [116,3; 131,5], superior |
| **Q3** referência − angular | +108,7 [96,8; 118,6], superior | +116,3 [106,9; 122,3], superior |
| **Q4** fração explicada | **0,97** [0,97; 0,98] | **0,93** [0,92; 0,94] |
| Leitura registrada | inconclusiva | explica parte |

**Leitura geral: difere entre os conjuntos.** No Hemibrain, o IC da diferença de medianas ficou acima da margem, mas 42 das 200 redes
angulares (21%) erraram tanto quanto D ou menos. Pela regra registrada, a superioridade exige também a posição, e a classe ficou
"não inferior". Isso não indica igualdade: a classe "equivalente" exigiria o IC dentro de ±1 p.p.

## Sensibilidade às faixas (relato, sem decisão)

| | Faixa | Família − D [IC] | Redes ≤ D | Referência − família [IC] | Fração [IC] |
|---|---|---:|---:|---:|---:|
| **Frontal, Hemibrain** | 30° (principal) | +3,4 [3,2; 3,6] | 0 | +20,6 | 0,86 [0,83; 0,88] |
| | 15° | +0,7 [0,5; 0,8] | 50 | +23,3 | 0,97 [0,96; 0,98] |
| | 60° | +1,0 [0,8; 1,1] | 39 | +22,9 | 0,96 [0,95; 0,97] |
| | 30° deslocada | −0,0 [−0,1; 0,2] | 100 | +24,0 | 1,00 [0,99; 1,01] |
| **Frontal, Male CNS** | 30° (principal) | +2,3 [2,1; 2,5] | 7 | +22,2 | 0,91 [0,89; 0,92] |
| | 15° | +0,2 [0,0; 0,3] | 85 | +24,3 | 0,99 [0,99; 1,00] |
| | 60° | +3,2 [2,8; 3,4] | 6 | +21,3 | 0,87 [0,84; 0,90] |
| | 30° deslocada | +1,2 [1,0; 1,4] | 30 | +23,3 | 0,95 [0,94; 0,96] |
| **Grade, Hemibrain** | 30° (principal) | +2,9 [2,5; 3,5] | 42 | +108,7 | 0,97 [0,97; 0,98] |
| | 15° | +4,6 [3,9; 5,5] | 23 | +107,1 | 0,96 [0,95; 0,97] |
| | 60° | +3,5 [3,1; 4,3] | 35 | +108,1 | 0,97 [0,96; 0,97] |
| | 30° deslocada | +5,7 [5,3; 6,3] | 7 | +106,0 | 0,95 [0,94; 0,95] |
| **Grade, Male CNS** | 30° (principal) | +9,3 [8,1; 10,4] | 2 | +116,3 | 0,93 [0,92; 0,94] |
| | 15° | +6,5 [6,0; 6,8] | 5 | +119,1 | 0,95 [0,94; 0,95] |
| | 60° | +8,9 [8,0; 9,9] | 5 | +116,7 | 0,93 [0,92; 0,94] |
| | 30° deslocada | +9,7 [8,9; 10,8] | 0 | +115,9 | 0,92 [0,91; 0,93] |

- **A fração explicada foi alta em todas as variantes:** 0,86 a 1,00 no voo frontal e 0,92 a 0,97 na grade.
- **No voo frontal, o resíduo não é robusto.** Ele não diminuiu de forma monótona com a largura. Deslocar as fronteiras de 30° em meia
  faixa levou o Hemibrain de +3,4 para −0,0 p.p., com metade das redes igualando ou superando D. Com faixas de 15°, os dois conjuntos
  ficaram equivalentes a D pela margem de 1 p.p. A estimativa principal de 2,3 a 3,4 p.p. depende, portanto, de onde caem as fronteiras.
- **Na grade multidirecional, o resíduo persistiu em todas as variantes,** de 2,9 a 9,7 p.p., com limites inferiores acima de 2,5 p.p.
  No Male CNS, no máximo 5 de 200 redes igualaram D em cada variante. No Hemibrain, de 7 a 42.

## Estratos e preservação do perfil angular

| | Família | Estratos | Unitários | Arestas permutáveis | Alteradas: esperado e observado | Sinapses deslocadas | Correlação do perfil a 10° | Amplitude H1 PFNd | Amplitude H2 PFNd | Amplitude H1 PFNv | CV do total por hΔB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Hemibrain** | D | – | – | – | – | – | 1 | 1 | 1 | 1 | 0,036 |
| | Angular 30° | 31 | 4 | 99,1% | 91,3% e 91,3% | 27% | 0,95 | 0,98 | 0,95 | 0,99 | 0,17 |
| | Referência | 4 | 0 | 100% | 97,8% e 97,8% | 40% | 0,85 | 0,27 | 0,75 | 0,96 | 0,19 |
| **Male CNS** | D | – | – | – | – | – | 1 | 1 | 1 | 1 | 0,029 |
| | Angular 30° | 33 | 3 | 99,4% | 91,6% e 91,5% | 30% | 0,95 | 0,99 | 0,96 | 0,99 | 0,22 |
| | Referência | 4 | 0 | 100% | 98,1% e 98,1% | 42% | 0,84 | 0,26 | 0,73 | 0,94 | 0,24 |

Medianas por rede. As amplitudes são o módulo do 1º (H1) ou 2º (H2) harmônico das contagens em função de $\Delta$, relativo a D, médio
entre os lados. A tabela completa, com as variantes de sensibilidade, está em [`tabelas.md`](../resultados/controle_fase/tabelas.md).

- **O perfil por faixa é preservado exatamente** por construção: o multiconjunto de contagens de cada estrato não muda. Dentro da faixa,
  a contagem muda de aresta, e o primeiro harmônico dos PFNd se manteve em 98% a 99%.
- **A referência não remove toda a organização angular.** As arestas de PFNv já se concentram perto do alvo de B, de modo que a topologia
  sozinha preserva 94% a 96% do primeiro harmônico dos PFNv. Para os PFNd, que contatam os hΔB em fases próximas do alvo e em fases
  opostas a ele, a referência derruba o primeiro harmônico para 26% a 27%. Q3 mede, assim, a organização das contagens além da que a
  topologia já carrega.
- **Estratos pequenos e empates:** 4 e 3 arestas ficaram em estratos unitários, menos de 1% das arestas e das sinapses. Somados aos
  empates de contagem, cerca de 9% das arestas mantiveram a contagem em cada rede angular. A fração observada coincidiu com a esperada.
  Com faixas de 15°, o Male CNS tem 9 estratos unitários, e 41 dos 60 estratos têm menos de 10 arestas, o que limita o quanto o
  arranjo interno pode variar.
- **Totais por hΔB:** D recebe quase o mesmo total dos PFN em todos os hΔB (CV de 0,036 e 0,029). As permutações angulares não preservam
  essa propriedade (0,17 e 0,22), e a referência também não (0,19 e 0,24). O resíduo de Q1 mistura, portanto, o arranjo dentro das faixas
  e a uniformidade desses totais. Em análise exploratória, posterior aos dados, a correlação de Spearman entre o erro e o CV dentro de
  cada família ficou entre −0,10 e +0,16. Essa correlação não separa os dois fatores.

## Contexto descritivo

No Linux de referência, as famílias do artigo tiveram medianas de 18,5 a 27,5 no voo frontal e de 116 a 144 na grade. A referência
deste controle, que só permuta o bloco PFN → hΔB dentro de tipo e lado, ficou na mesma faixa: 26,3 e 27,2 no voo frontal e 133 e 139
na grade. As plataformas diferem, e essa comparação não é teste. D se reproduziu aqui em 9 algarismos, e todos os contrastes deste
relatório usam D calculado nesta nuvem.

## Interpretação

1. **A relação entre contagem e diferença de fase reproduziu a maior parte do desempenho de D.** Com a mesma topologia, os mesmos tipos,
   o mesmo lado e o mesmo multiconjunto de contagens, preservar só a faixa angular de cada contagem manteve 86% a 97% da distância entre
   D e a referência. A explicação levantada na discussão do artigo, de que as contagens ajudam porque seguem a organização por fase, é
   compatível com esses dados nesta tarefa e com esta calibração.
2. **A organização angular não esgota a contribuição das contagens individuais na grade multidirecional.** O resíduo de 2,9 a 9,7 p.p.
   persistiu em todas as larguras e posições das faixas. No Male CNS, ele foi superior pela regra registrada. No Hemibrain, a posição
   não sustentou a superioridade na largura principal.
3. **No voo frontal, o tamanho do resíduo depende da discretização.** As variantes de 15° e 30° deslocada ficaram equivalentes a D no
   Hemibrain, e a de 15°, também no Male CNS. Não há base para afirmar que as contagens acrescentem informação ao voo frontal além da
   organização angular, nem para afirmar que não acrescentem.
4. **O que este controle não mostra.** A permutação mede quanto do desempenho se mantém quando só a organização angular é preservada.
   Ela não demonstra que a mosca use esse mecanismo, não identifica a causa do resíduo e não prova ausência de informação onde a
   diferença não foi significativa. O resíduo pode vir do arranjo das contagens dentro das faixas, dos totais por hΔB, dos totais por
   PFN ou de interações com a calibração.

## Limitações

- **Resolução angular.** As conclusões valem para as faixas testadas. O resíduo no voo frontal variou de forma não monótona com a
  largura e a posição das fronteiras. Uma estimativa contínua, por exemplo com permutação ponderada pela distância de fase, não foi feita.
- **Fases.** As fases dos PFN são as dos glomérulos, em passos de 45° por lado. As dos hΔB vêm das saídas no corpo em leque. $\Delta$ usa os
  deslocamentos de B (±45° e ±135°) e $\sigma_{\mathrm{lat}} = -1$. Outra convenção só translada a grade dentro de cada tipo e lado, e o
  efeito da translação é o que a variante deslocada mede.
- **Totais por neurônio.** A permutação preserva o multiconjunto por estrato, mas não os totais por hΔB nem por PFN. Os denominadores $N_i$
  são os de D, como em todas as famílias do artigo.
- **Calibração.** A fração de entrada tônica escolhida ficou no limite superior da grade (1,0) em todas as redes angulares do Hemibrain e em
  51% das do Male CNS. D escolheu 0,75. A grade de opções é a da análise principal e não foi ampliada. Parte do resíduo pode refletir esse
  limite da interface.
- **Multiplicidade.** Holm corrige só Q1 e Q2 em cada conjunto e métrica. A sensibilidade não tem correção e não decide.
- **Escopo.** Grade estacionária com sensores ideais, sem missões, ruído ou decodificador livre. Dois animais reconstruídos pelo mesmo
  método (FIB-SEM). O FlyWire não entrou.
- **Plataforma.** Contêiner Linux da nuvem, 4 CPUs, Python 3.13.18, numpy 2.5.3 e scipy 1.18.1, um fio por processo. A análise principal
  do artigo rodou em Ubuntu 24.04 com Python 3.12.3 e numpy 2.5.5. As famílias novas só são comparadas com D calculado aqui.

## Arquivos

| Arquivo | Conteúdo | sha256 |
|---|---|---|
| `redes.csv.gz` | Uma linha por rede e comparação (B e B_estrita): erros, ângulos, razões, interface escolhida, propriedades do perfil e duração | `cfa957d158cc2b844e48724fcbf303bbce86adc3584edd9352cc4bbb061bce2b` |
| `decisao.json` | Conferências, Q1 a Q4, sensibilidade, resumo dos estratos e metadados | `c3e7cbb217a64d82c5b1c2ee54290998f1649003f0758115a4fe675bb9ba3006` |
| `estratos.csv` | Um estrato por linha, em todas as famílias | `382f75d273d754bbabca8113021ba5454e62659d93fa573d27646c44842fff24` |
| `resumo_familias.csv` | Medianas e quartis por família | `7fee0cab0540eef8182ffb86630b8f5a5e906e1f45bbb435570a0f8041576486` |
| `execucao.json` | Configuração, impressão do código, plataforma e tempos | `3a6279a34148d6f826176782c716ef4fd0935d91f126b8df95c504afea5c4777` |
| `custo.json` | Piloto de custo | `4fb61ee7fda4c10c316f5eca2000fa38a72260808c9c262314a1d89ffac8a0ad` |
| `tabelas.md`, `fig_controle_fase.png` | Tabelas e figura geradas pelos scripts | – |

## Testes

`tests/test_controle_fase.py` tem 38 testes. Eles cobrem as invariantes (topologia, ordem, tipos, sinal, arestas fora do bloco e
multiconjunto por estrato e por tipo × lado), a convenção de $\Delta$ contra os pesos de B, as fronteiras semiabertas, o fechamento
em ±180° e o arredondamento, o determinismo por semente, a cobertura das tarefas e das sementes inéditas, a reprodução de D nos dois
conjuntos, o piloto sem erros gravados, a retomada dos lotes e a agregação Q1 a Q4 com dados sintéticos.

Suíte completa em `147ef94`, nesta nuvem (Python 3.13.18, numpy 2.5.3, scipy 1.18.1, um fio por processo): **594 aprovados, 3 pulados
e nenhuma falha**. Dezenove módulos da H1b e da réplica Duan não foram coletados porque o PyTorch não está instalado neste contêiner.

## Reproduzir

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python src/camada2/controle_fase.py estratos                # sem simular
python src/camada2/controle_fase.py executar --processos 4  # cerca de 30 min com 4 CPUs
python src/camada2/controle_fase.py analisar
python scripts/controle_fase_tabelas.py
python scripts/controle_fase_figuras.py
python -m pytest -q tests/test_controle_fase.py
```

A execução recusa rodar com a configuração ou o módulo alterados sem commit e confere os sha256 de todo o código e dos dados herdados.
