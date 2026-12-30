# Fiação medida contra fiações nulas: avaliação confirmatória (26/12/2026)

**Com a mesma calibração e leitura, a fiação medida superou todas as fiações nulas testadas, nos dois conectomas. Ela não superou os pesos ideais nas mesmas fases em ambos os conectomas e fica atrás da navegação convencional.**

[Protocolo congelado](interface_fiacao_prerregistro.md) · [configuração](../config/interface_fiacao.yaml) · [resultados exploratórios](interface_fiacao_resultados.md) ·
dados, tabelas e decisões em [`resultados/interface_fiacao/final/`](../resultados/interface_fiacao/final/)

**Modelos.** A = oito colunas ideais. B = pesos ideais nas fases medidas. D = fiação medida (PFNd, PFNv e hΔB). Convencional = navegação estimada com os mesmos sensores e filtro.
Erros em m/100 m. Dois valores separados por "e" são Hemibrain v1.2 e Male CNS v0.9. IC é sempre de 95%.

## Decisões

Cada decisão exige o mesmo resultado nos dois conectomas. Todas as previsões do protocolo se confirmaram.

| | Pergunta | Decisão | Efeito |
|---|---|---|---|
| F1 | D contra pesos embaralhados | **Superior** no regime e em missão | ganho de 22 e 24 em voo frontal |
| F2 | D contra religado por graus (= graus e E/I) | **Superior** no regime e em missão | 16 e 19 |
| F3 | D contra embaralhado em blocos | **Superior** no regime e em missão | 25 e 23 |
| F4 | D contra religado em blocos | **Superior** no regime e em missão | 17 e 18 |
| F5 | D contra pesos uniformes, global e em blocos | **Superior** em missão | 8,7 a 18,1 |
| L1 | Leitura calibrada contra ganho único, em D | **Superior** | 7,9 a 9,9 |
| L2 | hΔB contribuem além dos PFN, em D | **Superior** | 86 a 88 |
| G1 | A contra a convencional | **Não inferior** em erro, entrada e permanência | −0,005 e −0,006 em C1 e C4 |
| G2 | B contra A | Erro inconclusivo; **inferior** em permanência | +0,7 a +2,2 no erro |
| G3 | D contra B | **Não inferior** em erro e entrada; permanência **inconclusiva** | sentidos opostos nos dois conectomas |
| G4 | A leitura calibrada recupera D? | **Sim** | erro cai 6,6 a 10,0 |
| G5 | Quanto da distância de D à convencional era da interface? | **Maior parte** | 87% a 95% |

G2 em entrada: inferior em C1 e inconclusiva em C4. "Não inferior" quer dizer que não houve perda além da margem, e não que os modelos são iguais.

## Execução

| Estágio | Início e fim | Duração | Conteúdo | Decisão registrada em |
|---|---|---:|---|---|
| Congelamento | 25/12 | – | código, configurações e dados com sha256 | `466bded` |
| 1. Regime | 25/12 19h05 a 23h27 | 4,4 h | 1.600 fiações nulas, 4 uniformes e D, todas recalibradas | `c8cda66` |
| 2. Missões | 25/12 23h28 a 26/12 02h31 | 3,1 h | 30.600 voos em 17 células | `b75a11a` |
| 3. Fiações em missão | 26/12 02h32 a 06h57 | 4,4 h | 164 fiações, 32.800 voos | `8bf482d` |

- Cada estágio rodou uma única vez, sem interrupção, e a decisão foi enviada ao GitHub antes do estágio seguinte.
- Todas as conferências obrigatórias passaram: células completas, erros finitos, sinais idênticos entre modelos, D igual à interface congelada e fiações distintas e inéditas.
- Nenhum parâmetro, margem, critério ou seleção mudou depois do congelamento. Código, configurações e dados são idênticos aos de `466bded`.
- Os scripts de tabelas e figuras foram escritos antes de haver resultado.

## Estágio 1: D contra 200 fiações por família

![Erro no regime](../resultados/interface_fiacao/final/fig_regime.png)

Cada fiação nula foi recalibrada com o mesmo procedimento de D.

| Fiação | Voo frontal, mediana | Ganho de D [IC] | Todas as direções, mediana | Ganho de D [IC] |
|---|---:|---:|---:|---:|
| **D, medida** | **2,3 e 2,7** | – | **21,1 e 13,6** | – |
| Pesos embaralhados | 24,3 e 26,3 | 22,0 [18,4; 29,5] e 23,6 [19,5; 26,2] | 139 e 137 | 118 [108; 124] e 123 [115; 130] |
| Religado por graus (= E/I) | 18,5 e 21,7 | 16,2 [14,0; 17,8] e 19,0 [16,0; 21,1] | 118 e 119 | 97 [90; 105] e 106 [100; 110] |
| Embaralhado em blocos | 27,5 e 26,2 | 25,2 [20,6; 32,6] e 23,4 [21,2; 28,7] | 122 e 141 | 101 [96; 107] e 128 [120; 136] |
| Religado em blocos | 19,4 e 21,2 | 17,1 [14,9; 20,8] e 18,5 [14,5; 22,3] | 116 e 119 | 95 [89; 98] e 106 [98; 109] |

- **Posição:** nenhuma das 1.600 fiações igualou D, em nenhuma das duas métricas. O p de Holm é 0,020 em todas as 16 comparações. Em cada família, a fração de nulos tão bons
  quanto D é de no máximo 1,8% (IC).
- **O nulo mais próximo** errou 2,7 em voo frontal, contra 2,3 de D (Hemibrain, religado por graus). Foi o único a menos de 1 m/100 m de D.
- **Falhas:** todas calibraram. Em 114 o ponto escolhido ficou abaixo da folga exigida, 32 saturaram e 9 tiveram dois regimes de atividade. Nada foi descartado. A exigência
  estrita de folga não muda nenhum resultado.

**Cuidado com a métrica de todas as direções.** Cerca de 73% e 78% dos nulos erram mais de 100, ou seja, mais do que quem lê velocidade zero. A calibração prioriza o voo frontal, e nos
nulos a leitura extrapola mal para as outras direções. O tamanho do ganho nessa métrica depende dessa leitura. Com o melhor decodificador linear, ele cai para 27 a 55.

### Outras direções de voo

![Erro por direção](../resultados/interface_fiacao/final/fig_direcoes.png)

| Direção | D | Medianas dos nulos | Nulos ≤ D, de 800 por conectoma |
|---|---:|---:|---:|
| Frente | 2,8 e 3,6 | 20 a 39 | 0 e 0 |
| Oblíqua à frente | 14,6 e 11,2 | 87 a 116 | 0 e 0 |
| Lateral | 26,4 e 15,3 | 133 a 156 | 0 e 0 |
| Oblíqua para trás | 27,9 e 16,3 | 126 a 187 | 0 e 0 |
| Para trás | 27,5 e 18,7 | 115 a 176 | 1 e 1 |

A vantagem sobre os nulos vale em todas as direções. O desempenho absoluto de D, não: fora do voo frontal ele erra 11 a 28.

### Quanto depende do decodificador (relato, sem decisão)

Nulos que igualam ou superam D, de 800 por conectoma:

| Decodificador | Ruído nas taxas | Voo frontal | Todas as direções |
|---|---:|---:|---:|
| Leitura calibrada, fase anatômica (principal) | 0, 1% e 5% | 0 e 0 | 0 e 0 |
| A mesma, com a fase medida de cada hΔB | sem ruído | **157 e 374** | 0 e 0 |
| | 1% | 18 e 165 | 0 e 0 |
| | 5% | 17 e 27 | 0 e 0 |
| Melhor linear por neurônio | sem ruído | 38 e 150 | 0 e 16 |
| | **1% (sensibilidade do protocolo)** | **0 e 0** | **0 e 0** |
| | 5% | 38 e 26 | 0 e 0 |

- **Em voo frontal, a vantagem é do conjunto fiação e leitura.** A leitura principal supõe a fase anatômica de cada hΔB, que está certa em D e errada nos nulos. Com a fase
  medida, no Male CNS as religações ficam em geral melhores que D.
- **Em todas as direções, a vantagem é quase toda da fiação.** Ela resiste aos três decodificadores e aos três níveis de ruído, com 16 exceções no Male CNS.
- **Na sensibilidade prevista** (melhor linear, ruído de 1%), D supera todos, mas o ganho em voo frontal cai de 16 a 25 para 3,7 a 9,0.

## Estágio 2: missões de 2 km

![Comparações pareadas](../resultados/interface_fiacao/final/fig_comparacoes.png)

Voo reto a 12 m/s, folga de energia 1,3, 800 voos por condição. C1 tem ruído e C4 tem falhas de sensores. A, B e D usam a leitura calibrada, salvo indicação.

| Modelo | Erro em C1 | Permanência em C1 | Erro em C4 | Entrada em C4 | Permanência em C4 |
|---|---:|---:|---:|---:|---:|
| Convencional | 2,6 | 91% | 3,6 | 80% | 75% |
| A, ideal | 2,6 | 91% | 3,6 | 80% | 75% |
| B, pesos ideais nas fases medidas | 4,8 e 3,6 | 49% e 76% | 5,4 e 4,3 | 65% e 74% | 44% e 62% |
| **D, fiação medida** | **3,4 e 3,7** | **75% e 70%** | **4,2 e 4,5** | **74% e 73%** | **63% e 58%** |
| D com ganho único | 11,9 e 13,6 | 9% e 11% | 12,1 e 13,7 | 27% e 23% | 8% e 10% |
| D com a interface antiga | 13,5 e 11,0 | 2% e 1% | 13,7 e 11,1 | 24% e 34% | 2% e 1% |
| D lido só pelos PFN | 91 e 92 | 0% | 90 e 92 | 40% e 42% | 0% |

- **A e a convencional são o mesmo desempenho.** A diferença média é de 0,006 m/100 m, e a classificação de permanência muda em 3 ou 4 voos de 800. Nenhum dos dois usa o conectoma. Por isso, os
  valores iguais nos dois conectomas são os mesmos voos, **não uma replicação**.
- **D contra B depende do animal.** No Hemibrain, D erra menos (−1,4 [−1,5; −1,3] em C1) e permanece mais (+26 pontos). No Male CNS, D erra um pouco mais (+0,2 [0,1; 0,3]) e permanece menos
  (−5 pontos [−9; −2]).
- **D contra a convencional (relato):** D erra mais, +0,8 e +1,1 em C1 e +0,5 e +0,9 em C4, e permanece menos, −17 e −21 pontos em C1 e −12 e −17 em C4. Todos os IC excluem zero.
- **C0, sensores ideais (200 voos, relato):** D erra 2,2 e 2,7, com permanência de 95% e 93%.
- **Permanência com reserva de 10%:** nenhuma das 12.548 permanências manteve a reserva com folga de 1,3, nem as da convencional. É limite da energia.

## Estágio 3: a vantagem chega à missão

![Fiações nulas em missão](../resultados/interface_fiacao/final/fig_missoes_nulos.png)

As 20 primeiras fiações de cada família, pela ordem das sementes, e as duas uniformes. São os 100 primeiros voos do estágio 2. O IC reamostra fiações e voos.

| C4 | Erro médio | Ganho de D no erro [IC] | Permanência | Ganho de D na permanência, em pontos [IC] |
|---|---:|---:|---:|---:|
| **D** | **4,2 e 4,5** | – | **63% e 58%** | – |
| Pesos embaralhados | 29,6 e 25,7 | 25,3 [17,2; 33,8] e 21,2 [14,6; 28,8] | 1% e 1% | 62 [52; 71] e 57 [47; 66] |
| Religado por graus | 24,4 e 21,8 | 20,1 [14,9; 26,1] e 17,3 [12,2; 23,4] | 0% e 0% | 63 [53; 72] e 58 [48; 67] |
| Embaralhado em blocos | 38,6 e 27,2 | 34,3 [24,6; 44,3] e 22,7 [14,8; 31,6] | 2% e 4% | 61 [51; 71] e 54 [44; 64] |
| Religado em blocos | 29,8 e 27,4 | 25,5 [17,8; 33,9] e 22,9 [15,9; 30,2] | 1% e 0% | 62 [53; 71] e 58 [48; 68] |
| Uniforme global | 21,4 e 22,2 | 17,1 [15,0; 19,2] e 17,7 [16,0; 19,4] | 0% e 0% | 63 [52; 72] e 58 [47; 67] |
| Uniforme em blocos | 12,9 e 19,9 | 8,7 [7,6; 9,8] e 15,4 [13,8; 17,0] | 6% e 1% | 57 [46; 66] e 57 [46; 66] |

- **C1 dá as mesmas decisões,** com ganhos de 8,9 a 35,2 no erro e de 64 a 86 pontos na permanência.
- **Nenhuma das 164 fiações igualou D,** em nenhuma condição. O melhor nulo errou 4,6 em C1 e 5,6 em C4 (Hemibrain), e a melhor permanência de um nulo foi 29% (Male CNS).
- **Entrada em R (relato):** 21% a 57% nas nulas em C4, contra 73% e 68% de D. Essa métrica não mede navegação, porque quem lê velocidade zero também atravessa R.

## Interpretação para a tese

### 1. Quanto da vantagem vem da topologia

**A topologia sozinha explica pouco.** Sorteá-la custa 16 a 19 m/100 m em voo frontal. Mas mantê-la e apagar os pesos leva quase ao mesmo erro que sorteá-la:

| Voo frontal | D | Topologia sorteada | Topologia medida, pesos uniformes | Parte da vantagem que fica sem os pesos |
|---|---:|---:|---:|---:|
| Referência global (graus) | 2,3 e 2,7 | 18,5 e 21,7 | 20,3 e 21,1 | −11% e 3% |
| Referência em blocos | 2,3 e 2,7 | 19,4 e 21,2 | 11,9 e 18,6 | 44% e 14% |

Em todas as direções, a parte que fica é zero ou negativa. **O que importa é qual conexão tem qual peso.** O religado também desloca os pesos junto com as conexões, então topologia e pesos não se separam
como parcelas que somam. Esta conta é descritiva, sem decisão.

A anatomia sugere o motivo. Em D, o alinhamento de fase de PFNd para hΔB é 3 a 6 vezes o das nulas típicas, e o total de entrada quase não varia entre os hΔB (coeficiente de variação de 0,04 e 0,03, contra 0,18 a
0,28 nas sorteadas). É uma associação, não um teste causal.

### 2. Quanto vem dos pesos medidos

**Quase toda.** Com a mesma topologia, trocar os pesos medidos por uniformes aumenta o erro em missão de 8,7 a 18,1 e derruba a permanência de 63% e 58% para 0% a 6% em C4. O desempenho que
se mantém com pesos uniformes é parcial só no Hemibrain em blocos (12 m/100 m em voo frontal, contra 19 da topologia sorteada).

Há uma dependência da leitura: com o melhor decodificador linear e sem ruído, o uniforme global do Male CNS lê o voo frontal melhor que D (0,6 contra 0,8). Com 1% de ruído, D volta a vencer (4,8 contra 19,0).

### 3. Quanto vem do decodificador e da calibração

**A calibração é necessária, mas não basta.** Ela reduz o erro de D em 7 a 10 e responde por 87% a 95% da distância que o separava da convencional. As fiações nulas recebem a mesma calibração e continuam
em 18 a 28 em voo frontal.

**Em voo frontal, parte da vantagem vem de a leitura supor a anatomia certa.** Em todas as direções, quase nada dela depende disso. A formulação correta é: a fiação medida permite uma leitura simples e
fixa, de 12 parâmetros. Outras fiações podem ler o rumo em voo frontal com fases medidas, mas não a velocidade em qualquer direção.

### 4. A vantagem se mantém fora do voo frontal e com falhas?

- **Outras direções:** sim, contra as fiações nulas e no regime. Isso não foi testado em missão, e o erro absoluto de D ali é alto.
- **Falhas de sensores (C4):** sim. O ganho no erro muda menos de 1 m/100 m entre C1 e C4. A diferença de permanência encolhe porque as falhas prejudicam D, enquanto os nulos já estão perto de zero.

### 5. Efeito em H1a e H1c

**H1a: evidência confirmatória nova, a favor, em dois animais e nesta tarefa.** Os limites:

- O protocolo original (T2) mede a direção de deslocamento, com 10 nulos por família e outra interface. **Seus resultados não mudam,** inclusive o negativo no FlyWire, que não entrou aqui.
- As duas religações da H1a são a mesma fiação neste subcircuito, todo colinérgico. São uma evidência, não duas.
- A generalização para a espécie continua em aberto. Hemibrain e Male CNS usam o mesmo método de microscopia (FIB-SEM).

**H1c: primeira sustentação prospectiva, restrita a esta soma vetorial.** Pesos medidos superaram uniformes na mesma topologia, nas duas formas de uniformizar e nos dois animais. Cada forma produz uma única fiação, então
o IC vale para ela. A H1c não tinha protocolo próprio, e bússola e outros circuitos não foram testados.

### 6. O que é defensável

| Situação | Afirmação |
|---|---|
| **Defensável** | Na soma vetorial de PFN para hΔB, a fiação medida supera fiações com os mesmos ingredientes em outra disposição, com calibração igual, no regime e em missão, nos dois conectomas. |
| **Defensável** | Os pesos medidos importam: a mesma topologia com pesos uniformes não sustenta a missão. |
| **Defensável** | A arquitetura ideal acompanha a navegação convencional com os mesmos sensores e filtro. |
| **Exploratório** | O mecanismo (alinhamento de fase e entrada uniforme), a divisão entre topologia e pesos e o papel de cada decodificador. |
| **Não se sustenta** | Que a topologia baste sem os pesos. Que a vantagem em voo frontal independa da leitura. Que os PFN bastem sem os hΔB. |
| **Não se sustenta** | Que a fiação medida supere pesos ideais nas mesmas fases em ambos os animais. A vantagem de D sobre B no PR #76 dependia da interface antiga e não se repete no Male CNS. |
| **Inconclusivo** | D contra B em permanência. B contra A no erro. H1a para a espécie. |
| **Não mostrado** | Qualquer vantagem de desempenho sobre a navegação convencional. D fica atrás dela. |

**As duas camadas da tese continuam separadas.** Superar circuitos nulos mostra que a evolução organizou esta fiação de forma útil para a tarefa. Não mostra que ela seja melhor que um projeto de engenharia, e aqui ela não é.

### 7. Recomendações para a H3

1. **Métricas:** decidir com o erro do vetor e a permanência por 60 s. Relatar a entrada em R só como risco operacional.
2. **Energia:** folga de 1,3 não serve para exigir reserva de 10% depois da permanência. Com 1,4, 99% das permanências a mantêm, mas só 4% se pairar custar 20% a mais. Com 1,5, todas, mesmo nesse
   caso. Recomendo 1,5 ou uma reserva própria para pairar, com consumo medido no M30.
3. **Comparador:** a convencional deve ter os mesmos sensores e o mesmo filtro robusto. Definir a margem antes: D permanece 12 a 21 pontos menos.
4. **O que esperar da arquitetura ideal:** igualdade, não vantagem. A e a convencional falham quase nos mesmos voos. A dissimilaridade da reserva precisa vir de sensores e hardware independentes, não do algoritmo.
5. **Manter D e B e incluir A.** Assim a H3 separa arquitetura, fases e pesos. O rascunho só prevê D e B.
6. **Trajetórias:** incluir vento, curvas e voo lateral. É onde D erra 11 a 28 e onde o voo reto não informa.
7. **Fiações nulas:** não precisam entrar na H3. Se entrarem, fixar as sementes antes.

A H3 não foi executada.

## Limitações

- **Tarefa:** voo reto, 12 m/s, sem vento, PX4 ou aeronave. As taxas de falha são supostas, e a direção vem de engenharia, não da bússola neural.
- **D não é novo.** O erro de D no regime já era conhecido da fase exploratória. Novos são as 1.600 fiações e os 800 voos. As previsões já eram informadas por dados anteriores.
- **Escolhas nossas:** três tipos de neurônio, interface tônica, leitura de 12 parâmetros calibrada com a verdade em sensores ideais. Só testei decodificadores lineares.
- **Religado em blocos** mantém 70 a 76% das conexões originais, contra 32 a 34% do religado por graus. F4 testa só essa parte da topologia.
- **Multiplicidade:** Holm corrige as quatro famílias em cada métrica e conectoma, não entre métricas. O estágio 3 não tem correção. O p mínimo possível com 200 fiações é 0,005.
- **Dois animais** não estimam a variação entre indivíduos.
- **Suspensão do Linux:** bloqueá-la explicitamente exigia senha de administrador. A suspensão automática já estava desligada, e a máquina não suspendeu nenhuma vez durante a avaliação.

## Integridade e testes

| Arquivo | sha256 |
|---|---|
| `interface_fiacao.yaml` | `6e1010f37a72160d59ed3f2ca33ba20c9458abe3bfe9045d33c6b59ac143aa9d` |
| `decisao_estagio1_regime.json` | `88ca9c7105094d8eedaa7697390025c440bfebca3c5a80c25b6740b7eb0ad379` |
| `decisao_estagio2_missoes.json` | `89be896c81ddb47308e70b81ca3834c24b15296b8531a098c8e443af84a8d025` |
| `decisao_estagio3_fiacoes.json` | `4f21f562521fd122b27c5d2b5c2fec9e63f1e4e87b5949fffa4e8d6c52967b49` |
| `regime.csv.gz` | `ccd080f56bc7533cb51a8b6313511161a4fa8093109a4d4d5c99dd9190409514` |
| `decodificador.csv.gz` | `514d8870d0208882b87176db2385fab32c970becbdbf475a82bdb441ece6ab3c` |
| `interfaces.json.gz` | `37bde9174c8b2f241d800a54941957dbbba3972505be03716350a1266d92ef07` |
| `missoes.csv.gz` | `0a353b03f0d2399859b04506a545340f9a7759a4e71ad50941eeef2becb1c1e6` |
| `fiacoes.csv.gz` | `bde3ab2bb0aa298249d2940fa389f3bbf63a8073b72a3b8bc690d75d6701aff9` |

- Os sha256 das 41 entradas e dos módulos congelados estão em `etapa5.congelado`, no YAML. Cada decisão guarda configuração, commit, plataforma e sha256 das saídas. Reconferi os das saídas ao final.
- **Plataforma:** Ubuntu 24.04, i5-4440, 4 núcleos, 8 GB, Python 3.12.3, numpy 2.5.5, scipy 1.18.1, um fio por processo.
- **Suíte completa depois da avaliação, em `8bf482d`:** 581 aprovados, 1 pulado, 3 falhas e 11 erros. O resultado é igual ao de antes do congelamento.
  - As 3 falhas são da H1b (`memoria` e `propagacao`, em dois casos) e já existiam neste Linux.
  - Os 11 erros são de `test_bussola_compensacao`, do PR #85. O teste compila C com `-lblas`, e a compilação falha nesta máquina. Não afetam esta avaliação.

## Reproduzir

A avaliação recusa repetir um estágio já decidido. Para reproduzir, use uma cópia do repositório em `466bded`, sem `resultados/interface_fiacao/final/`:

```bash
export OMP_NUM_THREADS=1
for e in regime missoes fiacoes; do python src/camada2/interface_execucao.py final --estagio $e --processos 4; done
```

As tabelas e figuras saem dos dados publicados, em menos de um minuto:

```bash
python scripts/interface_fiacao_final_tabelas.py
python scripts/interface_fiacao_final_figuras.py
```
