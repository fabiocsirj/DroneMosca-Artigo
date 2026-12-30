# Fiação medida contra fiações nulas: pré-registro CONGELADO (25/12/2026)

**Executado em 25 e 26/12/2026, uma vez cada estágio: [resultados](interface_fiacao_final.md).** O texto abaixo é o do congelamento.

**Aprovado por Fabio e congelado antes de usar qualquer semente final** (voos 15501–16300, fiações 17101–17300). Valores em
[`config/interface_fiacao.yaml`](../config/interface_fiacao.yaml), bloco `etapa5`. [Resultados exploratórios](interface_fiacao_resultados.md).

Este protocolo inclui e amplia o do [PR #84](interface_soma_prerregistro.md), que continua como está.

## O que já é conhecido

- Os resultados dos PRs #76, #83 e #84 e os exploratórios deste trabalho. As previsões abaixo já são informadas por eles.
- As regras sobre fiações foram commitadas (`2c9eb3f`) antes de calcular o erro de qualquer nulo. **Três mudanças vieram depois:** a segunda métrica do estágio 1, a entrada em R como
  relato nas perguntas novas e 100 voos, em vez de 200, no estágio 3.
- D não muda entre a exploração e a avaliação final, e no regime seu erro é determinístico. O que é novo são as fiações nulas e os voos.

## Desenho

- **Conectomas:** Hemibrain v1.2 e Male CNS v0.9. Cada decisão exige o mesmo resultado nos dois.
- **Leitura principal:** 12 parâmetros, aceita como engenharia. A, B e D usam a calibração congelada do PR #84. Cada nulo é recalibrado com as mesmas 80
  sementes, grade, custo e desempate.
- **Voo:** reto, 2 km, 12 m/s, filtro robusto do PR #83, missão contínua, registro comum de sensores, folga de energia 1,3.
- **Unidade de replicação:** a fiação nas perguntas sobre famílias de nulos e o voo nas demais. Voos não contam como fiações.

## Estágios

| Estágio | O que roda | Decide |
|---|---|---|
| 1. Regime | 200 fiações por família × 4 famílias × 2 conectomas, todas recalibradas | D contra cada família |
| 2. Missões | A, B, D e convencional: C1 e C4 com 800 voos, C0 com 200 | G1–G5 e as leituras de D |
| 3. Fiações em missão | as 20 primeiras fiações, pela ordem das sementes, das famílias em que D foi superior em voo frontal, e as uniformes; 100 voos em C1 e C4 | se a vantagem chega à missão |

Cada estágio grava sua decisão antes do seguinte e não pode ser repetido. Nenhuma fiação é escolhida pelo resultado. Uma fiação que não calibra recebe erro 100 e permanência zero.

## Perguntas

**G1 a G5 sem mudanças** (margens de 1 m/100 m no erro e 5 pontos na entrada e na permanência; interface acima de 50% em G5).

| | Pergunta | Onde |
|---|---|---|
| F1 | D erra menos que os pesos embaralhados? | estágios 1 e 3 |
| F2 | D erra menos que a religação por graus? Responde também pela religação por graus e E/I, que é a mesma fiação | estágios 1 e 3 |
| F3 | D erra menos que os embaralhados em blocos? | estágios 1 e 3 |
| F4 | D erra menos que os religados em blocos? | estágios 1 e 3 |
| F5 | D erra menos que os pesos uniformes, global e em blocos? | estágio 3 |
| L1 | Em D, a leitura calibrada erra menos que um ganho único? | estágio 2 |
| L2 | Em D, os hΔB contribuem além da leitura só dos PFN? | estágio 2 |

**No estágio 1, cada família tem duas decisões:** erro em voo frontal, que é a tarefa da missão, e erro em todas as direções até 12 m/s, que mede a representação da velocidade.

## Regras de decisão

O ganho é sempre "comparador menos D", positivo quando D é melhor. A classe sai do IC de 95% contra a margem (1 m/100 m ou 5 pontos):

| Classe | Condição |
|---|---|
| Superior | IC todo acima da margem |
| Equivalente | IC todo entre −margem e +margem |
| Não inferior | IC todo acima de −margem, sem ser superior nem equivalente |
| Inferior | IC todo abaixo de −margem |
| Inconclusiva | qualquer outro caso |

- **Ausência de evidência não é igualdade.** "Inconclusiva" não apoia nenhum dos lados. Só "equivalente" afirma igualdade prática.
- **Estágio 1, superior:** exige também posição. p = (1 + nulos com erro ≤ D) / (n + 1), corrigido por Holm entre as quatro famílias em cada conectoma e métrica, ≤ 0,05.
  O IC é da mediana dos nulos menos D, reamostrando fiações.
- **Estágio 3:** o IC reamostra fiações e voos separadamente, porque os voos são os mesmos para todas. Decidem o erro do vetor e a permanência. Os uniformes são uma
  fiação cada; o IC é pareado por voo e vale só para ela.
- **Dois conectomas:** superior ou inferior só se for nos dois. Uma mistura de superior, equivalente e não inferior vira não inferior. O resto é inconclusivo.
- **Entrada em R nas perguntas F e L:** só relato, porque um estimador que lê velocidade zero entra em R em 85% ou mais dos voos.
- **Relato, sem decisão:** melhor decodificador linear com ruído de 1%, comparação com a interface de D fixa, exigência estrita de folga, falhas, permanência com reserva de 10%.

**Previsões:** superior em F1 a F5, L1 e L2. G1 a G5 como no PR #84.

**O que refutaria a leitura atual:** D não superior em F2 ou F4 indicaria que graus e totais bastam. D superior só em voo frontal indicaria um efeito do par fiação e decodificador, não da
representação.

## Por que 200 fiações

| Fiações por família | Menor p | Poder se 2% dos nulos igualam D, sem correção | No pior caso de Holm, nulos tolerados |
|---:|---:|---:|---:|
| 10 | 0,091 | 0 | nenhum resultado possível |
| 20 | 0,048 | 0,67 | nenhum resultado possível |
| 50 | 0,020 | 0,74 | nenhum resultado possível |
| 100 | 0,010 | 0,95 | 0 |
| **200** | **0,005** | **0,99** | **1** |

Na exploração, a pior família teve 1 em 50 no voo frontal. Com 200, uma família isolada com 2% ainda passa, porque Holm só aplica o corte mais duro à família de menor p.

**No estágio 3, 20 fiações bastam:** o desvio-padrão entre fiações foi de 7 a 24 m/100 m, o que dá um erro-padrão de até 5, contra ganhos de 13 a 37.

## Revisão antes do congelamento (25/12/2026)

Feita só com dados sintéticos, de controle e de desenvolvimento, depois da aprovação de Fabio. **Perguntas, métricas, margens, tamanhos, sementes e regras de decisão não mudaram.**

### O que foi conferido

| Item | Resultado |
|---|---|
| Pareamento dos sensores | Um registro por voo e condição, igual para todos os modelos. A assinatura dos sinais filtrados agora é conferida entre todas as células e entre os estágios 2 e 3. |
| Calibração × avaliação | Sementes 15001–15080 calibram, uma grade regular avalia o estágio 1 e 15501–16300 avaliam os voos. Não há sobreposição. |
| D nos estágios 1 e 2 | D recalibrado no estágio 1 é a interface congelada do PR #84, com diferença de 1e-13. Virou conferência obrigatória. |
| Holm e valor-p | Corretos. Em simulação com D sorteado da própria família, os falsos positivos ficam perto de 5%. |
| Sentido das diferenças | Ganho positivo = D melhor, no erro e na permanência. Conferido com dados sintéticos. |
| Reamostragem cruzada | Fiações e voos são sorteados separadamente, com os mesmos voos para D e nulos. |
| Fiações sem calibração | Erro 100 e permanência zero. Contam como piores que D e nunca são descartadas. |
| Graus = graus e E/I | A identidade agora é conferida em cada semente final. A família entra uma vez só em Holm. |
| Sementes finais | Ausentes de todas as 50 colunas de semente dos resultados publicados. |

### Correções de implementação

1. **Nomes dos estágios.** O YAML chamava de `estagio2` o estágio 3 do protocolo. Agora `estagio1`, `estagio2` e `estagio3` são os do texto.
2. **Ordem dos estágios.** O estágio 3 podia começar sem a decisão do 2. Agora cada estágio exige as decisões anteriores e recusa repetição.
3. **Testes.** Depois do congelamento, a suíte teria disparado a avaliação final. Os testes de bloqueio agora forçam o status de rascunho.
4. **Sensibilidade do decodificador.** Rodava num só processo e não estava no custo. Agora roda em paralelo, com retomada, e guarda os três decodificadores e os três níveis de ruído.
5. **Permanência e entrada dos uniformes.** Usavam bootstrap, que dá um IC de largura zero quando nenhum voo discorda. Passam a usar Bonett–Price, como G1 a G3.
6. **Conferências.** Só o estágio 2 tinha. Agora os três têm, e uma reprovação impede a decisão.
7. **Integridade.** Os sha256 do código e das entradas ficam no YAML, e a execução recusa arquivo alterado ou não commitado. Lotes de outra versão não são misturados.
8. **Retomada.** Cada lote é gravado quando termina, não na ordem da fila.

### Ressalvas registradas antes de rodar

- **O religado em blocos muda menos do que o nome sugere.** Como os blocos são densos, ele mantém 70 a 76% das conexões originais, contra 32 a 34% do religado por graus. F4 testa essa parte da topologia, não uma fiação sem relação com a medida.
- **As duas métricas do estágio 1 são duas perguntas.** Holm corrige as quatro famílias dentro de cada métrica, não entre métricas. O estágio 3 não tem correção por multiplicidade.
- **Uma fiação sem calibração recebe 100,** menos que o erro típico dos nulos em todas as direções (109 a 146 na exploração). Isso reduz a diferença a favor de D, nunca aumenta.

## Custo no Linux (i5-4440, 4 processos)

| Estágio | Tempo |
|---|---:|
| 1. Regime e decodificadores | 3,1 a 8,0 h |
| 2. Missões | 4,0 h |
| 3. Fiações em missão, se todas as famílias passarem | 4,2 h |
| **Total** | **11,3 a 16,2 h** |

**Memória:** 196 MB por processo, menos de 1 GB no total. Lotes de 50 voos: lotes de 200 levaram mais que o dobro do tempo por voo.

O tempo do estágio 1 é uma faixa porque algumas fiações demoram muito mais: 22 s em média na medição curta de 8 fiações e 66 s na exploração, com mais leituras e a máquina disputada.

## O que Fabio aprovou

1. As duas métricas do estágio 1, com conclusões separadas.
2. Quatro famílias de 200 fiações por conectoma, todas recalibradas.
3. A leitura de 12 parâmetros como engenharia declarada.
4. As margens: 1 m/100 m, 5 pontos na entrada e na permanência, mais de 50% em G5.
5. A entrada em R só como relato em F e L, com G1 a G5 como no protocolo anterior.
6. A missão contínua de 2 km a 12 m/s, com filtro robusto comum, registro único de sensores e folga de 1,3.
7. A permanência com reserva de 10% como relato adicional.
8. A sensibilidade com o melhor decodificador linear sob ruído de 1%, separada das decisões.
9. O congelamento e a execução dos três estágios, uma vez cada, com quatro processos e lotes de 50 voos.
