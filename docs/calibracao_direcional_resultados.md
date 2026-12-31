# Calibração e viés do cruzeiro frontal: resultados (experimento 2.2 do artigo 1, 31/12/2026)

**A vantagem da fiação medida (D) persiste com os três objetivos de calibração. Na grade multidirecional, porém, o ganho cai de 95 a 128 p.p. para 34 a 77
com pesos equilibrados e 32 a 78 com erro relativo. Restam 30% a 73% do ganho original, conforme a família de controles.** Em cruzeiro frontal, o ganho sobe de
16 a 25 p.p. para 55 a 74, porque os controles pioram mais do que D. D também piora ali, de 2,3 e 2,7 para 8,4 a 16,7.

Com os objetivos novos, a vantagem já não aparece em toda direção de voo: para trás, no Hemibrain, parte dos controles erra menos que D.

[Protocolo registrado antes](calibracao_direcional_protocolo.md) · [configuração](../config/calibracao_direcional.yaml) · dados em
[`resultados/calibracao_direcional/`](../resultados/calibracao_direcional/) · [avaliação original](interface_fiacao_final.md), que não foi alterada

**Leitura das tabelas.** Erros em m/100 m, iguais a % do deslocamento. Dois valores separados por "e" são Hemibrain v1.2 e Male CNS v0.9. Ganho = mediana de 200 controles
menos o erro de D. IC é de 95%. k = controles com erro até o de D. O p de Holm corrige as quatro famílias, por animal, métrica e objetivo.

## Decisões

| Objetivo | Multidirecional (principal) | Mudança do ganho | Cruzeiro frontal (secundária) | Mudança do ganho |
|---|---|---|---|---|
| `missao`, original | **persiste** | – | **persiste** | – |
| `equilibrado`, 12 direções e repouso com o mesmo peso | **persiste** | **diminui** | **persiste** | **aumenta** |
| `relativo`, média das normas relativas | **persiste** | **diminui** | **persiste** | **aumenta** |

"Persiste" exige D superior às quatro famílias nos dois animais. As mudanças têm a mesma classe nas quatro famílias e nos dois animais.

![Erros por objetivo](../resultados/calibracao_direcional/fig_objetivos.png)

## Grade multidirecional

| Objetivo | Controles | Erro de D | Mediana dos controles | Ganho de D, p.p. [IC95%] | k de 200 | p de Holm |
|---|---|---:|---:|---:|---:|---:|
| missão (original) | pesos embaralhados | 21,1 e 13,6 | 139,3 e 136,9 | 118,2 [108,5; 124,4] e 123,4 [114,6; 130,0] | 0 e 0 | 0,020 e 0,020 |
| missão (original) | religado por graus (= E/I) | 21,1 e 13,6 | 118,3 e 119,4 | 97,2 [89,8; 105,3] e 105,9 [100,0; 110,0] | 0 e 0 | 0,020 e 0,020 |
| missão (original) | embaralhado em blocos | 21,1 e 13,6 | 122,2 e 141,3 | 101,1 [95,9; 107,0] e 127,7 [119,7; 136,4] | 0 e 0 | 0,020 e 0,020 |
| missão (original) | religado em blocos | 21,1 e 13,6 | 115,8 e 119,1 | 94,7 [89,0; 98,2] e 105,6 [97,8; 109,5] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | pesos embaralhados | 16,5 e 10,3 | 59,2 e 56,3 | 42,7 [40,4; 44,7] e 46,0 [43,6; 49,1] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | religado por graus (= E/I) | 16,5 e 10,3 | 87,6 e 87,1 | 71,1 [69,3; 72,1] e 76,8 [74,7; 78,2] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | embaralhado em blocos | 16,5 e 10,3 | 50,4 e 49,3 | 33,9 [32,0; 35,9] e 39,1 [37,5; 41,8] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | religado em blocos | 16,5 e 10,3 | 84,7 e 84,4 | 68,2 [65,4; 69,6] e 74,1 [71,5; 76,6] | 0 e 0 | 0,020 e 0,020 |
| relativo | pesos embaralhados | 16,5 e 9,9 | 55,7 e 53,2 | 39,2 [37,3; 41,6] e 43,3 [42,3; 45,5] | 0 e 0 | 0,020 e 0,020 |
| relativo | religado por graus (= E/I) | 16,5 e 9,9 | 87,8 e 87,5 | 71,3 [69,9; 72,9] e 77,6 [75,6; 79,1] | 0 e 0 | 0,020 e 0,020 |
| relativo | embaralhado em blocos | 16,5 e 9,9 | 48,3 e 47,6 | 31,8 [30,4; 33,7] e 37,7 [36,1; 40,1] | 0 e 0 | 0,020 e 0,020 |
| relativo | religado em blocos | 16,5 e 9,9 | 85,3 e 84,8 | 68,8 [65,6; 70,5] e 74,9 [73,1; 77,0] | 0 e 0 | 0,020 e 0,020 |

Mudança do ganho em relação ao objetivo original, pareada por rede:

| Objetivo | Controles | Mudança do ganho, p.p. [IC95%] | Mudança na mediana dos controles | Mudança em D | Parcela do ganho original [IC95%] | Classe |
|---|---|---:|---:|---:|---:|---|
| equilibrado | pesos embaralhados | −75,5 [−81,7; −66,3] e −77,4 [−83,8; −69,6] | −80,1 e −80,6 | −4,6 e −3,3 | 36% [34; 39] e 37% [35; 40] | diminui |
| equilibrado | religado por graus (= E/I) | −26,1 [−34,0; −19,1] e −29,1 [−33,6; −23,5] | −30,7 e −32,3 | −4,6 e −3,3 | 73% [68; 79] e 73% [69; 77] | diminui |
| equilibrado | embaralhado em blocos | −67,1 [−72,7; −62,0] e −88,7 [−95,8; −81,5] | −71,7 e −91,9 | −4,6 e −3,3 | 34% [31; 36] e 31% [29; 33] | diminui |
| equilibrado | religado em blocos | −26,5 [−30,2; −21,4] e −31,5 [−36,3; −23,7] | −31,1 e −34,8 | −4,6 e −3,3 | 72% [69; 76] e 70% [67; 76] | diminui |
| relativo | pesos embaralhados | −79,0 [−84,8; −69,5] e −80,0 [−85,9; −71,7] | −83,6 e −83,7 | −4,6 e −3,7 | 33% [31; 36] e 35% [33; 38] | diminui |
| relativo | religado por graus (= E/I) | −25,9 [−33,2; −18,5] e −28,3 [−32,8; −22,7] | −30,5 e −32,0 | −4,6 e −3,7 | 73% [68; 79] e 73% [70; 77] | diminui |
| relativo | embaralhado em blocos | −69,2 [−74,7; −64,2] e −90,0 [−97,8; −82,8] | −73,9 e −93,7 | −4,6 e −3,7 | 31% [30; 33] e 30% [28; 31] | diminui |
| relativo | religado em blocos | −25,9 [−29,8; −20,9] e −30,7 [−35,2; −23,0] | −30,5 e −34,3 | −4,6 e −3,7 | 73% [69; 77] e 71% [68; 77] | diminui |

- **A queda vem dos controles.** A mediana deles melhora de 30 a 94 p.p. D melhora só 3,3 a 4,6.
- **Boa parte do ganho original era extrapolação ruim dos controles.** Com o objetivo original, 73% e 78% dos controles sorteados erram mais de 100, pior do que ler velocidade
  zero. Com os objetivos novos, são no máximo 2% por animal.
- **A queda depende da família.** Contra pesos embaralhados resta cerca de um terço do ganho. Contra religações restam cerca de 70%.
- **As religações continuam perto do erro de quem lê velocidade zero,** com medianas de 84 a 88. Embaralhar só os pesos dá 48 a 59. O objetivo original não mostrava essa diferença.

## Cruzeiro frontal

| Objetivo | Controles | Erro de D | Mediana dos controles | Ganho de D, p.p. [IC95%] | k de 200 | p de Holm |
|---|---|---:|---:|---:|---:|---:|
| missão (original) | pesos embaralhados | 2,3 e 2,7 | 24,3 e 26,3 | 22,0 [18,4; 29,5] e 23,6 [19,5; 26,2] | 0 e 0 | 0,020 e 0,020 |
| missão (original) | religado por graus (= E/I) | 2,3 e 2,7 | 18,5 e 21,7 | 16,2 [14,0; 17,8] e 19,0 [16,0; 21,1] | 0 e 0 | 0,020 e 0,020 |
| missão (original) | embaralhado em blocos | 2,3 e 2,7 | 27,5 e 26,2 | 25,2 [20,6; 32,6] e 23,4 [21,2; 28,7] | 0 e 0 | 0,020 e 0,020 |
| missão (original) | religado em blocos | 2,3 e 2,7 | 19,4 e 21,2 | 17,1 [14,9; 20,8] e 18,5 [14,5; 22,3] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | pesos embaralhados | 11,5 e 8,4 | 73,9 e 74,6 | 62,4 [59,6; 64,1] e 66,2 [63,4; 68,7] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | religado por graus (= E/I) | 11,5 e 8,4 | 69,8 e 71,2 | 58,3 [56,5; 62,5] e 62,7 [61,2; 65,4] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | embaralhado em blocos | 11,5 e 8,4 | 67,9 e 72,1 | 56,4 [54,2; 60,4] e 63,7 [58,7; 66,4] | 0 e 0 | 0,020 e 0,020 |
| equilibrado | religado em blocos | 11,5 e 8,4 | 69,0 e 70,5 | 57,5 [54,6; 59,6] e 62,1 [58,6; 64,7] | 0 e 0 | 0,020 e 0,020 |
| relativo | pesos embaralhados | 16,7 e 9,7 | 84,1 e 84,0 | 67,4 [63,0; 71,3] e 74,3 [67,3; 77,3] | 0 e 0 | 0,020 e 0,020 |
| relativo | religado por graus (= E/I) | 16,7 e 9,7 | 75,3 e 77,6 | 58,6 [55,3; 64,3] e 67,9 [64,9; 71,1] | 2 e 0 | 0,030 e 0,020 |
| relativo | embaralhado em blocos | 16,7 e 9,7 | 74,3 e 75,7 | 57,6 [53,3; 60,8] e 66,0 [59,9; 70,2] | 0 e 0 | 0,020 e 0,020 |
| relativo | religado em blocos | 16,7 e 9,7 | 71,7 e 75,9 | 54,9 [50,3; 58,4] e 66,1 [63,4; 69,4] | 2 e 0 | 0,030 e 0,020 |

| Objetivo | Controles | Mudança do ganho, p.p. [IC95%] | Mudança na mediana dos controles | Mudança em D | Parcela do ganho original [IC95%] | Classe |
|---|---|---:|---:|---:|---:|---|
| equilibrado | pesos embaralhados | +40,5 [+32,7; +44,1] e +42,6 [+38,9; +46,9] | +49,6 e +48,3 | +9,2 e +5,7 | 284% [211; 338] e 280% [250; 337] | aumenta |
| equilibrado | religado por graus (= E/I) | +42,1 [+40,0; +46,3] e +43,8 [+41,4; +46,9] | +51,3 e +49,5 | +9,2 e +5,7 | 359% [329; 416] e 331% [298; 387] | aumenta |
| equilibrado | embaralhado em blocos | +31,2 [+24,8; +36,1] e +40,3 [+33,6; +43,4] | +40,4 e +46,0 | +9,2 e +5,7 | 224% [177; 273] e 272% [220; 297] | aumenta |
| equilibrado | religado em blocos | +40,4 [+37,0; +43,0] e +43,6 [+39,1; +47,6] | +49,6 e +49,3 | +9,2 e +5,7 | 336% [281; 383] e 336% [280; 422] | aumenta |
| relativo | pesos embaralhados | +45,4 [+36,6; +50,4] e +50,7 [+44,6; +55,4] | +59,8 e +57,7 | +14,4 e +7,0 | 306% [226; 369] e 315% [278; 379] | aumenta |
| relativo | religado por graus (= E/I) | +42,4 [+39,1; +48,1] e +48,9 [+45,1; +52,9] | +56,8 e +55,9 | +14,4 e +7,0 | 361% [326; 421] e 358% [320; 416] | aumenta |
| relativo | embaralhado em blocos | +32,4 [+25,5; +37,0] e +42,5 [+35,2; +46,2] | +46,8 e +49,5 | +14,4 e +7,0 | 228% [179; 276] e 281% [227; 308] | aumenta |
| relativo | religado em blocos | +37,8 [+32,9; +41,8] e +47,7 [+43,3; +52,3] | +52,3 e +54,7 | +14,4 e +7,0 | 321% [269; 369] e 358% [300; 456] | aumenta |

- **O ganho maior não é um desempenho melhor de D.** D erra 3,1 a 7,3 vezes mais do que com o objetivo original. Os controles pioram ainda mais em p.p.
- **Em razão, a vantagem encolhe.** A mediana dos controles era 8 a 12 vezes o erro de D. Passa a 6 a 9 vezes no `equilibrado` e 4 a 9 no `relativo`.
- **No Hemibrain com `relativo`, quatro controles igualam ou superam D** (dois em cada família de religação). O original não tinha nenhum.

## Direções de voo (descritivo, acrescentado depois dos resultados)

| Direção | D, missão | Controles, missão | D, equilibrado | Controles, equilibrado | D, relativo | Controles, relativo |
|---|---:|---:|---:|---:|---:|---:|
| Frente | 2,8 e 3,6 | 20 a 39 | 10,6 e 8,1 | 68 a 75 | 15,6 e 9,3 | 72 a 84 |
| Oblíqua à frente | 14,6 e 11,2 | 87 a 116 | 12,8 e 10,4 | 72 a 79 | 14,3 e 10,4 | 73 a 83 |
| Lateral | 26,4 e 15,3 | 133 a 156 | 18,8 e 9,9 | 49 a 90 | 17,7 e 9,3 | 50 a 88 |
| Oblíqua para trás | 27,9 e 16,3 | 126 a 187 | 19,6 e 10,7 | 29 a 97 | 17,7 e 9,9 | 20 a 97 |
| Para trás | 27,5 e 18,7 | 115 a 176 | 20,2 e 11,0 | 28 a 98 | 18,6 e 9,6 | 15 a 99 |

As colunas de controles mostram a menor e a maior mediana entre as quatro famílias e os dois animais. Número de controles com erro até o de D, de 800 por animal:

| Direção | missão (original) | equilibrado | relativo |
|---|---:|---:|---:|
| Frente | 0 e 0 | 0 e 0 | 3 e 0 |
| Oblíqua à frente | 0 e 0 | 0 e 0 | 0 e 0 |
| Lateral | 0 e 0 | 0 e 0 | 0 e 0 |
| Oblíqua para trás | 0 e 0 | 14 e 0 | 70 e 0 |
| Para trás | 1 e 1 | 45 e 4 | 223 e 22 |

- **No voo para trás do Hemibrain, com `relativo`, D perde para boa parte dos controles.** São 147 dos 200 embaralhados em blocos, com mediana de 14,7 contra 18,6 de D,
  e 76 dos 200 com pesos embaralhados. As duas redes uniformes também erram menos: 6,5 e 8,3.
- **O erro de D é mais parecido entre direções.** Os controles que preservam a topologia trocam acerto para trás por erro à frente, e o agregado cobra essa troca.
- **A vantagem agregada não equivale a vantagem em cada direção.** No original, só um controle por animal igualava D em alguma direção.

## Redes uniformes (referência, sem teste)

São determinísticas, uma por tipo e animal. Por isso não têm IC, k nem p.

| Objetivo | Rede | Multidirecional | Vantagem de D | Frontal | Vantagem de D |
|---|---|---:|---:|---:|---:|
| missão (original) | uniforme global | 144,0 e 148,3 | 122,9 e 134,8 | 20,3 e 21,1 | 18,0 e 18,4 |
| missão (original) | uniforme em blocos | 115,4 e 142,9 | 94,3 e 129,3 | 11,9 e 18,6 | 9,6 e 15,8 |
| equilibrado | uniforme global | 49,5 e 46,8 | 33,0 e 36,5 | 68,7 e 64,3 | 57,2 e 55,9 |
| equilibrado | uniforme em blocos | 46,2 e 45,7 | 29,7 e 35,5 | 60,3 e 59,7 | 48,8 e 51,3 |
| relativo | uniforme global | 46,9 e 43,7 | 30,4 e 33,8 | 76,9 e 68,6 | 60,1 e 58,9 |
| relativo | uniforme em blocos | 43,7 e 42,4 | 27,2 e 32,5 | 68,3 e 65,6 | 51,6 e 55,9 |

D erra menos que as quatro uniformes em todos os objetivos, nas duas métricas.

## Sensibilidades (relato, sem decisão)

Faixa dos ganhos nas quatro famílias, em p.p.

| Variante | D multidirecional | Ganho | D frontal | Ganho | Maior k |
|---|---:|---:|---:|---:|---:|
| `missao_sem_empate` | 21,1 e 13,6 | 95 a 118 e 106 a 128 | 2,3 e 2,7 | 16 a 25 e 18 a 24 | 0 |
| `equilibrado_sem_empate` | 16,5 e 10,3 | 34 a 71 e 39 a 77 | 11,5 e 8,4 | 57 a 62 e 62 a 66 | 0 |
| `equilibrado_sem_repouso` | 16,5 e 10,3 | 34 a 71 e 39 a 77 | 11,5 e 8,4 | 56 a 63 e 62 a 66 | 0 |
| `equilibrado_8_setores` | 16,6 e 10,3 | 34 a 71 e 39 a 77 | 10,5 e 8,0 | 57 a 63 e 60 a 65 | 0 |
| `relativo_sem_empate` | 16,5 e 9,9 | 32 a 71 e 38 a 78 | 16,7 e 9,7 | 55 a 67 e 66 a 74 | 2 |
| `relativo_sem_repouso` | 16,5 e 9,9 | 32 a 71 e 38 a 78 | 16,8 e 9,7 | 54 a 67 e 66 a 74 | 2 |
| `relativo_8_setores` | 16,5 e 9,8 | 32 a 71 e 38 a 77 | 16,5 e 9,3 | 54 a 68 e 66 a 74 | 4 |
| `relativo_v0_1.5` | 16,4 e 9,9 | 32 a 72 e 38 a 78 | 17,0 e 10,0 | 55 a 67 e 66 a 74 | 2 |
| `relativo_v0_6` | 16,6 e 9,9 | 32 a 71 e 38 a 78 | 15,2 e 9,4 | 56 a 69 e 66 a 74 | 2 |
| `relativo_amostras_iguais` | 18,3 e 10,4 | 31 a 72 e 38 a 81 | 5,4 e 5,6 | 48 a 65 e 49 a 66 | 2 |

- **D supera as quatro famílias nos dois animais em todas as variantes,** pela mesma regra. A classe da mudança também é a mesma em todas as variantes dos
  objetivos novos. Tirar o empate do original dá mudança equivalente a zero (±1 p.p.) ou inconclusiva.
- **Tratamento do repouso, setores, v₀ e regra de empate quase não alteram os ganhos.** A maior diferença vem de dar o mesmo peso às 200 amostras: o erro frontal de D cai para
  5,4 e 5,6, com erro multidirecional de 18,3 e 10,4.
- **Exigir folga no ponto de operação (depois dos resultados)** muda os ganhos em até 1 p.p. nos objetivos novos e em até 5,4 no original.

## Previsões do protocolo

| Previsão | Resultado |
|---|---|
| O ganho multidirecional diminui muito e os controles voltam para perto ou abaixo de 100 | confirmada |
| D continua superior às quatro famílias na grade multidirecional | confirmada |
| O erro frontal de D aumenta | confirmada |
| Superioridade em cruzeiro frontal: sem previsão firme | D superior |

## O que isso muda no artigo 1

- **Pode ser mantido:** com esta leitura, D supera as quatro famílias de controles nas duas métricas agregadas, e isso não depende de priorizar o cruzeiro frontal.
- **Precisa de ressalva:** os 95 a 128 p.p. na grade multidirecional dependem do objetivo de calibração. Sem a prioridade frontal, o ganho fica entre 32 e 78 p.p.
- **Não pode ser dito:** que D é melhor em todas as direções com qualquer calibração.

O manuscrito não foi editado.

## Conferências e reprodução

Todas as conferências obrigatórias passaram.

| Conferência | Resultado |
|---|---|
| Cobertura | 1.606 redes × 13 variantes: 2 D, 4 uniformes e 1.600 controles |
| Objetivo `missao` contra o arquivo original, rede a rede | mesmas fiações e opções; coeficientes, J e erros **idênticos** nas 1.606 redes (tolerância 10⁻⁶) |
| Orçamento | 40 sementes de ajuste, 40 de seleção e nove opções por rede |
| Lacuna dual do `relativo` | máximo 4,6 × 10⁻⁹ (limite 10⁻⁶) |
| Gradiente dos mínimos quadrados | máximo 3,8 × 10⁻¹⁴ (limite 10⁻⁸) |
| Calibração | nenhuma rede ficou sem opção utilizável |
| Testes | suíte completa: 756 aprovados, 1 pulado e nenhuma falha; 32 são deste experimento |

As interfaces foram enviadas ao GitHub (`1d255ca`) antes de a avaliação começar. O protocolo é o commit `f993ddd`, e código e configuração não mudaram depois dele.

## Limitações

- **Sensibilidade feita depois da avaliação original.** Os resultados dela já eram conhecidos. O protocolo veio antes apenas dos erros com os objetivos novos.
- **Só a leitura anatômica de 12 parâmetros (L3).** Ela supõe a fase anatômica de cada hΔB, certa em D e errada em parte dos controles. O ganho é do conjunto fiação e leitura.
- **Dois animais.** O IC reamostra controles, com D fixo, e não mede variação entre indivíduos. Com 200 controles por família, o menor p de Holm possível é 0,020.
- **Sem correção entre os três objetivos nem entre as duas métricas.** O protocolo registrou isso.
- **Sem missões.** O erro frontal de D passa de 2,3 e 2,7 para 8,4 a 16,7 nos objetivos novos. O efeito disso no retorno não foi medido.
- **As amostras de calibração são as originais.** Há 40 de cruzeiro e só 5 a 17 manobras por direção em cada metade, então as outras direções têm pouca informação.
- **Contagens por direção, razões e o corte por folga** foram calculados depois dos resultados e não decidem nada.

## Como reproduzir

```bash
export OMP_NUM_THREADS=1
python src/camada2/calibracao_direcional.py calibrar --processos 4   # fase 1
python src/camada2/calibracao_direcional.py avaliar  --processos 4   # fase 2
python src/camada2/calibracao_direcional.py decidir                  # conferências, decisões e tabelas
python scripts/calibracao_direcional_relatorio.py                    # figura e tabelas deste relatório
python -m pytest -q tests/test_calibracao_direcional.py
```

`calibrar` recusa repetir se `interfaces.json.gz` já existir. Para refazer do zero, use uma cópia sem os resultados.

Tempo: 2 h 24 min na fase 1, 1 h 04 min na fase 2 e 30 s nas decisões (a estimativa era 2,5 a 3,5 h). Máquina: Ubuntu 24.04, i5-4440, quatro processos de um fio,
Python 3.12.3, NumPy 2.5.5 e SciPy 1.18.1. Os sha256 estão em `decisao.json` e nos metadados de cada fase.

| Arquivo | Conteúdo |
|---|---|
| `interfaces.json.gz` | por rede: nove opções de entrada e, por objetivo, a escolhida e os coeficientes |
| `redes.csv.gz` | erros de cada rede em cada objetivo e variante |
| `reproducao.csv.gz` | diferenças contra o arquivo original, rede a rede |
| `decisao.json` | conferências, decisões, intervalos e mudanças pareadas |
| `tabela_*.csv` | contrastes, erros por direção e opções escolhidas |
