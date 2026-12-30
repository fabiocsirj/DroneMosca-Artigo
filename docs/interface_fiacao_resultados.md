# Fiação, interface e decodificador: resultados exploratórios (25/12/2026)

**Nada aqui é confirmatório.** Usei sementes de desenvolvimento já vistas e fiações nulas de exploração. As sementes finais 15501–16300 e 17101–17300
não foram usadas. [Plano registrado antes de simular](interface_fiacao_desenho.md) · [configuração](../config/interface_fiacao.yaml) ·
[pré-registro em rascunho](interface_fiacao_prerregistro.md) · dados em [`resultados/interface_fiacao/`](../resultados/interface_fiacao/).

A = oito colunas ideais. B = pesos ideais nas fases medidas. D = fiação medida. Erros em m/100 m; dois valores separados por "e" são Hemibrain v1.2 e
Male CNS v0.9.

## Respostas curtas

1. **A fiação medida importa?** Os dados exploratórios indicam que sim. Com tudo recalibrado em cada fiação, D errou 2,3 e 2,7 em voo frontal, e as medianas dos nulos
   ficaram entre 21 e 37. Só 1 de 400 nulos igualou D em voo frontal e nenhum igualou em todas as direções.
2. **Quanto vem do decodificador?** A leitura de 12 parâmetros reduz o erro de D de 11,5 e 13,2 para 2,3 e 2,7, mas não faz isso pelos nulos. Em voo frontal, parte da vantagem
   de D vem de a fase anatômica usada na leitura só estar certa na fiação dele. Com fases medidas, 37 e 86 de 200 nulos igualam D.
3. **O que é próprio da fiação?** Representar a velocidade em qualquer direção do corpo. Essa vantagem resistiu a três decodificadores e a ruído.
4. **A correção é geral?** Para o voo frontal, sim: outras velocidades, rumos e paradas. Em voo lateral ou para trás, D ainda erra 15 a 27.
5. **Pareamento:** os cerca de 10% de classificações diferentes entre modalidades caem para 1 a 2%. As demais conclusões do PR #84 se mantêm.
6. **Entrada em R não compara estimadores em voo reto.** Um estimador que lê zero entra tanto quanto a navegação convencional.

## 1. Correções da revisão do Agente A

### Pareamento dos sensores

**O problema era real.** O gerador de sensores sorteia vários processos em sequência, e o número de sorteios depende da duração do voo. O registro de 224 s
e o de 283 s com a mesma semente tinham, portanto, falhas e referências diferentes em C4. Em C1 e C0 os sinais já coincidiam.

**A correção** usa um registro único, com a duração máxima, e recortes dele. A parada separada passa a ler o trecho do registro em que o voo chegou. Com
trajetória e comando iguais, os sinais são idênticos até a primeira diferença de comando (há testes de regressão).

Voos com classificação diferente entre missão contínua e parada separada, em C4 (1.900 pares de voo e modelo):

| Métrica | PR #84 | Registro comum |
|---|---:|---:|
| Entrada em R | 9,9% | 1,6% |
| Parada em R | 9,0% | 0,9% |
| Permanência | 9,8% | 1,8% |

**O que permanece da conclusão anterior.** Dos cerca de 10% de voos que mudavam de classificação, **só 1 a 2 pontos vêm da modalidade de missão.** Os outros
8 vinham dos sensores despareados. Retifico essa estimativa do PR #84. A diferença líquida entre modalidades continua pequena: até 1,6 ponto no conjunto dos
modelos e até 4 pontos por modelo.

**As conclusões principais do PR #84 se mantêm.** A missão contínua se reproduziu bit a bit. O erro do vetor em C4, que vinha do registro de 224 s,
mudou em média 0,8 m/100 m por voo, mas pouco nas médias:

| C4 | PR #84 | Registro comum |
|---|---:|---:|
| D corrigido − D comum | −8,75 e −6,15 | −8,72 e −6,11 |
| D corrigido − convencional | +0,91 e +1,04 | +1,00 e +1,18 |
| Parcela da diferença explicada pela interface | 91% e 85% | 90% e 84% |

### Permanência e reserva de energia

| C4, folga 1,3 | Entrada em R | Parada em R | Permanência 60 s | Permanência com ≥ 10% até o fim |
|---|---:|---:|---:|---:|
| Convencional | 83% | 79% | 77% | **0%** |
| A corrigido | 82% e 82% | 79% e 79% | 76% e 76% | **0%** |
| B corrigido | 52% e 70% | 39% e 63% | 36% e 59% | **0%** |
| D corrigido | 67% e 67% | 64% e 60% | 59% e 59% | **0%** |

**A quarta métrica é zero para todos, em todas as condições.** Com folga 1,3 em 2 km, o voo típico entra em R com 58 s de energia acima da reserva, para
com 50 s e termina os 60 s cerca de 10 s abaixo dos 10%. Nenhuma das 2.755 permanências manteve a reserva. Isso é limite da energia, não dos modelos:
a missão mediana precisa de folga 1,36. Com folga 1,4, quase todas as permanências mantêm a reserva; com 1,5, todas.

**Limites do modelo de energia.** O consumo é constante por tempo. Pairar pode custar mais que voar em cruzeiro: se custar 20% a mais, até a folga de 1,4 deixa
quase todos sem reserva (0 a 13% dos voos a mantêm). Não há vento, temperatura nem envelhecimento da bateria, e nada foi calibrado com registros do M30. Por isso a métrica é só relato.

## 2. O que o decodificador usa

![Erro por leitura](../resultados/interface_fiacao/fig_leituras.png)

Cada leitura escolheu a própria tônica, com o mesmo procedimento.

- **O sinal de direção vem dos hΔB.** Só com os PFN (L2), nenhum modelo navega: erro de 91 a 100, o mesmo que não se mover.
- **O que a correção remove é um deslocamento fixo.** Em D, uma matriz 2×2 melhora pouco (9,3 e 12,8). Somar uma constante já leva a 2,4 e 3,5, quase o
  mesmo que os 12 parâmetros (2,3 e 2,7).
- **Os PFN fazem essa correção acompanhar a velocidade.** Com a constante, D erra 29 e 42 quando se incluem outras direções e velocidades, e lê até
  2 m/s parado. Com os PFN, 21 e 14, e no máximo 0,04 m/s parado.
- **A assimetria dos PFN não dá direção útil.** As quatro taxas médias variam 16 a 20% com o rumo, mas em L3 a direção vem do fasor dos hΔB.
- **Os hΔB não são trocáveis em D.** Permutados na leitura e recalibrados, D sobe para 37 e 33. A continua bem (2,2 e 2,6) e B fica no meio (6,5 e 5,3).
- **Uma ressalva sobre leituras mais livres.** Se os PFN são sorteados em quatro grupos quaisquer, a leitura só dos PFN passa a navegar (mediana de 14 a 17). Grupos
  aleatórios têm fases desiguais. Um decodificador com pesos por neurônio poderia contornar os hΔB, então o número e o tipo de parâmetros precisam ficar fixos.
- **Ruído nas taxas:** com 1% da taxa máxima, D passa de 2,3 e 2,7 para 5,2 e 5,1; com 5%, para 22. A é mais sensível (18 e 12 com 1%), porque o desempate escolheu para ele
  a tônica em todos os neurônios, que comprime o sinal. Isso é efeito da interface, não da arquitetura.

## 3. A fiação medida contra as nulas

**Adequação dos nulos.** Os três tipos do subcircuito são colinérgicos, então **religar por graus e religar por graus e E/I dão a mesma fiação**: são uma
evidência, não duas. Os nulos da H1a também trocam pesos entre tipos. Por isso acrescentei duas famílias que preservam o total entre tipos ("em blocos"). A tabela do
que cada uma preserva está no [plano](interface_fiacao_desenho.md#etapa-3-modelos-nulos).

### No regime, com tudo recalibrado em cada nulo

![Nulos com leitura L3](../resultados/interface_fiacao/fig_nulos.png)

50 fiações por família e conectoma, leitura de 12 parâmetros:

| Fiação | Voo frontal | Nulos ≤ D | Todas as direções | Nulos ≤ D |
|---|---:|---:|---:|---:|
| **D, medida** | **2,3 e 2,7** | – | **21 e 14** | – |
| Pesos embaralhados | 23 e 27 | 0 e 0 | 146 e 146 | 0 e 0 |
| Religado por graus (= E/I) | 22 e 21 | 1 e 0 | 114 e 120 | 0 e 0 |
| Embaralhado em blocos | 31 e 37 | 0 e 0 | 135 e 137 | 0 e 0 |
| Religado em blocos | 21 e 21 | 0 e 0 | 118 e 109 | 0 e 0 |
| Uniforme global (uma fiação) | 20 e 21 | – | 144 e 148 | – |
| Uniforme em blocos (uma fiação) | 12 e 19 | – | 115 e 143 | – |

Os valores dos nulos são medianas.

- **Interface de D aplicada sem recalibrar (comparação A):** os nulos erram 90 a 121 em voo frontal. Essa comparação favorece D e não serve de prova.
- **Falhas:** todas as 400 fiações calibraram. A busca do PR #84 não bastava para muitas; a bissecção resolveu. Em 25, o ponto escolhido ficou abaixo da folga
  exigida, e a exigência estrita não muda o quadro. Houve saturação em 8 e dois regimes de atividade em 1, todas no Male CNS. Nada foi descartado.
- **A medida que distingue D:** o alinhamento de fase entre PFNd e hΔB é 3 a 6 vezes maior que nos nulos, e o total de entrada quase não varia entre os hΔB
  (coeficiente de variação de 0,04 e 0,03, contra 0,18 a 0,28).

### Quanto disso depende do decodificador

Este diagnóstico foi acrescentado **depois** de ver os resultados acima. Um decodificador com pesos por neurônio também funcionava nos nulos, então comparei três leituras:
a L3, que supõe a fase anatômica de cada hΔB; a L3 com a fase **medida** na calibração (31 parâmetros); e o melhor decodificador linear por neurônio para cada nível de
ruído (40 parâmetros).

![Decodificadores e ruído](../resultados/interface_fiacao/fig_decodificador.png)

Nulos que igualam ou superam D, de 200 por conectoma:

| Decodificador | Ruído nas taxas | Voo frontal | Todas as direções |
|---|---:|---:|---:|
| L3, fase anatômica | sem ruído | 1 e 0 | 0 e 0 |
| L3, fase anatômica | 1% | 0 e 0 | 0 e 0 |
| L3, fase anatômica | 5% | 0 e 0 | 0 e 0 |
| L3, fase medida | sem ruído | 37 e 86 | 0 e 0 |
| L3, fase medida | 1% | 4 e 40 | 0 e 0 |
| L3, fase medida | 5% | 3 e 13 | 0 e 0 |
| linear ótimo por neurônio | sem ruído | 3 e 41 | 0 e 5 |
| linear ótimo por neurônio | 1% | 0 e 0 | 0 e 0 |
| linear ótimo por neurônio | 5% | 11 e 10 | 0 e 0 |

- **Em voo frontal, parte da vantagem é do par fiação e decodificador.** A fase anatômica dos hΔB está certa em D e errada nos nulos. Com a fase medida, muitos
  religados igualam D. O próprio D piora com essa leitura (4,2 e 6,8).
- **Em qualquer direção do corpo, a vantagem é da fiação.** Quase nenhum nulo iguala D, com qualquer decodificador testado.
- **O motivo da diferença:** em voo frontal a velocidade é constante e basta um código de rumo. Representar a velocidade em qualquer direção exige combinar as
  quatro populações nas fases certas, e é isso que as fiações nulas perdem.
- **Com ruído de 1% e o melhor decodificador linear, D volta a superar todos,** com cerca de metade do erro.

### Em missões

As 10 primeiras fiações de cada família, 50 voos de 2 km em C4, leitura de 12 parâmetros recalibrada. Comparação com D nos mesmos voos:

| Fiação | Erro do vetor | Permanência | Entrada em R (relato) |
|---|---:|---:|---:|
| Convencional | 3,5 | 78% | 84% |
| **D, medida** | **4,4 e 4,4** | **60% e 58%** | 70% e 64% |
| Pesos embaralhados | 19 e 37 | 1% e 0% | 39% e 21% |
| Religado por graus (= E/I) | 30 e 20 | 0% e 0% | 25% e 35% |
| Embaralhado em blocos | 28 e 42 | 8% e 3% | 38% e 33% |
| Religado em blocos | 24 e 17 | 1% e 1% | 37% e 37% |
| Uniforme global | 22 e 22 | 0% e 0% | 26% e 48% |
| Uniforme em blocos | 13 e 19 | 6% e 2% | 50% e 48% |

- **Nenhuma das 80 fiações nulas teve erro médio menor ou igual ao de D.** O melhor nulo errou 5,9 e 6,4.
- **O ganho de D vai de 13 a 37 m/100 m,** conforme a família. O menor limite inferior do IC de 95%, que reamostra fiações e voos, é 5,9.
- **A variação está nas fiações.** O desvio-padrão entre fiações é de 7 a 24 m/100 m, por isso mais voos não substituem mais fiações.

Leituras em D, 100 voos por condição:

| Leitura de D | Erro em C4 | Permanência em C4 |
|---|---:|---:|
| L0, um ganho | 11,9 e 12,9 | 10% e 11% |
| L1, matriz 2×2 | 9,7 e 12,6 | 16% e 10% |
| L2, só PFN | 90 e 90 | 0% e 0% |
| L3, 12 parâmetros | 4,5 e 4,7 | 59% e 59% |

### A entrada em R não mede integração do deslocamento

L2 erra 90 m/100 m e mesmo assim entra em R em 47 e 46% dos voos. Testei o extremo, **um estimador que sempre lê velocidade zero**: ele entra em R em 100% (C0),
97% (C1) e 85% (C4) dos voos. A convencional entra em 100%, 94% e 83%.

A missão começa com o vetor de retorno exato e o rumo vem da engenharia. Quem não percebe o próprio movimento segue reto para casa e atravessa R sem saber.
**Em voo reto, a entrada em R serve para o risco operacional, mas não para comparar estimadores.** O erro do vetor e a permanência reprovam esse caso, com 100 m/100 m e 0%. Isso também limita a
leitura da entrada nos PRs #76, #83 e #84, cujas decisões não alterei.

## 4. A correção é geral?

![Erro por direção](../resultados/interface_fiacao/fig_generalizacao.png)

| Erro de D com L3 | Hemibrain | Male CNS v0.9 | Sem correção (L0) |
|---|---:|---:|---:|
| Frente, 3 a 12 m/s | 2,3 a 3,7 | 2,7 a 5,0 | 10 a 13 |
| Lateral | 26 | 15 | 29 e 19 |
| Para trás | 27 | 19 | 31 e 30 |
| Vários segmentos, só o rumo ou a rapidez muda | 1,2 e 2,2 | 1,6 e 2,8 | 10 a 13 |
| Vários segmentos, a direção no corpo muda | 17 | 9,5 | 18 e 13 |
| Parado | 0,04 m/s | 0,00 m/s | 0,05 e 0,00 m/s |

- **Geral para o voo frontal, parcial fora dele.** A correção vale para outras velocidades, rumos e paradas. Em voo lateral, oblíquo ou para trás, D melhora pouco.
- **O que falta fora do voo frontal é magnitude e ângulo.** D lê 16% e 8% menos velocidade em média, com 7° e 5° de erro.
- **Os dados de calibração importam muito.** Ajustada só com cruzeiro, L3 erra 68 e 65 no geral. Ajustada só com manobras, piora o voo frontal para 14 e 10. O ajuste misto é um
  compromisso que prioriza o voo frontal.
- **B generaliza melhor que D** (7 e 10 no geral). A vantagem de D sobre as fiações nulas não significa que ele supere pesos ideais nas mesmas fases.
- **Atraso de 0,7 s em todos,** inclusive A. Vem dos filtros neurais e pouco afeta o vetor de retorno.

## 5. Interpretação para a tese

- **H1a.** O resultado aponta na direção da hipótese em outra tarefa e com outra interface, agora com leitura igualmente calibrada para todos. Não é confirmação: a decisão depende
  da avaliação prospectiva com fiações novas.
- **H1c.** Na mesma topologia, pesos uniformes erram 12 a 21 em voo frontal, contra 2,3 e 2,7 de D. Isso sugere que as contagens de sinapses carregam informação útil. São só duas fiações uniformes por
  conectoma, então o resultado vale para elas.
- **O que a evolução acrescenta aqui** é um alinhamento de fase entre PFNd e hΔB e uma distribuição uniforme de entradas. Isso permite uma leitura simples e fixa. Num circuito sem essa
  estrutura, o decodificador precisa conhecer cada neurônio.
- **O limite da afirmação.** A arquitetura ideal (A) e a navegação convencional continuam errando menos que D. A fiação medida é melhor que fiações quaisquer com os
  mesmos ingredientes, não melhor que um projeto de engenharia. As duas camadas da tese continuam separadas.
- **Dois animais, um subcircuito.** Os três tipos de neurônio, a interface tônica e a bússola de engenharia são escolhas nossas.

## 6. Limitações

- As sementes de desenvolvimento e os valores de A, B e D já eram conhecidos. O diagnóstico do decodificador e a leitura nula foram feitos depois de ver os nulos.
- As 50 fiações por família limitam a fração de nulos tão bons quanto D a no máximo 7% (IC de 95%, com zero em 50) ou 11% (com um em 50).
- As missões são retas, a 12 m/s e sem vento. A vantagem de D em outras direções foi medida no regime, não em missão.
- Não testei decodificadores não lineares nem leitura dos PFN por neurônio.

## 7. Recomendações e decisões de Fabio

1. **Aprovar ou ajustar o [pré-registro](interface_fiacao_prerregistro.md).** Ele continua bloqueado.
2. **Métricas do estágio no regime:** recomendo decidir com voo frontal **e** todas as direções. A segunda entrou depois de ver estes dados.
3. **Entrada em R:** recomendo mantê-la em G1–G3 como estava, mas não usá-la para afirmar que um estimador navega.
4. **Tônica só nos PFN:** em A, o desempate escolheu tônica em todos os neurônios, que resiste menos a ruído. Mudar isso exige recalibrar, então fica para uma próxima versão, se você quiser.
5. **Folga de energia:** para avaliar permanência com reserva em 2 km, a H3 precisa de folga de pelo menos 1,4, e mais que isso se pairar custar mais que voar.
6. **Voo lateral e oblíquo:** se forem parte da missão, a calibração precisa dar mais peso a eles.

## Reproduzir

```bash
export OMP_NUM_THREADS=1
for c in C4 C1 C0; do python src/camada2/interface_pareada.py missoes --condicao $c --processos 4; done
python src/camada2/interface_nulos.py leituras --processos 4
python src/camada2/interface_nulos.py nulos --processos 4
python src/camada2/interface_decodificador.py --processos 4
python src/camada2/interface_ensaios.py generalizacao --processos 4
python src/camada2/interface_ensaios.py missoes_nulos --processos 4
python src/camada2/interface_ensaios.py missoes_leituras --processos 4
for s in etapa1 nulos decodificador generalizacao leitura_nula figuras; do python scripts/interface_fiacao_$s.py; done
```

Máquina: i5-4440, 4 núcleos, 8 GB, Ubuntu 24.04. Tudo levou cerca de 4 h, com até 200 MB por processo.
