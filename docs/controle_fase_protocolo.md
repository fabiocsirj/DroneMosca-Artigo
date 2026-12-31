# Controle angular das contagens PFN → hΔB: protocolo (experimento 2.3 do artigo 1)

**Registrado em 31/12/2026, antes de calcular qualquer erro das fiações permutadas.** Agente B2, nuvem. Base `d025f9d`.
[Configuração](../config/controle_fase.yaml) · [código](../src/camada2/controle_fase.py) · [testes](../tests/test_controle_fase.py)

## Pergunta

A discussão do artigo 1 (`entregas/artigo_1/discussao.tex`, seção *O que se pode atribuir à conectividade*) levanta uma explicação
para a vantagem de D sobre os controles: as contagens medidas seguiriam, de forma aproximada, a organização por fase, e os controles
falhariam porque a destroem. Nenhuma família do artigo preserva a relação entre contagem e diferença de fase.

**Quanto da vantagem das contagens individuais de D se explica pela organização angular?**

## Desenho

Permutamos as contagens de sinapses só entre as arestas PFN → hΔB presentes em D, dentro de estratos. Comparamos três redes:

| Rede | O que preserva |
|---|---|
| **D** | Contagens medidas |
| **Controle angular** | Topologia, tipos, lado e multiconjunto de contagens em cada estrato definido pelo par ordenado de tipos, pelo lado do PFN e pela faixa de diferença de fase |
| **Referência** | O mesmo, sem a faixa de fase: estratos = par ordenado de tipos × lado do PFN |

A diferença entre a referência e o controle angular mede o que a organização angular, nesta resolução, preserva do desempenho.
A diferença entre o controle angular e D mede o que as contagens individuais acrescentam dentro das faixas.

Nada mais muda: as demais arestas internas, as entradas externas, os denominadores $N_i$, os compartimentos e as fases continuam os de D.
As fases não são redefinidas depois da permutação. Toda rede passa pela calibração da análise principal (`interface_nulos`): nove
opções de entrada, ganhos do ponto de operação, leitura L3 de 12 parâmetros ajustada nas sementes 15001–15040 e selecionada em
15041–15080, e as mesmas grades de avaliação.

### Fases e convenções

A diferença de fase da aresta do PFN $j$ para o hΔB $i$ é

$$\Delta_{ij} = \operatorname{wrap}_{[-180°,\,180°)}(\phi_i - \phi_j - \delta_j),\qquad \delta_j = \sigma_{\mathrm{lat}}\cdot \text{deslocamento}(\text{tipo}_j, \text{lado}_j).$$

- $\phi_i$ é a fase do hΔB pela posição de suas saídas no corpo em leque (`fases_fb.csv`). $\phi_j$ é a fase do glomérulo do PFN na ponte,
  em passos de 45°, com o lado direito deslocado de 22,5°. São as fases anatômicas da leitura e de B.
- $\delta_j$ e $\sigma_{\mathrm{lat}} = -1$ são os da equação dos pesos idealizados de B: +45° e −45° nos PFNd direito e esquerdo,
  −135° e +135° nos PFNv. Assim, $\Delta = 0$ é o alvo de B, onde o peso idealizado é máximo. Um teste confere essa convenção
  contra `fasores_ideais`: em cada hΔB e população, o PFN de menor $|\Delta|$ recebe o maior peso de B.
- Dentro de um par (tipo, lado), $\delta_j$ é constante. Centrar no alvo de B só translada a grade de faixas.

### Lado e sinal

O lado é o do PFN de origem na ponte. Os hΔB não têm lado anotado nestes conjuntos, e o modelo não distingue lado no destino.
O lado do PFN define $\delta_j$ e a população da entrada virtual. É o mesmo critério da religação em blocos do artigo.
Todas as conexões internas são colinérgicas e excitatórias. A execução confere o sinal +1, que a permutação preserva por construção.

### Faixas e fronteiras

Faixas semiabertas $[\text{início}, \text{fim})$ na circunferência, com a faixa 0 centrada em $c$:
$k = \lfloor(\Delta - c + w/2)/w\rfloor \bmod (360/w)$. A faixa que contém ±180° junta $[180 - w/2, 180)$ e $[-180, -180 + w/2)$.
$\Delta$ é arredondado a $10^{-9}$ grau antes da atribuição. Na base, a menor distância de $\Delta$ a uma fronteira de 30° é 0,09° no
Hemibrain e 0,46° no Male CNS.

### Largura

**Principal: 30°, centrada no alvo de B.** É o desvio-padrão do núcleo dos pesos idealizados de B ($\kappa = (\pi/6)^{-2}$).
Para um PFN, os 19 hΔB se espalham em cerca de 19° de fase, e uma faixa de 30° junta em média 1,6 hΔB por PFN. A média do cosseno numa faixa
de largura $w$ é $\sin(w/2)/(w/2)$: o primeiro harmônico do perfil por faixa fica em 98,9%, e o segundo, que descreve a bimodalidade
axônio e dendrito dos PFNd, em 95,5%.

**Sensibilidade (relato, sem decisão):** 15°, 60° e 30° com as fronteiras deslocadas de meia faixa ($c = 15°$).

### Estratos na base

Calculados antes de qualquer simulação (`python src/camada2/controle_fase.py estratos`).

| Conjunto | Família | Estratos | Unitários | Arestas em estratos permutáveis | Fração alterada esperada | Mediana de arestas por estrato |
|---|---|---:|---:|---:|---:|---:|
| Hemibrain | angular 30° | 31 | 4 | 99,1% | 91,3% | 13 |
| Hemibrain | referência | 4 | 0 | 100% | 97,8% | 111 |
| Male CNS | angular 30° | 33 | 3 | 99,4% | 91,6% | 12 |
| Male CNS | referência | 4 | 0 | 100% | 98,1% | 118 |

Um estrato é permutável quando tem pelo menos duas arestas com contagens distintas. A fração alterada esperada numa permutação uniforme
é $\sum_e (1 - m_{c_e}/s)$ dividido pelo número de arestas, em que $s$ é o tamanho do estrato e $m_{c_e}$ a multiplicidade da contagem
da aresta $e$. Empates de contagem dentro do estrato reduzem a fração efetivamente alterada. As tabelas completas saem em
`resultados/controle_fase/estratos.csv`.

## Amostragem e sementes

Duzentas redes por família e por conjunto, como nas famílias do artigo. A mesma semente vale nos dois conjuntos. Sementes inéditas,
ausentes de `config/`, `src/`, `scripts/`, `tests/`, `docs/` e das colunas de semente em `resultados/`:

| Família | Sementes |
|---|---|
| Angular 30° | 23001–23200 |
| Referência | 23201–23400 |
| 15° | 23401–23600 |
| 60° | 23601–23800 |
| 30° deslocada | 23801–24000 |
| Piloto de custo e testes de estrutura | 24901–24908 |

Permutação: `numpy.random.default_rng(semente)`, estratos em ordem crescente do rótulo, `rng.permutation` em cada estrato, na ordem das
arestas de `interface_nulos.arestas`. Nenhuma rede é descartada. Uma rede sem calibração conta com erro 100.

## Métricas e decisões

Métricas: erro no voo frontal (72 rumos a 12 m/s) e erro na grade multidirecional (24 rumos × 12 direções × 3, 6, 9 e 12 m/s), em
porcentagem da distância. Diferenças em pontos percentuais (p.p.). Relatos: erros angulares, razões de rapidez e erro por direção.

Por conjunto e métrica, com a rede como unidade:

| | Contraste | Estatística | Classe |
|---|---|---|---|
| Q1 | D contra angular | mediana(angular) − D, IC95% com 10 mil reamostragens de redes; posição $p=(1+k)/(1+n)$ | Regra do artigo: superior exige limite inferior > 1 p.p. e $p$ de Holm ≤ 0,05 |
| Q2 | D contra referência | Idem | Idem; Holm entre Q1 e Q2 |
| Q3 | Organização angular | mediana(referência) − mediana(angular), IC95% reamostrando as duas famílias de forma independente | Superior, equivalente (IC em ±1 p.p.), não inferior, inferior ou inconclusiva |
| Q4 | Fração explicada | $F = $ Q3 / Q2, com IC95% nas mesmas reamostragens | Interpretada só quando Q2 é superior |

Leitura conjunta, registrada antes dos dados:

| Q2 | Q3 | Q1 | Leitura |
|---|---|---|---|
| superior | superior | equivalente | A organização angular nesta resolução explica a vantagem das contagens sobre a referência, sem resíduo acima da margem |
| superior | superior | superior | Explica parte; resta contribuição das contagens individuais além das faixas |
| superior | equivalente | superior | A organização angular nesta resolução não explica a vantagem |
| outra combinação | | | Inconclusiva, com as classes descritas |

A conclusão geral exige a mesma leitura no Hemibrain e no Male CNS. Neste controle, a posição de D é um teste de permutação de
Monte Carlo exato: D é um elemento do grupo de permutações por estrato, e os controles são sorteios uniformes desse grupo. Isso não
vale para as religações do artigo. Uma classe inconclusiva não prova igualdade, e nenhuma leitura é causal.

## Conferências obrigatórias

Sem elas não há decisão: cobertura completa (D e cada família × semente × conjunto exatamente uma vez), D igual ao publicado em
`resultados/interface_fiacao/final/regime.csv.gz` com tolerância relativa de $10^{-6}$, métricas finitas, fiações distintas em cada
família e nenhuma igual a D.

## Já visto antes do registro

- Todos os resultados publicados do artigo 1, inclusive os erros de D e das famílias de 200 redes.
- A estrutura do bloco: arestas por tipo e lado, contagens por faixa, comprimento resultante do primeiro harmônico das contagens
  (PFNd 0,20 a 0,21; PFNv 0,90 a 0,93) e as tabelas de estratos acima.
- A reprodução de D nesta nuvem, igual ao publicado em 9 algarismos.

## Plataforma

Contêiner Linux da nuvem, 4 CPUs, Python 3.13, numpy 2.5.3 e scipy 1.18.1, um fio por processo. Hemibrain v1.2 e Male CNS v0.9.
D se reproduz aqui com a mesma precisão do CSV publicado, o que permite comparar as famílias novas com D nesta plataforma. As famílias
novas não são comparadas diretamente com as famílias do artigo, calculadas no Linux de referência, exceto como contexto descritivo.

## Custo medido e previsão (antes do lote)

Piloto com as sementes de custo 24901–24904, duas redes angulares e duas de referência por conjunto, sem gravar nem ler erros
([`custo.json`](../resultados/controle_fase/custo.json)): 2,9 s por rede (2,8 a 3,1 s), 6 s de parede para 8 redes com 4 processos,
memória máxima de 170 MB por processo, cerca de 0,7 GB no total para 15 GB disponíveis.

O lote tem 2.002 redes: D nos dois conjuntos e 5 famílias × 200 sementes × 2 conjuntos. Com 4 processos e um fio cada, a previsão é
de 25 min de parede. Redes que exigem a bissecção do ponto de operação podem levar várias vezes mais; o limite pessimista adotado é 1 h.
Cada rede é gravada ao terminar, e a execução retoma de onde parou.
