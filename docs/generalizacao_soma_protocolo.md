# Generalização da soma vetorial: pré-registro (27/12/2026)

**Registrado pelo Agente B2 antes de calcular qualquer erro do FlyWire, de D perturbado ou de fiação com as sementes novas.**
O registro está em `0b3fd78`. O código foi congelado depois, com os sha256 no bloco `congelado` do YAML. As mudanças de implementação entre os dois commits estão no `historico`.
Valores em [`config/generalizacao_soma.yaml`](../config/generalizacao_soma.yaml). Protocolo de origem: [PR #89](interface_fiacao_prerregistro.md),
[resultados](interface_fiacao_final.md). Fabio autorizou a tarefa de generalização; este protocolo não foi revisado por ele antes do congelamento.

## Perguntas

O PR #89 mostrou, no Hemibrain v1.2 e no Male CNS v0.9, que a fiação medida D supera quatro famílias de fiações nulas na soma vetorial
PFN → hΔB, com calibração igual. Três limites ficaram abertos e viram perguntas separadas:

| | Pergunta | Natureza | Onde decide |
|---|---|---|---|
| **G** | O resultado se transfere a um terceiro animal, reconstruído por outro método (FlyWire v783, ssTEM)? | generalização **biológica** | FlyWire |
| **P** | A vantagem resiste a erros de ±30% nos pesos, a ordem do ruído técnico entre reconstruções (Schlegel et al. 2024)? | sensibilidade **metodológica** | Hemibrain e Male CNS |
| **L** | A vantagem depende de a leitura supor a fase anatômica de D? | sensibilidade **metodológica** | Hemibrain e Male CNS |
| **M** | Quais propriedades da fiação sustentam a vantagem? | **exploratória**, sem decisão | os três |

Uma conclusão de P ou L não é evidência de generalização biológica, e G não diz nada sobre a robustez do método. P, L e M também rodam no
FlyWire, só como relato.

## O que já é conhecido

- Os PRs #76, #83, #84 e #89. As decisões F1–F4, F5, L1, L2 e G1–G5 do PR #89 e o diagnóstico do decodificador: com a fase **funcional**
  medida em cada hΔB, 157 e 374 de 800 nulos igualaram D em voo frontal. **A leitura LF abaixo não é previsão nova em `erro_cruzeiro`.**
- No FlyWire: o [T2 negativo](separacao_flywire_hemibrain.md) (outro protocolo, direção de deslocamento) e a H2 (D limpo com 80 m/100 m).
  Defeitos conhecidos: LNO2 direito `outlier_seg` (distorce os denominadores dos PFNd) e contagens 2–10× menores na PB e no NO.
- A estrutura dos três subcircuitos. No FlyWire: 40 PFNd, 21 PFNv, 18 hΔB e 780 arestas (Hemibrain 1.343, Male CNS 1.433). O bloco
  PFN → hΔB tem tamanho parecido nos três, e o PFNd → PFNd do FlyWire tem 531 sinapses, contra 5.479 e 7.684.
- O alinhamento entre a fase LW e a fase anatômica em D é 0,93, 0,91 e 0,82. Calculei esse valor **depois** de fixar a definição de LW.
- A reprodução na nuvem de D e da semente 17101 de cada família do PR #89, com diferenças de até 5e-7 m/100 m.
- No FlyWire, só que D carrega no pipeline e que o ponto de operação da célula 0,5/todos atinge a folga pela regra. **Nenhum erro do FlyWire foi calculado.**

## Desenho comum

- **Mesmo orçamento de calibração para toda fiação:** a grade de 9 células, o ponto de operação, as 80 sementes de calibração 15001–15080,
  o custo J e o desempate do PR #89, sem mudança e com as funções congeladas de `interface_nulos.py`. Isso vale para D, os nulos, os uniformes,
  D perturbado, as manipulações por bloco e A e B do FlyWire. Uma fiação sem célula utilizável recebe erro 100 e nunca é descartada.
- **Avaliação:** a grade regular do PR #89, fora da calibração. São duas métricas, com uma decisão cada: `erro_cruzeiro` (voo frontal a 12 m/s)
  e `erro_geral` (todas as direções até 12 m/s), em m/100 m.
- **Classes do PR #89:** superior, equivalente, não inferior, inferior e inconclusiva, pelo IC95 do ganho contra a margem de 1 m/100 m
  (permanência: 0,05).

## G · FlyWire

- **Regime:** D contra 200 fiações novas de cada família: pesos embaralhados, religado por graus (= graus e E/I, conferido),
  embaralhado em blocos e religado em blocos. A regra é a do estágio 1 do PR #89: p por posição, Holm entre as quatro famílias e
  IC da mediana dos nulos menos D. Os uniformes global e em blocos entram só como relato no regime.
- **Missões** (voo reto de 2 km a 12 m/s, filtro robusto, folga de 1,3): D, B, A e a convencional com 400 voos em C1 e C4 e 100 em C0 (relato).
  As 20 primeiras fiações das famílias superiores em `erro_cruzeiro` voam 50 voos. Os uniformes voam 400. Decidem o erro do vetor e a
  permanência. D × B, D × A, A × convencional e D × convencional ficam só como relato.
- **Sinal lateral:** o FlyWire usa +1 e os outros dois, −1. O circuito, o registro de sensores e a convencional do FlyWire usam +1.
- **Leitura:** generaliza se D for superior às quatro famílias em `erro_cruzeiro` e, em missão, a toda família testada e aos dois uniformes.
  Generaliza em parte se for superior a algumas, e não generaliza se não for superior a nenhuma. `erro_geral` é lido à parte.
- **Previsão:** nenhuma de direção. O T2 e a H2 foram negativos no FlyWire, mas usavam outra interface. A análise estática só do FB replicou.

## P · ±30% nos pesos

- **Principal:** 100 versões de D por conectoma. Cada aresta interna é multiplicada por um fator independente U(0,7; 1,3).
  Cada versão é recalibrada. As referências são os nulos novos de L, com leitura L3 e na mesma plataforma.
- **P1 · vantagem:** o ganho é a mediana dos nulos menos a mediana de D perturbado, com IC por reamostragem independente dos dois conjuntos.
  A AUC = P(D perturbado < nulo) usa o mesmo bootstrap. **Superior** exige o IC do ganho acima de 1 e o limite inferior da AUC acima de 0,95.
  A decisão usa a conjunção nos dois conectomas.
- **P2 · estabilidade:** mediana de D perturbado menos D, com classes com margem 1. "Equivalente" significa que ±30% não muda D além de 1 m/100 m.
- **Relato:** ±15% e ±50% por aresta, ±30% com um fator por par de tipos (viés de detector) e ±30% no FlyWire.
- **Leitura:** a vantagem resiste se P1 for superior nas quatro famílias e nas duas métricas.
- **Previsão:** P1 superior em `erro_geral`. Em `erro_cruzeiro` não há previsão forte, porque o PR #89 mostrou que os pesos medidos importam mais que a topologia.

## L · leitura anatômica × alternativas

Cada leitura escolhe a sua célula na mesma grade, com o mesmo J e as mesmas amostras. Todas são lineares no estado da rede.

| Leitura | Fase de cada hΔB | Parâmetros |
|---|---|---|
| L3 (principal do PR #89) | anatômica | 12 |
| **LW** (nova) | implícita na própria fiação: arg Σ W_ij exp(i(φ_j + 180°·[j é PFNv])) | 12 |
| LF | funcional, medida nas amostras de cruzeiro da calibração | 12 + uma por hΔB |

- **Decisão:** a regra do estágio 1 do PR #89 em cada leitura e métrica, com 100 nulos novos por família em cada conectoma.
  Holm entre as quatro famílias e conjunção nos dois conectomas. L3 com sementes novas é a réplica do F1–F4.
- **Leitura:** a vantagem não depende de supor a fase anatômica de D se D for superior às quatro famílias com LW nas duas métricas.
- **Previsões:** L3 superior nas duas métricas, por réplica. LF não superior em `erro_cruzeiro` e superior em `erro_geral`, como no PR #89.
  LW superior em `erro_geral` e sem previsão em `erro_cruzeiro`.
- **Relato:** ruído de 1% e 5% nas taxas, o linear ótimo do PR #89, LW e LF na célula escolhida por L3 e L3 × LW × LF em D.

## M · propriedades da fiação (exploratória)

- **M1:** correlações de Spearman entre o erro e as propriedades estruturais de cada fiação nos nulos novos e em D perturbado.
  As propriedades são o alinhamento vetorial PFNd e PFNv → hΔB, a variação do total por hΔB, o alinhamento da fase LW com a anatômica,
  a fração de arestas originais e o peso relativo das recorrências.
- **M2 · necessidade:** em D, embaralhar (20 sementes) ou uniformizar os pesos de um só bloco: PFN → hΔB, PFN → PFN, hΔB → hΔB ou hΔB → PFN.
- **M3 · suficiência:** 20 religados por graus recebem de volta o bloco PFN → hΔB medido ou passam a ter totais iguais por hΔB. A comparação é pareada com o mesmo nulo.
- Associação não é causa. Uma intervenção num bloco não separa topologia de pesos.

## Controles e conferências

Se uma conferência falhar, a decisão correspondente não é emitida e a falha é relatada.

1. **Reprodução:** D e a semente 17101 de cada família do PR #89, nos dois conectomas, com tolerância de 1e-5.
2. **Dinâmica:** ponto fixo × simulação de 12 s em D, B e A do FlyWire e em D dos outros dois, com tolerância relativa de 1e-3.
3. **Controle negativo:** em D, a leitura recalibrada com a bússola parada precisa errar mais de 50 m/100 m.
4. **Integridade:** células completas, erros finitos, fiações distintas, nenhuma igual a uma fiação publicada, religado por graus = graus e E/I
   e versões perturbadas diferentes de D.
5. **Pareamento:** nos lotes de voos, os sinais filtrados têm a mesma assinatura em todos os modelos.
6. **Conferência independente:** um código separado recalcula as duas métricas a partir das estimativas gravadas na grade, para D, os uniformes
   e as 10 primeiras fiações de cada família e conjunto, com tolerância de 1e-9. O mesmo vale para as decisões.

## Sementes

19001–21400, ausentes de `config/`, `src/`, `scripts/`, `tests/` e de toda coluna de semente em `resultados/`. As sementes 15501–16300 e
17101–17300 do PR #89 não são usadas, exceto a 17101 no controle de reprodução, cujo resultado já está publicado. A calibração usa
15001–15080 em toda fiação, como parte do procedimento. O ensaio do código usa só sementes já vistas (15101–15200 e 17001–17050).

## Multiplicidade e limites declarados

- Holm corrige as quatro famílias dentro de cada conjunto, métrica e leitura, e não entre métricas, leituras ou perguntas.
- Em L e P, 100 nulos por família dão p mínimo de 0,0099. No pior caso de Holm, nenhum nulo é tolerado. O FlyWire usa 200, como no PR #89.
- O FlyWire tem 18 hΔB e 21 PFNv. A leitura LW depende das fases dos PFN, que vêm da bússola medida.
- Mesmo que G seja positiva, três animais não estimam a variação na espécie.
- A plataforma é a nuvem (Linux, Python 3.13). As comparações confirmatórias usam só fiações calculadas aqui. As do PR #89 servem apenas à conferência de reprodução.
