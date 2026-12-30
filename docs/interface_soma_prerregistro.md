# Avaliação final da interface da soma vetorial: pré-registro em RASCUNHO

**Bloqueado até a aprovação de Fabio.** O código recusa a execução e as sementes 15501–16300 não foram usadas. Valores em
[`config/interface_soma.yaml`](../config/interface_soma.yaml), bloco `etapa3`. [Diagnóstico e prévia](interface_soma_resultados.md).

## O que já é conhecido

- Os resultados dos PRs #76 e #83, inclusive os 800 voos finais do #83, que **não** servem de confirmação aqui.
- O diagnóstico, a calibração e 100 voos de controle por condição deste trabalho. A prévia sugere a resposta de quase todas as perguntas.
- As perguntas e margens foram commitadas (`be5a7cb`) antes de ler esses 100 voos. Depois só mudaram o número de voos em C0 e a retirada de
  `por_modelo`.

## Desenho

- **Modelos:** A, B e D, cada um com a interface `comum` e com a corrigida (`por_modelo_leitura`), e a navegação convencional. Hemibrain v1.2 e Male
  CNS v0.9.
- **Interfaces congeladas** pelo sha256 da calibração. Nada é recalibrado.
- **Voo:** reto, 2 km, 12 m/s, filtro robusto do PR #83 e missão contínua. Bateria para 1,3 vez a distância até restarem 10%.
- **Condições:** C1 (ruído) e C4 (falhas), 800 voos cada, com uma decisão por condição. C0 (ideal), 200 voos, só relato.
- **Métricas:** erro do vetor, entrada em R e permanência por 60 s decidem. Parada, energia que sobra ao entrar e deslocamento na parada são relato.

## Perguntas e decisões

Cada decisão exige o mesmo resultado nos dois conectomas, com IC de 95% pareado por voo. Sem isso, é inconclusiva.

| | Pergunta | Decisão |
|---|---|---|
| G1 | A acompanha a convencional? | não inferior se o IC inteiro fica dentro da margem; inferior se fica todo além |
| G2 | B acompanha A? | idem |
| G3 | D acompanha B? | idem |
| G4 | A correção recupera D? | sim, se o IC de D corrigido − D comum fica todo abaixo de −1 m/100 m |
| G5 | Quanto da diferença era da interface? | maior parte, se o IC da parcela fica todo acima de 50%; só avaliável com diferença total positiva |

**Margens de G1 a G3:** 1 m/100 m no erro (20 m em 2 km, um quinto do orçamento), 5 pontos na entrada e 5 na permanência. Cada métrica tem sua decisão.
G1 a G3 usam a interface corrigida. D contra a convencional é relatado sem decisão.

**Previsões, já informadas pela prévia:** G1 não inferior. G2 inferior na permanência e inconclusiva no erro. G3 não inferior no erro. G4 recupera. G5, maior parte.

## Tamanho amostral e custo

- **Precisão com 800 voos:** meia-largura do IC de até 0,2 m/100 m no erro entre modelos corrigidos e de até 3,5 pontos na entrada e na permanência. Com a margem de 5
  pontos, dá para decidir quando a diferença real é menor que cerca de 1,5 ponto.
- **Tempo:** cerca de 1h55 com 4 processos no Linux, em lotes de 100 voos.
- **Memória:** 233 MB por processo, menos de 1 GB no total.

## Conferências obrigatórias

Células completas, erros finitos, sinais filtrados idênticos para todos, permanência ⊂ parada ⊂ entrada e mais energia nunca reduz a entrada. Se uma falhar,
nenhuma decisão é emitida.

## Decisões que dependem de Fabio

1. **Margens:** 1 m/100 m no erro e 5 pontos na entrada e na permanência. O PR #83 usou 10 pontos na entrada.
2. **Leitura calibrada de 12 parâmetros** como interface principal, aceita como engenharia.
3. **Missão contínua** e a lei de aproximação (2 m/s², rumo travado a 36 m).
4. **800 voos** em C1 e C4 e 200 em C0.
5. **Rodar agora ou junto com os nulos.** A prévia já indica as respostas de G1, G4 e G5. A pergunta aberta é se a fiação importa, e só modelos nulos com a
   mesma leitura calibrada respondem. **Recomendo incluir os nulos antes de congelar**, se você autorizar essa rodada.
