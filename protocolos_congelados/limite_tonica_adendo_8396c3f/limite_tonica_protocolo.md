# Limite da fração tônica na calibração: protocolo (artigo 1, 31/12/2026)

**Sensibilidade posterior à [avaliação confirmatória](interface_fiacao_final.md) e às análises de [calibração direcional](calibracao_direcional_resultados.md) e de
[controle angular](controle_fase_resultados.md).** Não altera protocolos, dados nem decisões delas. As regras foram registradas em commit antes de calcular
qualquer erro nas grades de avaliação com fração acima de 1. Fabio pediu a análise. O protocolo foi redigido por um agente de inteligência artificial e
executado sem revisão prévia dele. Valores em [`config/limite_tonica.yaml`](../config/limite_tonica.yaml).

## Pergunta

A entrada tônica é um valor constante somado à entrada dos PFN, ou de todos os neurônios, para que a rede não se cale. Na calibração, cada rede escolhe a fração dessa
entrada entre 0 e 1. Com fração 1, ela compensa a entrada externa mais negativa entre os PFN. Muitas redes pararam em 1, o maior valor oferecido:

| Redes com fração 1 no resultado publicado | Hemibrain | Male CNS v0.9 | FlyWire |
|---|---:|---:|---:|
| Controles, objetivo original | 514/800 | 484/800 | 33/800 |
| D, objetivo original | não (0,75) | não (0,75) | **sim** |
| D, objetivos equilibrado e relativo | **sim** | **sim** | não avaliado |
| Redes angulares | 200/200 | 102/200 | não avaliado |

O melhor valor dessas redes pode estar acima de 1. Se for assim, a comparação pode ter favorecido D no Hemibrain e no Male CNS e prejudicado D no FlyWire.
**As conclusões se mantêm quando a grade continua além de 1?**

## Desenho

- **Opções de entrada:** as nove originais mais as frações 1,5, 3 e 6, nos dois alvos. São 15.
- **Teto:** a escolha é refeita só com as frações até 1, 1,5, 3 ou 6. O teto 1 é a grade original. O teto 6 decide. Os outros dois são relato.
- **O que não muda:** redes e sementes, 80 sementes de calibração, ajuste, custos, regra de empate, regra do ponto de operação, leitura de 12 parâmetros e grades de
  avaliação. O código publicado é importado sem alteração e conferido por SHA-256.

| Grupo | Redes | Objetivos |
|---|---|---|
| `principal` | D, 1.600 controles (sementes 17101–17300) e quatro uniformes, Hemibrain e Male CNS | original, equilibrado, relativo |
| `angular` | 400 redes angulares e 400 de referência (23001–23400), nos mesmos conjuntos | original |
| `flywire` | D e 800 controles (19001–19200) | original |

## Regras de decisão

1. Valem as regras já registradas de cada grupo, aplicadas ao teto 6: margem de 1 p.p., IC de 95%, Holm e conjunção entre animais.
2. Uma comparação é **mantida** se a classe com teto 6 é a do teto 1. Toda mudança de classe é relatada, a favor ou contra D.
3. A mudança do ganho entre os tetos 1 e 6 é pareada por rede, com a classificação de ±1 p.p. da calibração direcional.
4. A grade nova é **suficiente** se, em toda família, a mediana da queda do custo de seleção entre os tetos 3 e 6 for menor que 1%.
5. Se o teto 1 não reproduzir os resultados publicados, rede a rede, com diferença relativa de até 10⁻⁶, não há decisão.

## O que já foi visto

- Todos os resultados publicados, a frequência da fração 1 por família e os erros das redes que a escolheram.
- Um piloto com 30 redes de sementes de custo (17061–17063 e 24901–24903), sem D. Vi o tempo e o custo de seleção, que usa amostras de calibração, para frações até 6.
  A queda do custo acima de 1 foi pequena e quase parou depois de 3. Escolhi as frações novas depois disso.

## Fora do alcance

Não repito as missões simuladas, as faixas angulares de 15°, 60° e 30° deslocada, as leituras com outras fases nem as redes A e B. A tem fração 1 na grade original, com erro
próximo de zero. B tem fração 0,75.

## Execução

`python src/camada2/limite_tonica.py executar` e depois `decidir`, no MacBook Air M4, com oito processos de um fio. A execução recusa protocolo ou módulo fora de commit.

## Adendo de 01/01/2027: a rede que não reproduziu o publicado

**Posterior à falha da conferência e anterior à leitura de qualquer erro com fração acima de 1.** O texto acima não mudou. Valores em
[`config/limite_tonica_adendo.yaml`](../config/limite_tonica_adendo.yaml).

A execução foi transferida do Mac para um Linux (i5-4440, quatro processos) antes de qualquer resultado ser visto. O teto 1 reproduziu 6.418 das 6.419 comparações. A exceção é um
controle do FlyWire (religação por graus, semente 19165), com erro multidirecional de 81,99% contra 79,82% no publicado. A busca do ponto de operação dessa rede muda de
solução com uma alteração no último bit do ganho inicial. O Mac e o Linux dão o mesmo valor, e o publicado veio da nuvem. Pela regra 5, não houve decisão.

Regras acrescentadas, com aprovação de Fabio:

1. **Grupos `principal` e `angular`:** valem as regras originais. Todas as redes deles reproduziram o publicado, e nenhuma conta deles usa a exceção.
2. **Grupo `flywire`:** cada comparação é decidida duas vezes. A exceção recebe, nos tetos acima de 1, o menor erro possível (0) ou um erro maior que qualquer outro. No teto 1, vale
   o valor publicado. Se as duas classes coincidem, a decisão vale. Se diferem, a comparação fica inconclusiva por falta de reprodução.

Já vistos: a conferência do teto 1, a tabela do custo de seleção por família (`tabela_limite.csv`) e os erros da rede 19165 no teto 1. Limitação: a sensibilidade ao arredondamento só
foi conferida no teto 1. Outras redes podem ter buscas igualmente sensíveis nas frações novas.
