# Calibração e viés do cruzeiro frontal: protocolo (experimento 2.2 do artigo 1, 30/12/2026)

**Sensibilidade adicional, posterior à [avaliação confirmatória](interface_fiacao_final.md) de 26/12/2026.** Não altera o protocolo, os dados nem as
decisões dela. As regras abaixo foram registradas em commit antes de calcular qualquer erro com os objetivos novos. Valores em
[`config/calibracao_direcional.yaml`](../config/calibracao_direcional.yaml).

## Pergunta

A calibração original prioriza o voo frontal. A vantagem da rede medida (D) sobre os controles na grade multidirecional depende dessa prioridade?

O viés aparece em dois passos, que não devem ser confundidos:

| Passo | O que faz | Prioridade do cruzeiro frontal |
|---|---|---|
| **Ajuste** dos 12 coeficientes | mínimos quadrados com pesos T²/n | cada amostra frontal pesa 30,9 vezes uma de manobra; por grupo, 88,5% contra 11,5% |
| **Seleção** entre 9 opções de entrada | J = T_f · erro médio frontal + T_m · erro médio em manobra | por grupo, 73,5% contra 26,5% (T_f = 166,7 s e T_m = 60 s) |

## Objetivos comparados

Em cada um, o ajuste e a seleção usam a mesma prioridade. No `equilibrado` e no `relativo`, usam exatamente o mesmo custo. O `missao` mantém a diferença
do original: quadrados no ajuste e normas na seleção.

| Objetivo | Custo | Peso das amostras |
|---|---|---|
| `missao` | o original, com as funções congeladas | o original |
| `equilibrado` | média de \|e\|², em m²/s² | 12 direções de movimento e o repouso com o mesmo total, 1/13 cada |
| `relativo` | média de \|e\| / max(\|v\|, v₀) | os mesmos do `equilibrado` |

e é o erro vetorial da velocidade em m/s. De `missao` para `equilibrado` mudam os pesos. De `equilibrado` para `relativo` muda só o custo.

- **Direção de movimento** é o ângulo no corpo, em setores de 30° centrados em 0°, 30°, …, 330°. As amostras de cruzeiro entram no setor frontal, junto com
  as manobras dessa direção. Todos os setores têm de 5 a 17 manobras em cada metade das sementes.
- **O `relativo` não é mínimos quadrados relativos.** Ele minimiza a média das normas, a mesma forma do erro do artigo. O problema é convexo, sem solução
  fechada. Resolvo por Newton com suavização decrescente, e a lacuna dual certifica a distância ao ótimo.
- **Compatível com a avaliação, sem ser igual a ela.** Aplicado aos pontos da grade, o custo `relativo` sem repouso é o erro multidirecional do artigo, e um
  teste confere isso. A calibração, porém, usa as amostras sorteadas de sempre. Nenhum ponto nem alvo da grade entra nela.

### Repouso e velocidades quase nulas

- **v₀ = 3 m/s**, a menor rapidez da grade do artigo. Abaixo disso o denominador fica em 3 m/s. São 29 ou 30 das 120 manobras em movimento de cada metade.
- **Repouso** (\|v\| = 0 exato, 40 amostras por metade) não tem direção. Forma um grupo próprio, com o peso de uma direção. No `relativo`, conta como \|e\|/v₀.
- A grade do artigo não inclui repouso. Por isso relato a leitura em repouso à parte e testo a exclusão desse grupo.

### Empate na seleção

A regra original aceita até 1 m acima do menor J e escolhe a fração tônica mais perto de 0,5 e depois a tônica em todos os neurônios. Mantenho a regra e converto
1 m pelo tempo total de J (226,7 s): 0,0044 m/s no `equilibrado`, aplicado à raiz do erro quadrático médio, e 0,037% no `relativo`.

## O que fica fixo

- **Redes:** D, as mesmas 1.600 fiações finais (sementes 17101–17300, quatro famílias de 200 por animal) e os quatro controles uniformes. Hemibrain v1.2 e Male CNS v0.9.
- **Orçamento:** 40 sementes para o ajuste (15001–15040) e 40 para a seleção (15041–15080), cinco amostras por semente, as mesmas nove opções.
- **Circuito:** a regra do ponto de operação, que não olha erro, e a leitura anatômica de 12 parâmetros.
- **Avaliação:** as duas grades originais, comuns a todas as redes e objetivos.
- **Código:** as funções congeladas são importadas sem mudança, e a execução confere o sha256 delas e dos resultados originais.

A calibração (fase 1) grava as interfaces em disco. A avaliação (fase 2) só as lê. As grades não são acessíveis à fase 1, e um teste confere isso.

## Regras de decisão

**Métrica principal:** erro na grade multidirecional. **Secundária:** erro em cruzeiro frontal.

1. **Dentro de cada objetivo, a regra original:** ganho = mediana dos controles − D, IC95% com 10 mil reamostragens de redes, k = controles com erro até o de D,
   p = (1 + k)/(1 + n) e Holm entre as quatro famílias por animal e métrica. "Superior" exige IC acima de 1 p.p. e p de Holm ≤ 0,05, nos dois animais.
2. **A vantagem persiste** se D for superior nas quatro famílias, é **parcial** em uma a três e **não persiste** em nenhuma.
3. **Mudança do ganho contra `missao`,** pareada por rede: cada reamostragem usa as mesmas redes nos dois objetivos. **Diminui** se o IC95% ficar todo abaixo de
   −1 p.p., **aumenta** se todo acima de +1, **equivalente** se dentro de ±1. O resto é inconclusivo. A classe conjunta exige a mesma nos dois animais.
4. A mudança é decomposta na da mediana dos controles e na de D. Um ganho menor pode vir de controles melhores ou de D pior.

Não há correção entre os três objetivos nem entre métricas. Rede sem opção utilizável recebe erro 100, como no original.

**Conferências obrigatórias; se uma falhar, não há decisão:** cobertura de 1.606 redes nos objetivos, mesmas fiações, opção escolhida e erros do original
reproduzidos rede a rede (diferença relativa ≤ 10⁻⁶), lacuna dual ≤ 10⁻⁶ e mínimos quadrados resolvidos.

## Sensibilidades (relato, sem decisão)

Seleção sem empate, nos três objetivos. Nos dois novos, repouso fora e oito setores de 45°. No `relativo`, v₀ de 1,5 e 6 m/s e média simples das 200 amostras.

## O que já é conhecido e previsões

Conheço todos os resultados da avaliação original, inclusive os erros por direção e o ganho multidirecional menor (27 a 55 p.p.) com o decodificador livre. Das
amostras de calibração, vi só as contagens por setor e a distribuição de rapidez. Nenhum erro foi calculado com os objetivos novos. Previsões:

- **Multidirecional:** o ganho diminui muito, porque a leitura dos controles deixa de extrapolar mal e volta para perto ou abaixo de 100%. D continua superior nas quatro famílias.
- **Frontal:** o erro de D aumenta, porque os 12 coeficientes deixam de se concentrar nesse caso. Não tenho previsão firme para a superioridade.

## Diferenças de desenho em relação ao original

- Não refaço missões, decodificador livre, ruído nem a comparação "interface de D fixa". Os modelos A e B não entram.
- O original permitia escolher só entre opções que atingem a folga, como relato. Aqui esse relato não se repete.
- A tolerância de empate dos objetivos novos é uma conversão minha. A seleção sem empate mostra quanto ela pesa.

## Execução

Tempo medido nesta máquina (Ubuntu 24.04, i5-4440, 4 processos, um fio cada) com 32 redes de custo, sementes 17061–17064, sem ler nem gravar erros
([`custo.json`](../resultados/calibracao_direcional/custo.json)):

| Fase | Por rede, CPU: média (mín. a máx.) | 1.606 redes, 4 processos |
|---|---:|---:|
| 1. Calibração, 9 opções e 13 variantes de custo | 17,6 s (7,8 a 67,9) | cerca de 2,0 h |
| 2. Avaliação nas grades | 5,1 s (1,8 a 9,9) | cerca de 0,6 h |

A cauda é longa, porque algumas redes embaralhadas exigem bissecção. Espero de 2,5 a 3,5 h ao todo. Cada rede é gravada ao terminar, e uma interrupção perde
só as redes em andamento. As conferências vêm antes das decisões. A fase 1 é enviada ao GitHub antes da fase 2.

```bash
export OMP_NUM_THREADS=1
python src/camada2/calibracao_direcional.py calibrar --processos 4
python src/camada2/calibracao_direcional.py avaliar  --processos 4
python src/camada2/calibracao_direcional.py decidir
```
