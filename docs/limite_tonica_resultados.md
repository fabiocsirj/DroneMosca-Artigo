# Limite da fração tônica na calibração: resultados (artigo 1, 01/01/2027)

**Nenhuma conclusão do artigo mudou.** Com frações tônicas de até 6, D recebeu a mesma classe em todas as comparações. O efeito mais importante foi no controle angular do
Hemibrain: o resíduo na grade caiu de 2,9 para 1,2 p.p. As regras estão no [protocolo e no adendo](limite_tonica_protocolo.md).

## O que mudou e o que não mudou

| Medida (p.p.) | Animal | Grade, até 1 | Grade, até 6 | Cruzeiro, até 1 | Cruzeiro, até 6 |
|---|---|---:|---:|---:|---:|
| Ganho de D, objetivo original | Hemibrain | 94,7 a 118,2 | 94,6 a 114,6 | 16,2 a 25,2 | 14,7 a 25,2 |
| | Male CNS | 105,6 a 127,7 | 104,2 a 127,7 | 18,5 a 23,6 | 18,2 a 23,4 |
| Ganho de D, equilibrado | Hemibrain | 33,9 a 71,1 | 34,9 a 72,2 | 56,4 a 62,4 | 58,2 a 63,9 |
| | Male CNS | 39,1 a 76,8 | 39,4 a 77,3 | 62,1 a 66,2 | 61,9 a 66,0 |
| Ganho de D, relativo | Hemibrain | 31,8 a 71,3 | 33,3 a 73,2 | 54,9 a 67,4 | 55,9 a 68,0 |
| | Male CNS | 37,7 a 77,6 | 37,7 a 77,7 | 66,0 a 74,3 | 66,0 a 73,8 |
| Ganho de D, objetivo original | FlyWire | 93,4 a 107,6 | 92,8 a 107,6 | 6,1 a 15,8 | 6,1 a 15,8 |
| Resíduo do controle angular [IC95%] | Hemibrain | 2,9 [2,5 a 3,5] | **1,2 [0,5 a 2,0]** | 3,4 [3,2 a 3,6] | 3,5 [3,3 a 3,7] |
| | Male CNS | 9,3 [8,1 a 10,4] | 9,2 [7,9 a 10,3] | 2,3 [2,1 a 2,5] | 2,3 [2,2 a 2,6] |

- **Hemibrain, controle angular na grade:** 78 das 200 redes igualaram ou superaram D, ante 42. A fração preservada subiu de 97% para 99%. D segue não inferior, sem superioridade.
- **D:** manteve a fração 0,75 no objetivo original e 1 no FlyWire. Nos alternativos, o Hemibrain passou para 3, com erro na grade de 15,5% e 15,0% (antes, 16,5% nos dois).
- **Grade suficiente:** de 3 para 6, o custo de seleção caiu no máximo 0,8% na mediana de cada família.

## Redes no limite

Hemibrain e Male CNS, entre 200 por família e animal. No FlyWire, um só valor.

| Objetivo | Família | Fração 1 (original) | Mudaram | Fração 6 (ampliada) |
|---|---|---:|---:|---:|
| Original | Embaralhamento global | 90 e 93 | 79 e 61 | 21 e 7 |
| Original | Religação por graus | 137 e 140 | 96 e 88 | 14 e 14 |
| Original | Embaralhamento em blocos | 115 e 82 | 3 e 1 | 1 e 0 |
| Original | Religação em blocos | 172 e 169 | 27 e 17 | 9 e 3 |
| Equilibrado | Embaralhamento global | 104 e 85 | 69 e 35 | 6 e 2 |
| Equilibrado | Religação por graus | 84 e 62 | 45 e 29 | 9 e 7 |
| Equilibrado | Embaralhamento em blocos | 81 e 51 | 29 e 36 | 2 e 18 |
| Equilibrado | Religação em blocos | 121 e 118 | 51 e 60 | 28 e 31 |
| Relativo | Embaralhamento global | 86 e 71 | 64 e 23 | 3 e 1 |
| Relativo | Religação por graus | 70 e 74 | 32 e 20 | 10 e 9 |
| Relativo | Embaralhamento em blocos | 75 e 30 | 31 e 14 | 0 e 1 |
| Relativo | Religação em blocos | 116 e 112 | 68 e 64 | 39 e 36 |
| Original | Controle angular | 200 e 102 | 149 e 40 | 11 e 0 |
| Original | Referência | 107 e 72 | 1 e 0 | 0 e 0 |
| Original, FlyWire | Embaralhamento global | 5 | 4 | 0 |
| Original, FlyWire | Religação por graus | 9 | 5 | 1 |
| Original, FlyWire | Embaralhamento em blocos | 1 | 2 | 1 |
| Original, FlyWire | Religação em blocos | 18 | 14 | 3 |

## Reprodução e exceção

O teto 1 reproduziu 6.418 das 6.419 comparações. A exceção é um controle do FlyWire (religação por graus, semente 19165), sensível ao arredondamento. Mac e Linux dão 81,99% e o publicado,
da nuvem, 79,82%. O adendo atribui a ela os dois extremos de erro. As classes do FlyWire coincidem nos dois.

## Execução

Linux i5-4440, quatro processos, 12 h 02 min, Python 3.12.3, NumPy 2.5.5 e SciPy 1.18.1. O protocolo previa o Mac. A troca ocorreu antes de qualquer resultado ser visto. A decisão com o
adendo foi calculada no Mac, e um segundo cálculo, com outro código e outra semente de reamostragem, deu os mesmos ganhos e contagens.

Dados em [`resultados/limite_tonica/`](../resultados/limite_tonica/): `decisao.json` é a execução sem decisão, e `decisao_adendo.json`, a decisão com o adendo.

## Limitações

- A sensibilidade ao arredondamento só foi conferida no teto 1.
- Não foram repetidas as missões simuladas, as faixas angulares alternativas, o decodificador livre, as leituras com outras fases, as perturbações nem as redes A e B.
- O protocolo não teve revisão prévia de Fabio. O adendo teve a aprovação dele.
