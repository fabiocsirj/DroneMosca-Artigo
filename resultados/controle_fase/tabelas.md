# Tabelas do controle angular

Geradas por `scripts/controle_fase_tabelas.py`. Erros em % da distância; diferenças em p.p.; IC de 95%.

## Conferências

- cobertura_completa: True
- D_reproduz_publicado: True
- metricas_finitas: True
- fiacoes_distintas_por_familia: True
- nenhuma_igual_a_D: True

## Decisões (Q1 a Q4)

| Métrica | Conjunto | D | Mediana angular | Mediana referência | Q1: angular − D [IC] | p Holm | Q2: referência − D [IC] | p Holm | Q3: referência − angular [IC] | Q4: fração [IC] | Leitura |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| erro_cruzeiro | Hemibrain | 2,31 | 5,7 | 26,3 | 3,4 [3,2; 3,6] (superior) | 0,010 | 24,0 [20,1; 28,4] (superior) | 0,010 | 20,6 [16,7; 24,9] (superior) | 0,86 [0,83; 0,88] | explica_parte |
| erro_cruzeiro | Male CNS | 2,72 | 5,0 | 27,2 | 2,3 [2,1; 2,5] (superior) | 0,040 | 24,5 [20,7; 29,9] (superior) | 0,010 | 22,2 [18,5; 27,7] (superior) | 0,91 [0,89; 0,92] | explica_parte |
| erro_cruzeiro | **geral** | | | | superior | | superior | | superior | | **explica_parte** |
| erro_geral | Hemibrain | 21,10 | 24,0 | 132,8 | 2,9 [2,5; 3,5] (nao_inferior) | 0,214 | 111,7 [99,9; 121,4] (superior) | 0,010 | 108,7 [96,8; 118,6] (superior) | 0,97 [0,97; 0,98] | inconclusiva |
| erro_geral | Male CNS | 13,56 | 22,9 | 139,1 | 9,3 [8,1; 10,4] (superior) | 0,015 | 125,6 [116,3; 131,5] (superior) | 0,010 | 116,3 [106,9; 122,3] (superior) | 0,93 [0,92; 0,94] | explica_parte |
| erro_geral | **geral** | | | | nao_inferior | | superior | | superior | | **difere_entre_conjuntos** |

## Sensibilidade (relato)

| Métrica | Conjunto | Família | Mediana | Família − D [IC] | Referência − família [IC] | Fração [IC] |
|---|---|---|---:|---:|---:|---:|
| erro_cruzeiro | Hemibrain | 15° | 3,0 | 0,7 [0,5; 0,8] | 23,3 [19,4; 27,6] | 0,97 [0,96; 0,98] |
| erro_cruzeiro | Male CNS | 15° | 2,9 | 0,2 [0,0; 0,3] | 24,3 [20,6; 29,8] | 0,99 [0,99; 1,00] |
| erro_cruzeiro | Hemibrain | 60° | 3,4 | 1,0 [0,8; 1,1] | 22,9 [19,1; 27,3] | 0,96 [0,95; 0,97] |
| erro_cruzeiro | Male CNS | 60° | 5,9 | 3,2 [2,8; 3,4] | 21,3 [17,6; 26,9] | 0,87 [0,84; 0,90] |
| erro_cruzeiro | Hemibrain | 30° deslocada | 2,3 | -0,0 [-0,1; 0,2] | 24,0 [20,1; 28,3] | 1,00 [0,99; 1,01] |
| erro_cruzeiro | Male CNS | 30° deslocada | 3,9 | 1,2 [1,0; 1,4] | 23,3 [19,6; 28,8] | 0,95 [0,94; 0,96] |
| erro_geral | Hemibrain | 15° | 25,7 | 4,6 [3,9; 5,5] | 107,1 [95,1; 117,0] | 0,96 [0,95; 0,97] |
| erro_geral | Male CNS | 15° | 20,1 | 6,5 [6,0; 6,8] | 119,1 [109,6; 125,0] | 0,95 [0,94; 0,95] |
| erro_geral | Hemibrain | 60° | 24,6 | 3,5 [3,1; 4,3] | 108,1 [96,1; 118,0] | 0,97 [0,96; 0,97] |
| erro_geral | Male CNS | 60° | 22,4 | 8,9 [8,0; 9,9] | 116,7 [107,3; 122,6] | 0,93 [0,92; 0,94] |
| erro_geral | Hemibrain | 30° deslocada | 26,8 | 5,7 [5,3; 6,3] | 106,0 [94,0; 115,8] | 0,95 [0,94; 0,95] |
| erro_geral | Male CNS | 30° deslocada | 23,2 | 9,7 [8,9; 10,8] | 115,9 [106,4; 121,8] | 0,92 [0,91; 0,93] |

## Estratos e preservação do perfil angular

| Conjunto | Família | Estratos | Unitários | Arestas permutáveis | Alteradas, esperado | Alteradas, observado (mediana) | Sinapses deslocadas | Correlação do perfil a 10° | |H1| PFNd / D | |H2| PFNd / D | |H1| PFNv / D | CV do total por hΔB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hemibrain | D | – | – | – | – | 0 | 0 | 1 | 1 | 1 | 1 | 0,036 |
| Hemibrain | Angular 30° | 31 | 4 | 99,1% | 91,3% | 91,3% | 27,3% | 0,952 | 0,98 | 0,95 | 0,99 | 0,168 |
| Hemibrain | Referência | 4 | 0 | 100,0% | 97,8% | 97,8% | 39,6% | 0,847 | 0,27 | 0,75 | 0,96 | 0,185 |
| Hemibrain | 15° | 52 | 3 | 99,3% | 86,5% | 86,3% | 23,5% | 0,985 | 1,00 | 0,99 | 1,00 | 0,132 |
| Hemibrain | 60° | 18 | 0 | 100,0% | 94,2% | 94,4% | 30,6% | 0,941 | 0,97 | 0,92 | 0,99 | 0,175 |
| Hemibrain | 30° deslocada | 30 | 4 | 99,1% | 91,4% | 91,6% | 27,7% | 0,962 | 1,00 | 0,95 | 0,99 | 0,174 |
| Male CNS | D | – | – | – | – | 0 | 0 | 1 | 1 | 1 | 1 | 0,029 |
| Male CNS | Angular 30° | 33 | 3 | 99,4% | 91,6% | 91,5% | 30,1% | 0,950 | 0,99 | 0,96 | 0,99 | 0,215 |
| Male CNS | Referência | 4 | 0 | 100,0% | 98,1% | 98,1% | 41,7% | 0,838 | 0,26 | 0,73 | 0,94 | 0,238 |
| Male CNS | 15° | 60 | 9 | 98,1% | 86,1% | 86,3% | 26,4% | 0,982 | 1,00 | 0,99 | 1,00 | 0,157 |
| Male CNS | 60° | 18 | 0 | 100,0% | 94,8% | 94,9% | 33,1% | 0,926 | 0,92 | 0,89 | 0,99 | 0,219 |
| Male CNS | 30° deslocada | 32 | 2 | 99,1% | 91,5% | 91,7% | 29,5% | 0,959 | 0,98 | 0,95 | 0,99 | 0,177 |

## Medianas das métricas de relato

| Conjunto | Família | angulo_cruzeiro | magnitude_cruzeiro | angulo_geral | magnitude_geral | erro_frente | erro_obliquo | erro_lateral | erro_obliquo_tras | erro_tras | calibrou | sem folga |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hemibrain | D | 1,03 | 1,00 | 7,39 | 0,84 | 2,79 | 14,62 | 26,41 | 27,91 | 27,46 | 1/1 | 0 |
| Hemibrain | Angular 30° | 2,12 | 1,00 | 8,88 | 0,86 | 5,76 | 21,93 | 30,57 | 27,00 | 23,94 | 200/200 | 0 |
| Hemibrain | Referência | 9,30 | 0,82 | 45,02 | 1,60 | 26,90 | 87,84 | 145,83 | 167,89 | 161,37 | 200/200 | 0 |
| Hemibrain | 15° | 1,08 | 1,00 | 10,53 | 0,88 | 3,22 | 21,47 | 32,48 | 31,39 | 28,88 | 200/200 | 0 |
| Hemibrain | 60° | 1,19 | 1,00 | 9,53 | 0,87 | 3,67 | 19,82 | 30,51 | 30,58 | 29,62 | 200/200 | 0 |
| Hemibrain | 30° deslocada | 0,84 | 1,00 | 10,47 | 0,84 | 2,63 | 22,36 | 34,06 | 32,93 | 30,90 | 200/200 | 0 |
| Male CNS | D | 0,86 | 1,00 | 4,86 | 0,92 | 3,64 | 11,16 | 15,26 | 16,30 | 18,72 | 1/1 | 0 |
| Male CNS | Angular 30° | 1,80 | 1,00 | 8,91 | 0,94 | 5,24 | 19,95 | 27,01 | 26,81 | 25,72 | 200/200 | 0 |
| Male CNS | Referência | 9,20 | 0,82 | 42,92 | 1,65 | 27,49 | 96,06 | 150,63 | 179,26 | 157,75 | 200/200 | 0 |
| Male CNS | 15° | 1,02 | 1,00 | 7,69 | 0,94 | 3,08 | 16,07 | 22,38 | 24,47 | 27,09 | 200/200 | 0 |
| Male CNS | 60° | 1,86 | 1,00 | 8,69 | 0,95 | 5,96 | 19,47 | 25,01 | 25,93 | 26,62 | 200/200 | 0 |
| Male CNS | 30° deslocada | 1,34 | 1,00 | 9,23 | 0,91 | 4,01 | 21,72 | 27,11 | 26,70 | 27,85 | 200/200 | 0 |
