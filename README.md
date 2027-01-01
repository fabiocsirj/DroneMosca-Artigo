# O conectoma de *Drosophila* como atalho para estimar a velocidade

Código, dados processados, protocolos e resultados do artigo de Fábio H. P. Guimarães (PPGI/UFRJ), com o
[material suplementar](artigo/suplemento.pdf).

O artigo pergunta se a conectividade medida entre os neurônios PFNd, PFNv e hΔB do complexo central permite estimar o vetor de
velocidade com menor erro do que redes reorganizadas, ajustando só a entrada e a leitura, sem treinar os pesos individuais.

## Onde está cada coisa

| Pasta | Conteúdo |
|---|---|
| [`artigo/`](artigo/) | Material suplementar, figuras e tabelas recalculadas, com a numeração do artigo. A Figura 1 é um diagrama em TikZ |
| [`protocolos_congelados/`](protocolos_congelados/) | Protocolos com o conteúdo exato do momento do registro. Datas e somas SHA-256 em [`REGISTRO.md`](REGISTRO.md) |
| [`docs/`](docs/) | Relatórios completos do estudo principal, da extensão e das três análises complementares, [errata](docs/generalizacao_soma_errata.md) e [comparação FlyWire × Hemibrain](docs/separacao_flywire_hemibrain.md) |
| [`resultados/interface_fiacao/final/`](resultados/interface_fiacao/final/) | Avaliação confirmatória: erros por rede, decisões e tabelas |
| [`resultados/interface_fiacao/`](resultados/interface_fiacao/) | Etapa exploratória, com a avaliação das redes A e B em `etapa2_leituras.csv` |
| [`resultados/generalizacao_soma/`](resultados/generalizacao_soma/) | Extensão: perturbações, intervenções, leituras alternativas e FlyWire |
| [`resultados/calibracao_direcional/`](resultados/calibracao_direcional/) | Objetivos de calibração alternativos (Tabela 7, seção S9): interfaces calibradas, erros por rede e decisões. [Relatório](docs/calibracao_direcional_resultados.md) |
| [`resultados/controle_fase/`](resultados/controle_fase/) | Controle angular das contagens (Tabela 8, seção S10): estratos, erros por rede e decisões. [Relatório](docs/controle_fase_resultados.md) |
| [`resultados/limite_tonica/`](resultados/limite_tonica/) | Limite da fração tônica na calibração (Tabela 9, seção S11): interfaces, erros por rede e decisões. A decisão está em `decisao_adendo.json`, e `decisao.json` registra a execução original, que parou na conferência. [Relatório](docs/limite_tonica_resultados.md) |
| [`data/processed/`](data/processed/) | Neurônios, conexões e fases anatômicas dos três conectomas |
| [`src/`](src/), [`config/`](config/), [`tests/`](tests/) | Código, parâmetros e testes |

## Reproduzir

Com Python 3.12 ou mais recente:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python scripts/tabelas_artigo.py                  # Tabelas 2 a 9 e S3, a partir dos dados arquivados
python scripts/figuras_artigo.py                  # Figuras 3 a 5
python scripts/verificar_amostra.py --processos 4 # refaz 10 redes desde as contagens e compara (cerca de 1 min)
python -m pytest -q tests                         # testes (cerca de 2 min)

python scripts/baixar_morfologia_hemibrain.py     # lê 2 GB das fontes públicas e guarda 44 MB
python scripts/figura_fases_3d.py                 # Figura 2
```

A avaliação completa do estudo principal levou 4 h 23 min no estágio de regime, com quatro processos em um i5-4440. O comando está em
[`docs/interface_fiacao_final.md`](docs/interface_fiacao_final.md#reproduzir).

As Tabelas 7, 8 e 9 vêm de `resultados/calibracao_direcional/`, `resultados/controle_fase/` e `resultados/limite_tonica/` e são gravadas em
`artigo/tabelas/`, nos arquivos `tabela7_calibracao.csv`, `tabela8_controle_angular.csv` e `tabela9_limite_tonica.csv`. Como na Tabela 3, o roteiro recalcula os valores
pontuais a partir dos erros por rede, confere-os com as decisões registradas e lê dessas decisões os IC95%, os valores-p de Holm e as
classes, que dependem de reamostragens já feitas. Os testes de [`tests/test_tabelas_artigo.py`](tests/test_tabelas_artigo.py) conferem
os CSVs, alguns valores citados no suplemento e que as tabelas anteriores não mudaram. As simulações das três análises levaram 3 h 28 min,
28 min e 12 h 02 min e não foram repetidas nesta versão. Os comandos estão nos relatórios. Antes de executar, o código confere as somas SHA-256 do
código e das entradas herdadas.

### Compilar o suplemento

O suplemento usa o modelo da SBC (`sbc-template.sty`, que carrega `caption2.sty`), que não está neste repositório. Com esses dois arquivos
no `TEXINPUTS` e uma distribuição TeX Live com `latexmk`, `babel` (português), `amsmath`, `booktabs` e `array`:

```bash
cd artigo && latexmk -pdf -interaction=nonstopmode -halt-on-error suplemento.tex
```

## Nomes usados nos dados

| Nos arquivos | No artigo |
|---|---|
| `medida`, nível `D` | Rede D, com a conectividade medida |
| Níveis `A` e `B` | Redes A (oito colunas ideais) e B (pesos idealizados por fase) |
| `pesos_embaralhados`, `religado_graus`, `embaralhado_blocos`, `religado_blocos` | Embaralhamento global, religação por graus, embaralhamento em blocos e religação em blocos |
| `uniforme_global`, `uniforme_blocos` | Controles uniformes |
| `erro_cruzeiro`, `erro_geral` | Erro em voo frontal e na grade multidirecional, em % da distância (m por 100 m) |
| Leitura `L3`, decodificador `linear_otimo` | Leitura anatômica e decodificador livre |
| Leituras `LW` e `LF` | Leituras com a fase das conexões e com a fase da atividade (seção S7 do suplemento) |
| `comparacao = B` | Recalibração individual de cada rede, **sem relação com a rede B** |
| `P1`, `P2` | Análises de vantagem e de estabilidade sob perturbação das contagens |
| Objetivos `missao`, `equilibrado`, `relativo` | Calibração original e objetivos alternativos (seção S9). Os demais objetivos de `tabela_contrastes.csv` são variantes de sensibilidade |
| `teto` (1, 1,5, 3 e 6) | Maior fração tônica disponível na calibração (seção S11). O teto 1 é a calibração original, e o teto 6 decide |
| `cenario` (`melhor` e `pior`) | Os dois extremos atribuídos à rede do FlyWire que não reproduziu o erro publicado (seção S11) |
| Famílias `angular`, `referencia`, `w15`, `w60`, `w30_deslocada` | Controle angular de 30°, referência sem faixas e variantes de 15°, 60° e 30° deslocada (seção S10) |

## O que este repositório não inclui

O desenvolvimento ocorreu em um repositório privado mais amplo. Aqui está a parte usada no artigo, correspondente ao commit `1a0656d`
daquele repositório até a v1.4. A v1.5 acrescenta os arquivos das análises do objetivo de calibração e do controle angular no estado do commit `14ca390`, e a v1.6,
os da análise do limite da fração tônica no estado do commit `67ba604`. Por isso:

- Os documentos em `docs/` foram mantidos como estavam. Eles citam commits, pull requests e alguns arquivos do repositório privado que não
  estão aqui, e tratam também de simulações de retorno que ficaram fora do artigo. Os documentos e metadados das análises complementares
  também registram a plataforma de cada execução.
- `config/h3.yaml` contém só o trecho lido pelo código. O restante descreve um estudo posterior. Um teste que compara o arquivo inteiro é pulado.
- A execução final completa confere as somas SHA-256 do código e recusa rodar quando algo mudou. No caso da extensão, isso já ocorre desde a
  errata. Para uma conferência rápida, use `scripts/verificar_amostra.py`.
- Os ensaios dinâmicos A1 e B1 de `docs/separacao_flywire_hemibrain.md` não têm os resultados completos aqui.

## Errata

**[`docs/controle_fase_resultados.md`](docs/controle_fase_resultados.md), seção de sensibilidade.** O relatório diz que, na grade
multidirecional, o resíduo persistiu em todas as variantes “com limites inferiores acima de 2,5 p.p.”. O limite inferior do IC95% de Q1 na
análise principal do Hemibrain é 2,472 p.p. (`resultados/controle_fase/decisao.json`, Tabela 8 do artigo e Tabelas S11 e S12). O correto
é “acima de 2 p.p.”, como está no suplemento. O relatório original foi mantido sem alteração, e a classe e a leitura registradas não mudam.

## Limitações das análises complementares

- **As três** foram registradas depois de conhecidos os resultados da avaliação principal e não alteram o protocolo, os dados nem as
  decisões dela. O registro foi feito no repositório privado, sem registro público independente ([`REGISTRO.md`](REGISTRO.md)).
- **Objetivos de calibração (S9).** Usam só a leitura anatômica e as amostras de calibração originais, com 5 a 17 manobras por direção.
  Não refazem missões, ruído, decodificador livre nem as redes A e B.
- **Controle angular (S10).** Vale para as faixas testadas. A grade é estacionária, com sensores ideais. As redes foram calculadas em outra
  plataforma, em que D se reproduziu em 9 algarismos, e as famílias novas só são comparadas com D calculado nela.
- **Limite da fração tônica (S11).** Uma das 6.419 comparações não reproduziu o erro publicado, e a regra para tratá-la foi acrescentada depois
  dessa falha e antes do exame dos erros com as frações novas. A sensibilidade ao arredondamento só foi conferida com o limite original. Não
  repete as faixas angulares alternativas, o decodificador livre, as leituras com outras fases, as perturbações nem as redes A e B.
- Mais detalhes nas seções S9 a S11 do suplemento e nos relatórios.

## Fontes dos dados e atribuição

Os dados em `data/` e parte de `resultados/` derivam de conectomas públicos. Ao reutilizá-los, cite as fontes originais e siga as licenças delas:

- **Hemibrain v1.2** (CC BY): Scheffer et al. 2020, *eLife* 9:e57443.
- **Male CNS v0.9** ([CC BY 4.0](https://male-cns.janelia.org/download/)): Berg et al. 2026, *Cell* 189:5504.
- **FlyWire v783**, conexões ([CC BY 4.0](https://zenodo.org/records/10676866)): Dorkenwald et al. 2024, *Nature* 634:124; sinapses de Buhmann et al. 2021.
- **FlyWire v783**, anotações ([sem licença declarada](https://github.com/flyconnectome/flywire_annotations/tree/v3.2.0)): Schlegel et al. 2024, *Nature* 634:139.

### Pontos em aberto sobre as licenças

Consulta às fontes em 30/12/2026:

- **Anotações do FlyWire.** O repositório `flywire_annotations`, de onde vêm os tipos celulares e os demais atributos dos neurônios, não declara
  licença. Ele pede apenas a citação dos artigos. Antes de redistribuir as colunas derivadas dele, como as de
  `data/processed/cx_v783_lim5/neuronios.csv`, consulte os autores.
- **Versão do Male CNS.** A página oficial declara CC BY 4.0 para o conjunto Male CNS, mas hoje descreve os arquivos da v1.0. Não encontramos um
  aviso específico para a v0.9, usada aqui.

## Licenças

| Conteúdo | Licença |
|---|---|
| Código e configurações: `src/`, `scripts/`, `tests/`, `config/` | [MIT](LICENSE) |
| Textos, figuras e resultados: `artigo/`, `docs/`, `protocolos_congelados/`, `resultados/`, `README.md` e `REGISTRO.md` | [CC BY 4.0](LICENSE-CC-BY-4.0.txt) |
| Dados derivados dos conectomas: `data/` | Licenças das fontes originais, acima. A contribuição do autor está sob CC BY 4.0 |

As licenças do autor não alteram os direitos sobre o material de terceiros. Isso vale também para os trechos dos conectomas reproduzidos em
`resultados/`.

## Versões

- **v1.6:** acrescenta a análise do limite da fração tônica na calibração (Tabela 9, seção S11), com código, testes, protocolo e adendo
  congelados, relatório e resultados. Nenhuma classe de D mudou. No Hemibrain, o resíduo do controle angular na grade multidirecional caiu de
  2,9 para 1,2 p.p. `scripts/tabelas_artigo.py` passa a recalcular a Tabela 9. Um teste do controle angular passa a aceitar que a nova
  configuração cite as mesmas sementes. Os demais dados, códigos e resultados são os mesmos da v1.5.
- **v1.5:** acrescenta os resultados das duas análises complementares, objetivos de calibração alternativos (Tabela 7, seção S9) e
  controle angular das contagens (Tabela 8, seção S10), com código, testes, protocolos congelados e relatórios, sem repetir simulações.
  `scripts/tabelas_artigo.py` passa a recalcular as Tabelas 7 e 8. O suplemento inclui S9 e S10. Dados, código e resultados das seções
  S1 a S8 são os mesmos da v1.4.
- **v1.4:** o suplemento define a fase anatômica e apresenta os parâmetros do seu ajuste nos três conectomas (S8, Tabela S6). Dados,
  código e resultados são os mesmos da v1.3.
- **v1.3:** acompanha a revisão do artigo, com a nova numeração de figuras e tabelas e a Figura 5. Dados e resultados são os mesmos da v1.0.
- **v1.2:** novo título do artigo. O suplemento inclui a validação no FlyWire (S6) e as leituras com fases derivadas de cada rede (S7), e este
  README detalha as licenças das fontes. Dados, código e resultados são os mesmos da v1.0.
- **v1.1:** acrescenta as licenças. Dados, código e resultados são os mesmos da v1.0.
- **v1.0:** primeira publicação.
