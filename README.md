# A fiação sináptica da *Drosophila* como atalho para estimar o vetor de velocidade sem treinar os pesos

Código, dados processados, protocolos e resultados do artigo de Fábio H. P. Guimarães (PPGI/UFRJ), com o
[material suplementar](artigo/suplemento.pdf).

O artigo pergunta se a conectividade medida entre os neurônios PFNd, PFNv e hΔB do complexo central permite estimar o vetor de
velocidade com menor erro do que redes reorganizadas, ajustando só a entrada e a leitura, sem treinar os pesos individuais.

## Onde está cada coisa

| Pasta | Conteúdo |
|---|---|
| [`artigo/`](artigo/) | Material suplementar, figuras e tabelas recalculadas |
| [`protocolos_congelados/`](protocolos_congelados/) | Protocolos com o conteúdo exato do momento do registro. Datas e somas SHA-256 em [`REGISTRO.md`](REGISTRO.md) |
| [`docs/`](docs/) | Relatórios completos do estudo principal e da extensão, [errata](docs/generalizacao_soma_errata.md) e [comparação FlyWire × Hemibrain](docs/separacao_flywire_hemibrain.md) |
| [`resultados/interface_fiacao/final/`](resultados/interface_fiacao/final/) | Avaliação confirmatória: erros por rede, decisões e tabelas |
| [`resultados/interface_fiacao/`](resultados/interface_fiacao/) | Etapa exploratória, com a avaliação das redes A e B em `etapa2_leituras.csv` |
| [`resultados/generalizacao_soma/`](resultados/generalizacao_soma/) | Extensão: perturbações, intervenções, leituras alternativas e FlyWire |
| [`data/processed/`](data/processed/) | Neurônios, conexões e fases anatômicas dos três conectomas |
| [`src/`](src/), [`config/`](config/), [`tests/`](tests/) | Código, parâmetros e testes |

## Reproduzir

Com Python 3.12 ou mais recente:

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python scripts/tabelas_artigo.py                  # tabelas do artigo e Tabela S3, a partir dos dados arquivados
python scripts/figuras_artigo.py                  # Figuras 2 e 3
python scripts/verificar_amostra.py --processos 4 # refaz 10 redes desde as contagens e compara (cerca de 1 min)
python -m pytest -q tests                         # testes (cerca de 1 min)

python scripts/baixar_morfologia_hemibrain.py     # lê 2 GB das fontes públicas e guarda 44 MB
python scripts/figura_fases_3d.py                 # Figura 1
```

A avaliação completa do estudo principal levou 4 h 23 min no estágio de regime, com quatro processos em um i5-4440. O comando está em
[`docs/interface_fiacao_final.md`](docs/interface_fiacao_final.md#reproduzir).

## Nomes usados nos dados

| Nos arquivos | No artigo |
|---|---|
| `medida`, nível `D` | Rede D, com a conectividade medida |
| Níveis `A` e `B` | Redes A (oito colunas ideais) e B (pesos idealizados por fase) |
| `pesos_embaralhados`, `religado_graus`, `embaralhado_blocos`, `religado_blocos` | Embaralhamento global, religação por graus, embaralhamento em blocos e religação em blocos |
| `uniforme_global`, `uniforme_blocos` | Controles uniformes |
| `erro_cruzeiro`, `erro_geral` | Erro em voo frontal e na grade multidirecional, em % da distância (m por 100 m) |
| Leitura `L3`, decodificador `linear_otimo` | Leitura anatômica e decodificador livre |
| `comparacao = B` | Recalibração individual de cada rede, **sem relação com a rede B** |
| `P1`, `P2` | Análises de vantagem e de estabilidade sob perturbação das contagens |

## O que este repositório não inclui

O desenvolvimento ocorreu em um repositório privado mais amplo. Aqui está a parte usada no artigo, correspondente ao commit `1a0656d`
daquele repositório. Por isso:

- Os documentos em `docs/` foram mantidos como estavam. Eles citam commits, pull requests e alguns arquivos do repositório privado que não
  estão aqui, e tratam também de simulações de retorno que ficaram fora do artigo.
- `config/h3.yaml` contém só o trecho lido pelo código. O restante descreve um estudo posterior. Um teste que compara o arquivo inteiro é pulado.
- A execução final completa confere as somas SHA-256 do código e recusa rodar quando algo mudou. No caso da extensão, isso já ocorre desde a
  errata. Para uma conferência rápida, use `scripts/verificar_amostra.py`.
- Os ensaios dinâmicos A1 e B1 de `docs/separacao_flywire_hemibrain.md` não têm os resultados completos aqui.

## Fontes dos dados e atribuição

Os dados em `data/` e parte de `resultados/` derivam de conectomas públicos. Ao reutilizá-los, cite as fontes originais e siga as licenças delas:

- **Hemibrain v1.2** (CC BY): Scheffer et al. 2020, *eLife* 9:e57443.
- **Male CNS v0.9** (FlyEM/Janelia): Berg et al. 2026.
- **FlyWire v783**: Dorkenwald et al. 2024, *Nature* 634:124; tipos celulares de Schlegel et al. 2024, *Nature* 634:139; sinapses de Buhmann et al. 2021.

## Licenças

| Conteúdo | Licença |
|---|---|
| Código e configurações: `src/`, `scripts/`, `tests/`, `config/` | [MIT](LICENSE) |
| Textos, figuras e resultados: `artigo/`, `docs/`, `protocolos_congelados/`, `resultados/`, `README.md` e `REGISTRO.md` | [CC BY 4.0](LICENSE-CC-BY-4.0.txt) |
| Dados derivados dos conectomas: `data/` | Licenças das fontes originais, acima. A contribuição do autor está sob CC BY 4.0 |

As licenças do autor não alteram os direitos sobre o material de terceiros. Isso vale também para os trechos dos conectomas reproduzidos em
`resultados/`.

## Versões

- **v1.1:** acrescenta as licenças. Dados, código e resultados são os mesmos da v1.0.
- **v1.0:** primeira publicação.
