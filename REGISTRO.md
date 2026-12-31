# Registro dos protocolos

Os protocolos foram registrados em um repositório privado, antes das respectivas avaliações finais. **Não houve registro público
independente**, e as datas abaixo são as dos commits originais. As cópias em `protocolos_congelados/` têm o conteúdo exato desses commits.

| Arquivo | Commit original | Data do commit | SHA-256 |
|---|---|---|---|
| [`protocolos_congelados/principal_466bded/interface_fiacao.yaml`](protocolos_congelados/principal_466bded/interface_fiacao.yaml) | `466bded6933ce25c555dd0d0e023e5a4bd4a8817` | 2026-12-25T19:04:43-03:00 | `6e1010f37a72160d59ed3f2ca33ba20c9458abe3bfe9045d33c6b59ac143aa9d` |
| [`protocolos_congelados/principal_466bded/interface_fiacao_prerregistro.md`](protocolos_congelados/principal_466bded/interface_fiacao_prerregistro.md) | `466bded6933ce25c555dd0d0e023e5a4bd4a8817` | 2026-12-25T19:04:43-03:00 | `a9cf7ea575d2a7e60d87b3e79c5cd66d685ae427602b53d4aa51a900a230af8f` |
| [`protocolos_congelados/extensao_0b3fd78/generalizacao_soma.yaml`](protocolos_congelados/extensao_0b3fd78/generalizacao_soma.yaml) | `0b3fd7819096fa9c1f276b1af47762437a76b763` | 2026-12-27T01:03:45Z | `ff8004a314e9faa07a116492a8c845e522aa490ef8c9153cedf89c1a15f44a5c` |
| [`protocolos_congelados/extensao_0b3fd78/generalizacao_soma_protocolo.md`](protocolos_congelados/extensao_0b3fd78/generalizacao_soma_protocolo.md) | `0b3fd7819096fa9c1f276b1af47762437a76b763` | 2026-12-27T01:03:45Z | `b47fcba689df788912309fbe60913214d5162fe9f0b52185f78cfe15df507665` |
| [`protocolos_congelados/calibracao_direcional_f993ddd/calibracao_direcional.yaml`](protocolos_congelados/calibracao_direcional_f993ddd/calibracao_direcional.yaml) | `f993ddd8b6965f3f49e82ef6c3d9e70bc4c4943c` | 2026-12-30T23:10:01-03:00 | `0163ed91518206d5453d798cd8f50bc159a86a88e2b4406d0ae6066964bc903d` |
| [`protocolos_congelados/calibracao_direcional_f993ddd/calibracao_direcional_protocolo.md`](protocolos_congelados/calibracao_direcional_f993ddd/calibracao_direcional_protocolo.md) | `f993ddd8b6965f3f49e82ef6c3d9e70bc4c4943c` | 2026-12-30T23:10:01-03:00 | `330d371ddf1573983ac9f2ba0058567397944ece9a90aff6d2b16abd2854630b` |
| [`protocolos_congelados/controle_fase_2a1300d/controle_fase.yaml`](protocolos_congelados/controle_fase_2a1300d/controle_fase.yaml) | `2a1300d7f2853f26a0c6ec32b2a7c3535b3945b8` | 2026-12-31T03:52:56Z | `b801936a0acda471cebd9f48cc9c942a6cb1e85f8ddcf56ce43dde632094bd46` |
| [`protocolos_congelados/controle_fase_2a1300d/controle_fase_protocolo.md`](protocolos_congelados/controle_fase_2a1300d/controle_fase_protocolo.md) | `2a1300d7f2853f26a0c6ec32b2a7c3535b3945b8` | 2026-12-31T03:52:56Z | `7a59ed3d1ce87e3d9b840b4c100a956ae94cd8e25c464b6c5f4c74b99423ed57` |

- **Estudo principal.** O autor aprovou o protocolo antes do congelamento. A versão em `docs/` acrescenta só um aviso de que a avaliação foi
  executada. O arquivo de configuração não mudou.
- **Extensão.** O protocolo foi autorizado como tarefa e congelado sem revisão prévia do autor. O código foi congelado depois, no commit
  `54d0632`, antes da execução final. As mudanças entre os dois commits estão no `historico` de `config/generalizacao_soma.yaml`, e as somas
  SHA-256 do código e das entradas, no bloco `congelado`.
- **Errata.** A análise de estabilidade usava o sinal invertido. A correção não refez simulações. A decisão original está preservada em
  `resultados/generalizacao_soma/decisao_regime_pre_errata.json`.
- **Objetivos de calibração alternativos (seção S9 do suplemento).** Análise complementar registrada depois da avaliação principal e antes
  de calcular qualquer erro com os objetivos novos. As interfaces calibradas foram gravadas no commit `1d255ca`, antes da avaliação. As
  versões em `docs/` e `config/` são idênticas às congeladas.
- **Controle angular (seção S10 do suplemento).** Análise complementar registrada depois da avaliação principal e antes de calcular
  qualquer erro das fiações permutadas. O código e os testes foram registrados no mesmo commit, e o piloto de custo, sem erros gravados,
  no commit `06dea1f`. A configuração em `config/` é idêntica à congelada. A versão em `docs/` acrescenta ao protocolo só a seção
  *Custo medido e previsão (antes do lote)*. A errata de uma frase do relatório de resultados está no [README](README.md#errata).
- **Versão publicada.** O conteúdo científico das versões v1.0 a v1.4 corresponde ao commit `1a0656d758cadc5c03b9d271e88ab7904e609a65` do
  repositório privado. Foram acrescentados os roteiros de reprodução das tabelas e figuras. A v1.5 acrescenta as duas análises
  complementares, com os arquivos do commit `14ca3904d90d9afb800f9e3338992b4ec33ef8ad` daquele repositório, sem repetir simulações.
  Os arquivos copiados mantêm o conteúdo exato. As somas SHA-256 dos resultados principais estão na Tabela S13 do suplemento.
