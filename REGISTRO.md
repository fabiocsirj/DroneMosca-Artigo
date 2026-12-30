# Registro dos protocolos

Os protocolos foram registrados em um repositório privado, antes das respectivas avaliações finais. **Não houve registro público
independente**, e as datas abaixo são as dos commits originais. As cópias em `protocolos_congelados/` têm o conteúdo exato desses commits.

| Arquivo | Commit original | Data do commit | SHA-256 |
|---|---|---|---|
| [`protocolos_congelados/principal_466bded/interface_fiacao.yaml`](protocolos_congelados/principal_466bded/interface_fiacao.yaml) | `466bded6933ce25c555dd0d0e023e5a4bd4a8817` | 2026-12-25T19:04:43-03:00 | `6e1010f37a72160d59ed3f2ca33ba20c9458abe3bfe9045d33c6b59ac143aa9d` |
| [`protocolos_congelados/principal_466bded/interface_fiacao_prerregistro.md`](protocolos_congelados/principal_466bded/interface_fiacao_prerregistro.md) | `466bded6933ce25c555dd0d0e023e5a4bd4a8817` | 2026-12-25T19:04:43-03:00 | `a9cf7ea575d2a7e60d87b3e79c5cd66d685ae427602b53d4aa51a900a230af8f` |
| [`protocolos_congelados/extensao_0b3fd78/generalizacao_soma.yaml`](protocolos_congelados/extensao_0b3fd78/generalizacao_soma.yaml) | `0b3fd7819096fa9c1f276b1af47762437a76b763` | 2026-12-27T01:03:45Z | `ff8004a314e9faa07a116492a8c845e522aa490ef8c9153cedf89c1a15f44a5c` |
| [`protocolos_congelados/extensao_0b3fd78/generalizacao_soma_protocolo.md`](protocolos_congelados/extensao_0b3fd78/generalizacao_soma_protocolo.md) | `0b3fd7819096fa9c1f276b1af47762437a76b763` | 2026-12-27T01:03:45Z | `b47fcba689df788912309fbe60913214d5162fe9f0b52185f78cfe15df507665` |

- **Estudo principal.** O autor aprovou o protocolo antes do congelamento. A versão em `docs/` acrescenta só um aviso de que a avaliação foi
  executada. O arquivo de configuração não mudou.
- **Extensão.** O protocolo foi autorizado como tarefa e congelado sem revisão prévia do autor. O código foi congelado depois, no commit
  `54d0632`, antes da execução final. As mudanças entre os dois commits estão no `historico` de `config/generalizacao_soma.yaml`, e as somas
  SHA-256 do código e das entradas, no bloco `congelado`.
- **Errata.** A análise de estabilidade usava o sinal invertido. A correção não refez simulações. A decisão original está preservada em
  `resultados/generalizacao_soma/decisao_regime_pre_errata.json`.
- **Versão publicada.** O conteúdo científico corresponde ao commit `1a0656d758cadc5c03b9d271e88ab7904e609a65` do repositório privado. Foram
  acrescentados os roteiros de reprodução das tabelas e figuras.
