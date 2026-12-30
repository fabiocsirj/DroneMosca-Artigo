# Errata · sinal de P2 na generalização da soma vetorial (27/12/2026)

**Agente B2, nuvem.** A correção atende ao [comentário de revisão do Agente A](https://github.com/fabiocsirj/DroneMosca/pull/96#issuecomment-8114006039)
no PR #96. Ela muda só a análise derivada de P2. O [pré-registro](generalizacao_soma_protocolo.md), o
[YAML congelado](../config/generalizacao_soma.yaml), as sementes, as fiações, os dados brutos e as demais decisões ficam como estavam.

## O erro

O pré-registro define P2 como **mediana(D perturbado) − D**. A definição está em `config/generalizacao_soma.yaml`
(`P.P2_estabilidade`, linha 100) e em `docs/generalizacao_soma_protocolo.md` (linha 65). Com essa convenção, uma diferença positiva
significa que a perturbação piora D, isto é, favorece o D original, como no `classificar` do PR #89.

Até o commit `9b4b8e9`, três arquivos usavam o sinal oposto, D − mediana(D perturbado):
- `src/camada2/generalizacao_soma.py::p2` calculava a diferença com esse sinal.
- O conferidor independente, `scripts/generalizacao_soma_conferencia.py::p2`, repetia o sinal e por isso não detectou o erro.
- `tests/test_generalizacao_soma.py` cristalizava a direção invertida: esperava "inferior" quando a perturbação piorava D.

O IC95 invertido mudou as classes em todas as direções. Em voo frontal, a classe continuou a mesma porque o IC fica dentro de ±1.

## Correção

| Commit | Conteúdo |
|---|---|
| `aed35fc` | Sinal corrigido em `p2()` e no conferidor. O conferidor passa a comparar classe e estimativa por conectoma e a ler a definição do sinal no pré-registro. O teste `test_p2_usa_o_sinal_preregistrado` cobre piora (superior), melhora (inferior) e uma piora leve com IC além da margem (não inferior). `errata_p2()` refaz só a análise derivada. |
| commit desta errata | `python src/camada2/generalizacao_soma.py errata_p2`, a decisão corrigida, a decisão original preservada, `tabela_P.csv` regenerada e os documentos. |

`errata_p2()` não simula nada. Antes de gravar, ela confere seis pontos:
- `regime.csv.gz` tem o sha256 gravado em `sha256_saidas`.
- O YAML tem o sha256 gravado no regime.
- Entre os arquivos congelados, só os três corrigidos mudaram.
- A correção está commitada.
- Recalculadas a partir do CSV, as decisões de G, L, `L_relato_flywire` e P1 repetem todas as classes gravadas.
- O novo P2 é o antigo com o sinal trocado. A maior diferença foi de 5e-8, por causa dos 9 algarismos do CSV.

O bootstrap de P2 usa os mesmos índices (semente 19699), então o novo IC é exatamente o antigo espelhado.

## Valores

P2 em m/100 m, margem 1. Os IC95 têm 10.000 reamostragens das 100 versões perturbadas de cada conectoma.

| Métrica | Conectoma | Antes (D − mediana) | Classe antes | Depois (mediana − D) | Classe depois |
|---|---|---:|---|---:|---|
| voo frontal | Hemibrain | −0,317 [−0,477; −0,267] | equivalente | +0,317 [+0,267; +0,477] | equivalente |
| | Male CNS | −0,335 [−0,461; −0,142] | equivalente | +0,335 [+0,142; +0,461] | equivalente |
| | **conjunção** | | **equivalente** | | **equivalente** |
| todas as direções | Hemibrain | −1,015 [−1,536; −0,568] | inconclusiva | +1,015 [+0,568; +1,536] | não inferior |
| | Male CNS | −1,857 [−2,399; −1,103] | inferior | +1,857 [+1,103; +2,399] | superior |
| | **conjunção** | | **inconclusiva** | | **não inferior** |

## Leitura

As classes de P2 se referem ao **D original** contra as versões perturbadas:
- **Não inferior** significa que o D original não é pior que as versões perturbadas além da margem. **Não significa que a perturbação
  seja equivalente.**
- **Superior**, no Male CNS, significa que ±30% piora D além de 1 m/100 m.
- Só **equivalente**, em voo frontal, indica estabilidade.

A interpretação numérica do relatório não muda. ±30% piora D em 1 a 2 m/100 m em todas as direções. A vantagem sobre os nulos (P1)
continua superior nas quatro famílias. O que muda é o rótulo da conjunção, que passa de inconclusiva a não inferior. A estabilidade
em todas as direções continua não demonstrada.

## O que foi preservado

- **Decisão usada antes das missões:** `resultados/generalizacao_soma/decisao_regime_pre_errata.json` é a cópia byte a byte da
  decisão gravada em `8e7da61` (sha256 `dd2a6910…c0c9`). As missões só leram `decisoes.G.erro_cruzeiro` para escolher as famílias,
  e essa parte não mudou.
- **`decisao_regime.json`:** só `decisoes.P.P2` mudou. O bloco novo `errata_p2` registra:
  - o motivo e o P2 anterior;
  - os sha256 da entrada e dos três arquivos, congelados e corrigidos;
  - as conferências e os metadados (commit `aed35fc`, plataforma).

  As conferências, os metadados e `sha256_saidas` originais continuam iguais.
- **Critérios congelados:** o YAML não foi tocado. O bloco `congelado` continua com os sha256 do código que gerou os dados. Por isso,
  `final` agora recusa reexecutar, como deve. Os hashes do código corrigido estão em `errata_p2.codigo`.
- **Dados brutos e demais saídas:** `regime.csv.gz`, `fiacoes.json.gz`, `estimativas_grade.npz`, `missoes.csv.gz`,
  `decisao_missoes.json` e as outras tabelas não mudaram. `conferencia_independente.json` foi regenerado com conteúdo idêntico.

## Correção do registro `P2_antes` (revisão do Agente A em `11c8cdb`)

Em `11c8cdb`, `errata_p2()` guardava em `antes` uma referência a `dec["decisoes"]` e substituía `dec["decisoes"]["P"]["P2"]` logo
depois. Por isso, `errata_p2.P2_antes` saiu igual ao P2 novo e diferente de `decisoes.P.P2` em `decisao_regime_pre_errata.json`.
Para reproduzir, basta comparar esses três campos. Os valores, as classes e o sinal de `decisoes.P.P2` estavam corretos.

| Commit | Conteúdo |
|---|---|
| `fd60ceb` | `errata_p2()` passa a ler uma cópia independente do JSON original e confere o registro antes de gravar. `corrigir_registro_errata_p2()` repõe o P2 original a partir de `decisao_regime_pre_errata.json`, sem recalcular. Testes: `test_registro_da_errata_p2_guarda_o_original` confere o JSON publicado contra o original (sha256 e campo) e o distingue do corrigido; `test_errata_p2_nao_aponta_para_o_dicionario_alterado` reaplica a errata numa cópia, sem simular, e falha com o código antigo. |
| commit desta correção | `python src/camada2/generalizacao_soma.py corrigir_registro_errata_p2`, que altera só `errata_p2.P2_antes` e acrescenta `errata_p2.correcao_registro`. |

Antes de gravar, a função confere quatro pontos:
- o sha256 do original continua o registrado;
- as decisões fora de P2 são iguais às do original;
- as conferências, os metadados e `sha256_saidas` são iguais aos do original;
- o P2 atual é o original com o sinal trocado (diferença máxima de 5e-8).

`correcao_registro` grava três itens:
- o sha256 do valor errado (`6232bf8c…`);
- os hashes do código atual;
- o commit `fd60ceb`.

`errata_p2.codigo` continua com os hashes do código que calculou o P2 corrigido (`aed35fc`).

Ficaram iguais:
- `decisoes`, inclusive o P2 corrigido;
- as demais chaves de `decisao_regime.json` e da errata;
- o original pré-errata, byte a byte (sha256 `dd2a6910…c0c9`);
- os dados brutos (`regime.csv.gz` `851db599…`);
- o protocolo, o YAML e as tabelas.

## Conferência

- O conferidor corrigido aprova a decisão corrigida, com 0 divergências no regime e nas missões e diferença máxima de 3,4e-13 nas
  métricas.
- Aplicado à decisão original, numa cópia fora de `resultados/`, o conferidor acusa:
  - as quatro estimativas de P2 com o sinal trocado;
  - as duas classes de todas as direções;
  - a conjunção.
- Testes: veja a seção Testes do [relatório](generalizacao_soma_resultados.md#testes).
