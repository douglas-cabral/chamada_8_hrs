# Reotimização com nacele livre (de onde saiu a aeronave final)

Segunda etapa da otimização do Lab 02, feita entre 21 e 23/09. É ela que
define a aeronave atual (`my_airplane` em `designTool/standard_airplane.py`).

O SLSQP do Lab 02 (`../otimizacao_NJ0502/`, 11 variáveis) deixava o trem
principal no bordo de fuga e a nacele fixa. A reotimização usa o mesmo modelo
(`opt_common.py`) com duas variáveis a mais e as restrições de nacele:

- **Variáveis novas:** `x_n` e `y_n`. O `z_n` acompanha a asa.
- **Restrições novas:**
  - `spray`: motor fora do cone de 22° do trem de nariz;
  - `nac_aft_le`: saída da nacele atrás do bordo de ataque da asa em y_n;
  - `nac_gnd`: nacele a pelo menos 0,5 m do solo;
  - `nac_mlg`: nacele por fora do trem principal (y_n − D_n/2 ≥ y_mlg + 1 m).

As variáveis e restrições já estão em `../otimizacao_NJ0502/opt_common.py`,
então o `run_3_otimizacao.py` do Lab 02 usa as 13 variáveis.

## Resultado

| Variável | Lab 02 (11 variáveis) | Reotimização (13) = aeronave final |
|---|---|---|
| S_w [m²] | 386,48 | 382,93 |
| AR_w | 10,644 | 10,590 |
| Λ_w [°] | 35,38 | 35,20 |
| x_r,w [m] | 18,554 | 17,854 |
| C_ht / L_c,h | 0,700 / 4,869 | 0,700 / 5,002 |
| C_vt / L_b,v | 0,0653 / 0,510 | 0,0563 / 0,530 |
| x_mlg / y_mlg / z_lg [m] | 32,226 / 6,95 / −5,673 | 31,466 / 6,95 / −5,807 |
| x_n / y_n [m] | 24,30 / 11,00 (fixos) | 19,416 / 9,92 |
| W0 [kgf] | 276 276 | 273 281 |

SM_aft = 10,0% (restrição ativa) e SM_fwd = 26,8% no designTool.

## Arquivos

| Arquivo | O que é |
|---|---|
| `opt_nac.py` | SLSQP com nacele livre (usa `opt_common`); grava `resultados/reopt_nacele_livre.json` e `reopt_vs_atual.png` |
| `resultados/reopt_nacele_livre.json` | Saída do SLSQP: variáveis, W0, SM e o dicionário de inputs completo |
| `resultados/final_design_dt.json` | Inputs finais adotados no `my_airplane` (o ponto acima, refinado; muda só na 4ª casa) |
| `resultados/reopt_vs_atual.png` | Planta Lab 02 × reotimizada |

O `opt_nac.py` parte da aeronave vigente (`opt_common.get_baseline()`). Por
isso, rodá-lo hoje só confirma o ponto atual: o JSON registra só 2
avaliações. O histórico da 2ª etapa vem do `etapas_otimizacao.py`, descrito
abaixo.

## Histórico das etapas (`etapas_otimizacao.py`, 05/12)

O script refaz o caminho PRJ-22 → 1ª etapa → 2ª etapa sem tocar no
`my_airplane`:

1. **PRJ-22 e 1ª etapa.** Reconstrói os inputs a partir de
   `../resultados_otimizacao_NJ0502/opt_variaveis.csv` (colunas inicial e
   ótimo), com os valores que estavam fixos no Lab 02: nacele em x_n = 24,3,
   y_n = 11,0 e z_n = −2,9 m, `clmax_w` 1,8, `c_flap_c_wing` 0,32 e peso do
   motor de 7 277 kgf. Os W0 conferem com os gravados: 286 562 kgf
   (gravado 286 563) e 276 276 kgf.
2. **Ajustes manuais entre as etapas** (commit 77a401f, 23/09). O W0 vai de
   276 276 para 275 428 kgf:

   | Ajuste | De → para | Motivo |
   |---|---|---|
   | `clmax_w` | 1,8 → 1,773 | c_ℓmax do perfil no XFOIL (Lab 03) |
   | `c_flap_c_wing` | 0,32 → 0,28 | não documentado (o F100 de referência usa 0,30). O pouso tinha 28% de folga (g = 0,279) e fica com 0,227 |
   | peso do motor | 7 277 → 7 279,49 kgf | origem não documentada no commit |

3. **2ª etapa.** SLSQP com as 13 variáveis de `opt_common.DV_NAMES`,
   partindo do ponto acima. Convergiu em 8 iterações (9 avaliações do
   objetivo, 217 chamadas do designTool, cerca de 3 s), com W0 = 273 281 kgf
   (−0,78%). O `my_airplane` (273 280 kgf) é esse ponto refinado: a maior
   diferença relativa nas variáveis é 1,3·10⁻⁴.

**Aeronave final:** 23 restrições, 11 ativas (|g| < 10⁻³), nenhuma violada.
As ativas são `SM_aft_max`, `tipback`, `tailstrike`, `tank`, `wheelspan`,
`CLv`, `gear_te`, `vt_te`, `ht_te`, `nac_aft_le` e `nac_mlg`. A mais
negativa é `SM_aft_max` (g = −0,0004, SM_aft = 10,004%), dentro da
tolerância do SLSQP.

**Deriva:** com a nacele livre, o C_vt caiu para 0,0563, preso pela
restrição de OEI (`CLv` ≤ 0,75). O S_v ficou 18% menor que o da 1ª etapa e
27% menor que o do PRJ-22 (55,93 → 40,66 m²). O designTool não verifica o
C_nβ, e no AVL ele saiu negativo (ver `asa_padrao/BRIEFING_RELATORIO.md`).

### Saídas

| Arquivo | O que é |
|---|---|
| `resultados/etapas_variaveis.csv` | variáveis em cada etapa (PRJ-22, 1ª etapa, partida da 2ª, ótimo da 2ª, final), com os limites |
| `resultados/etapas_restricoes.csv` | g(x) de todas as restrições em cada etapa; ativa e atende no final |
| `resultados/etapas_grandezas.csv` | pesos, áreas, margens, trem e nacele em cada etapa |
| `resultados/hist2_hist.csv`, `hist2_corrida.csv` | histórico iteração a iteração e resumo da corrida da 2ª etapa |
| `resultados/hist2_*.png` | convergência: variáveis, objetivo e restrições de desempenho, estabilidade e nacele |
| `resultados/etapas_vistas.png` | planta e perfil, PRJ-22 × final, com as naceles |
| `tex/tab_etapas_variaveis.tex`, `tab_etapas_restricoes.tex`, `tab_etapas_grandezas.tex` | tabelas PRJ-22 \| 1ª etapa \| Final para o relatório (vírgula decimal) |

`tex/tab_etapas_restricoes.tex` é a tabela de restrições da aeronave final
para a matriz de conformidade. Para rodar: `python etapas_otimizacao.py`
(cerca de 1 min, por causa das figuras).
