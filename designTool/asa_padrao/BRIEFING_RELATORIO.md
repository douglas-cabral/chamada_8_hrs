# Briefing — relatório final da NJ-0502

Leia este arquivo antes de escrever ou alterar o relatório. A aeronave do relatório é a asa do Hype. Não use outra asa, mesmo que algum README antigo ainda a descreva.

## O que fazer

Escrever o relatório final da aeronave NJ-0502 tendo como asa padrão a asa do Hype, já instalada no projeto. Os números da Atividade 06 (envelope V-n, manobra em V_A e esforços) já foram recalculados com essa asa e estão nos arquivos citados abaixo. Não os substitua por resultados de uma asa anterior.

O relatório é em português, com vírgula decimal. Não faça commit nem push, a menos que o Yuri peça.

## A asa do relatório

Planta trapezoidal do designTool vigente. Não há quebra Yehudi. A quebra Yehudi existe só no estudo do trem, em `_historico/estudo_quebra_asa/`, e não é esta aeronave.

Dois perfis ao longo da envergadura:

- `otim_au1_175` nas estações y = 0 e y = 2,98 m
- `otim_au1_225` de y = 21,01 m até a ponta (y = 31,84 m)

Entre 2,98 m e 21,01 m o AVL mistura os dois perfis. A estação de 21,01 m é onde o flap acaba e o aileron começa no modelo. A corda ali é a do trapézio.

| Grandeza | Valor |
|---|---|
| Washout, linear, 0 na raiz | −9° |
| Incidência da asa (`ANGLE`) | 6,678° |
| i_t, CG dianteiro | −0,167° |
| i_t, CG traseiro | +1,306° |
| C_Lmax, CG dianteiro, trimado, seção crítica | **1,320** |
| C_Lmax, CG traseiro, trimado | 1,363 |
| Estol | η ≈ 0,77 |
| CD de cruzeiro no AVL, CG dianteiro | 0,02103 (e = 0,742) |
| cd de Euler da asa, M 0,85, cℓ 0,471 | **0,0601** |
| cd de Euler do perfil do Lab 03, mesma condição | 0,0539 |

Os coeficientes CST, o cℓ_max por corda e as espessuras estão em `asa_padrao/parametros.json`.

## Arquivos que valem

Estes arquivos descrevem a aeronave do relatório:

| Papel | Caminho |
|---|---|
| Avião no AVL, CG dianteiro e traseiro | `AVL_package/fwd.avl`, `AVL_package/aft.avl` |
| Perfis | `AVL_package/otim_au1_175.dat`, `AVL_package/otim_au1_225.dat` |
| Números da asa (cópia de trabalho) | `AVL_package/asa_vigente.json` |
| Pacote para o relatório | `asa_padrao/` (`parametros.json`, cópias, `clmax.py`, este briefing) |
| Envelope V-n já calculado | `lab06_cargas/resultados_q1/`, `lab06_cargas/tex_q1/` |
| Manobra em V_A já calculada | `lab06_cargas/resultados_q2/`, `lab06_cargas/tex_q2/item2_resultados.tex` |
| Esforços já calculados | `lab06_cargas/resultados_q3/`, `lab06_cargas/tex_q3/item3_resultados.tex` |
| Texto corrido desses três itens | `lab06_cargas/README.md` |
| Avião dimensionado (pesos, área, CG) | `designTool/standard_airplane.py`, função do ponto de projeto do Lab 03 |

`tex_q2/item2_resultados.tex` é a seção 2 do relatório, título **Simulações Aerodinâmicas**. `tex_q3/item3_resultados.tex` é a seção 3. As figuras ficam ao lado do `.tex` no Overleaf. Não usar `\graphicspath`.

## Asas que não entram no relatório

| Asa | Onde está | Por que não |
|---|---|---|
| Lab 04, perfil do Lab 03, washout −7°, incidência 4,5°, C_Lmax AVL 1,074 | `_historico/AVL_asas_antigas/asa_lab04_fwd.avl`, `asa_lab04_aft.avl` | Não cobre o C_Lmax com que o avião foi dimensionado. As polares, o ponto neutro e as derivadas gravados no Lab 04 são desta asa. |
| `raiz2_cm06` + `ponta2_cm14`, washout −9° | `_historico/AVL_asas_antigas/raiz2_cm06.dat`, `ponta2_cm14.dat` e trechos antigos de `_historico/lab06_perfis_clmax/README.md` | O cd de Euler ficou em cerca de 0,122, mais que o dobro do Lab 03. |
| `f050`, perfil único, washout −9°, C_Lmax 1,330 | `_historico/AVL_asas_antigas/f050.dat` e a seção 5.4 de `_historico/lab06_perfis_clmax/README.md` | cd de Euler 0,0829. A asa do Hype tem 0,0601 e foi a escolhida. |
| Quebra Yehudi | `_historico/estudo_quebra_asa/` | Estudo do trem. A planta do relatório é trapezoidal. |

Se um texto antigo discordar deste briefing, vale este briefing e os arquivos da tabela “Arquivos que valem”.

## Números já fechados para o relatório

Avião do designTool, sem redimensionar:

- W₀ = 273 280 kgf
- W no início do cruzeiro = 261 172 kgf
- W no fim do cruzeiro = 182 623 kgf
- S = 382,93 m², c_ref = 6,904 m, b = 63,68 m
- Cruzeiro a 35 000 ft, M_cr = 0,85
- M_C = MMO = 0,89 e M_D = 0,96, definidos em sala. O Mach máximo de cruzeiro do designTool é 0,90. No diagrama usa-se 0,89.
- U_ref a 35 000 ft = 10,28 m/s EAS = 33,72 ft/s EAS. Não é 33,72 KEAS.
- C_Lmin = −0,80
- C_Lα da rajada = 7,020 rad⁻¹ em M 0,89, com i_t = −0,167°. Em M 0,85 é 6,719 rad⁻¹.

O C_Lmax do diagrama V-n é **1,320**, o da seção crítica desta asa no CG dianteiro trimado. O designTool dimensionou a asa limpa com 1,304 (`0,9 × 1,773 × cos Λ`). Os dois números aparecem no relatório, com essas origens. O `clmax_w` do `standard_airplane.py` permanece 1,773. Alterá-lo redimensiona o avião. Não faça isso.

Com C_Lmax = 1,320, a 35 000 ft:

| Ponto | Início, EAS / Mach | Fim, EAS / Mach |
|---|---|---|
| V_S1 | 91,0 m/s / 0,551 | 76,1 m/s / 0,460 |
| V_A | 143,9 m/s / 0,870 | 120,3 m/s / 0,728 |
| V_B | 122,2 m/s / 0,740 | 110,8 m/s / 0,671 |
| V_C | 147,1 m/s / 0,890 | 147,1 m/s / 0,890 |
| V_D | 158,7 m/s / 0,960 | 158,7 m/s / 0,960 |

V_A fica abaixo de V_C nas duas massas. A manobra de 2,5 g continua acima da rajada (1,80 g no início e 2,12 g no fim, ambas em V_C).

Manobra em V_A, n_z = 2,5, CG dianteiro, trimada, C_L = 1,320:

| | Início | Fim |
|---|---|---|
| α da fuselagem | 7,36° | 8,95° |
| δe | −5,59° | −6,45° |
| Sustentação da asa | 6 258 196 N (637 940 kgf) | 4 305 316 N (438 870 kgf) |
| Sustentação da EH | −55 931 N | +6 562 N |

Na raiz da semi-asa: cortante 1 279 kN e 1 265 kN, fletor 19 552 kN·m e 18 425 kN·m, torçor +794 kN·m e +365 kN·m. O torçor na raiz é cabrador. O detalhamento está em `lab06_cargas/README.md`, seções 2 e 3.

## O que o relatório não pode tratar como se fosse desta asa

- Os números do relatório do Lab 04 entregue (i_t −3,429°/−1,959°, C_Lmax 0,854, polares, ponto neutro, derivadas). Eram da asa reta com o perfil do Lab 03. Em 05/12 o Lab 04 foi rodado de novo com esta asa: use as saídas de `lab04_aero/resultados_*` e `tex_*` (resumo no `README.md` da raiz).
- O CD0 e o arrasto de onda do designTool. Eles saem da equação de Korn, com t/c de 16% na raiz e 8% na ponta. O arrasto de onda desta asa é o cd de Euler 0,0601.
- O arquivo `airfoil_lab03.dat`. É o perfil único antigo do Lab 03, não um dos dois perfis desta asa.
- O Lab 05. Ficou de fora.

## Pontos que o texto precisa assumir, sem esconder

- O cd de Euler desta asa é 11% maior que o do perfil do Lab 03 (0,0601 contra 0,0539). Foi o melhor compromisso encontrado entre cruzeiro e cℓ_max.
- Em 60% da corda a espessura fica 0,00074 (raiz) e 0,00121 (ponta) abaixo da do Lab 03. Em 20% e 40% fica acima. Os coeficientes CST respeitam os batentes do professor (Al ≤ −0,05, Au ≥ 0,05).
- O estol começa em η ≈ 0,77, na região do aileron. É item não atendido da matriz de conformidade; a proposta de melhoria está na seção "Estabilidade e controle".
- O 1,320 é a seção crítica calculada pelo Hype. A geometria dos `.dat` foi reconstruída dos coeficientes CST dele e confere. O C_Lα, o envelope e as cargas foram recalculados neste projeto. A busca do estol foi refeita no Lab 04 (`q4_secao_critica.py`, 05/12) e deu 1,319 no CG dianteiro trimado, o que confirma o valor.
- Na seção 3 de estabilidade do Lab 04, o AVL dá margem estática de 3,4% no CG traseiro (X_np = 30,146 m), contra 10,0% no designTool. A asa sem torção, com o i_t que a trima (−1,666°), dá 4,1%. A diferença são as naceles (seção seguinte).

## Estabilidade e controle (seção 2.5 do exame)

### Margem estática: AVL 3,4% × designTool 10,0%

| Modelo (CG traseiro) | X_np [m] | SM_aft |
|---|---|---|
| AVL completo | 30,146 | 3,4% |
| AVL sem nacele | 30,592 | 9,9% |
| designTool | 30,601 | 10,0% |

- O ponto neutro do designTool (`designTool/balance.py`, linha 167) soma asa, fuselagem (Raymer, Eq. 16.25) e EH. A nacele não entra. Sem a nacele, o AVL e o designTool praticamente coincidem.
- No AVL a nacele tira 6,5% da CMA (0,45 m). A estimativa empírica de Torenbeek para naceles à frente do bordo de ataque (k_n = −4, D_n = 3,94 m) tira 5,1% da CMA. Com ela, o designTool daria SM_aft ≈ 4,9%. As duas estimativas são da mesma ordem: o efeito das naceles é real.
- Ressalva: a coincidência sem nacele é em parte compensação. A fuselagem pesa −30,6% da CMA no AVL e −9,9% no designTool; asa e EH compensam no sentido oposto.
- **Critério adotado:** o roteiro pede SM_aft ≥ 5%. O professor aceita SM_aft > 0 se a aeronave tiver fly-by-wire (estabilidade estática relaxada). O relatório precisa dizer explicitamente que a NJ-0502 adota FBW. Na matriz de conformidade, a linha fica "SM traseira > 0 (FBW)", com nota. Sem o FBW, nem o AVL (3,4%) nem o designTool corrigido (4,9%) atendem os 5%.
- SM dianteira: 20,7% no AVL (X_np do CG traseiro e x_cg dianteiro de 28,717 m) e 27,3% no designTool, ambas ≤ 30%. Antes da correção do tanque (07/12) o x_cg dianteiro era 28,751 m e as margens eram 20,2% e 26,8%. O valor do AVL foi recalculado com o mesmo X_np, sem rodar o AVL de novo.

### C_nβ negativo

O AVL dá C_nβ = −0,130/rad (eixos de estabilidade, CG traseiro). Tirando partes do modelo:

| Parcela | C_nβ [1/rad] |
|---|---|
| EV | +0,128 |
| Fuselagem (corpo do AVL) | −0,218 |
| Naceles | −0,036 |
| Total (com interferências) | −0,130 |

- O corpo do AVL dá cerca de 2 vezes o momento de Munk calculado com a forma real da fuselagem (−0,11/rad), como já tinha acontecido no ponto neutro. Mesmo com a estimativa de Munk, o C_nβ fica perto de zero (−0,02 a +0,01).
- **Causa de fundo: deriva pequena.** O designTool dimensiona a EV só pelo critério de OEI (`CLv` ≤ 0,75, restrição ativa) e não verifica C_nβ. O C_vt final é 0,056; o típico de jato de transporte é cerca de 0,09 (Raymer). Ao longo da otimização o S_v caiu 27% (55,93 m² no PRJ-22, 40,66 m² na aeronave final). O relatório do Lab 04 entregue já tinha C_nβ = −0,133, sem comentário.
- **Consequência:** no simulador do MVO-32 não existe *dutch roll*. O par vira duas raízes reais, uma delas uma divergência direcional com T₂ = 1,0 s. Em malha aberta, β₀ = 2° leva a |φ| > 90° em 5,3 s.
- **C_vt necessário** (estimativa linear: a parcela da EV proporcional ao C_vt, as outras fixas):

  | Fuselagem | C_nβ = 0 | C_nβ = +0,05 |
  |---|---|---|
  | AVL (−0,218) | C_vt ≈ 0,112 | C_vt ≈ 0,134 |
  | Munk (−0,11) | C_vt ≈ 0,064 | C_vt ≈ 0,086 |

- **Decisão do grupo (05/12): a aeronave fica como está.** Redimensionar a EV muda W0 e obrigaria a refazer os Labs 04 e 06 antes de 11/12. No relatório, o C_nβ entra como item não atendido, e as soluções ficam como sugestões para as fases seguintes do projeto (ver "Melhorias sugeridas no relatório", abaixo).

### Modos dinâmicos e simulações

Feitos com o simulador do MVO-32 adaptado (`analise_MVO32/analise_dinamica_NJ0502/`, README lá). Condição: cruzeiro, M 0,85, CG traseiro, derivadas da Seção 3 do Lab 04. Níveis pela MIL-F-8785C, classe III, categoria B.

| Modo | Resultado | Nível |
|---|---|---|
| Período curto | ω_n = 0,61 rad/s, ζ = 0,77, CAP = 0,026 s⁻² | 3 (o nível 2 exige CAP ≥ 0,038) |
| Fugoide | T = 200 s, ζ = 0,041 | 1 (no limite de 0,04) |
| Rolamento | τ_R = 0,64 s | 1 |
| Espiral | instável, T₂ = 24 s | 1 |
| *Dutch roll* | não existe (divergência direcional, T₂ = 1,0 s) | não atende |

- O período curto lento acompanha a margem de 3,4%. Com FBW, corrige-se com realimentação de α/q no profundor (aula prática 3 do MVO).
- Só o CG traseiro foi analisado: o Lab 04 só tem derivadas nessa condição.
- Os limites da MIL-F-8785C em `niveis_mil8785c.m` precisam ser conferidos com o material do MVO-32.
- Tabela pronta: `resultados/tab_modos.tex`. Figuras: `resultados/sim_*.png` e `ohara_periodo_curto.png`.

### Matriz de conformidade: estabilidade e controle

| Item | Requisito | Situação |
|---|---|---|
| C_mα | < 0 | ✓ −0,230/rad |
| SM dianteira | ≤ 30% | ✓ 20,7% (AVL) / 27,3% (designTool) |
| SM traseira | ≥ 5% (roteiro) ou > 0 com FBW | ✓ com FBW: 3,4% (AVL) |
| C_ℓβ | < 0 | ✓ −0,175/rad |
| **C_nβ** | **> 0** | **✗ −0,130/rad** |
| **Modos, nível II** | 5 modos | **✗** período curto no nível 3; *dutch roll* inexistente. Fugoide, rolamento e espiral no nível 1. |
| Deflexão de profundor | ≤ 30° | ✓ maior trimagem −6,45° (V_A, CG dianteiro, fim do cruzeiro) |
| C_L da EV em OEI | ≤ 0,75 | ✓ no limite (restrição ativa) |
| **Início do estol** | 2y/b do início do estol ≤ 2y/b do aileron | **✗** η = 0,773 contra 0,68 |
| Fração da semi-envergadura do tanque | ≤ 95% | ✓ 95%. Corrigido em 07/12: era 98%. A corda do tanque passou de 40% para 40,4% (19,6–60% da corda) para manter o volume. W0 e CG traseiro não mudam; o CG dianteiro avança 3,4 cm. |
| Envergadura | o modelo traz "gate código C: 36 m" | é texto padrão do modelo. O requisito da NJ-0502 é código E (< 65 m), e b = 63,68 m atende |

### Estol fora do aileron, sem mexer na torção (proposta para o relatório)

No estol (CG dianteiro, trimado), c_ℓ/c_ℓmax é 1,000 em η = 0,773 (estação crítica), 0,9987 em η = 0,585 e cerca de 0,85 na raiz (η < 0,3). A distribuição é quase plana de η 0,45 a 0,85.

- **Proposta:** geradores de vórtice, ou um *cuff* (bordo de ataque abaulado), ao longo do aileron (η de 0,65 a 0,95), aumentando o c_ℓmax local em cerca de 3%. Como a folga por dentro é de só 0,13%, o primeiro estol passa para η ≈ 0,58, antes do início do aileron (0,68). O C_Lmax continua em cerca de 1,32, limitado pela estação que estava em 0,9987.
- **Complemento:** uma cerca (*fence*) ou vortilons perto de η = 0,65, para barrar o escoamento da camada limite em direção à ponta. Com 35° de enflechamento esse escoamento é forte, e o método da seção crítica não o captura.
- **Não recomendado:** fitas de estol na raiz. A raiz tem 15% de folga, então a fita precisaria cortar mais de 15% do c_ℓmax ali, e a folga de C_Lmax sobre o designTool é de só 1,2% (1,319 contra 1,304).
- Fazer o estol começar na raiz de verdade exigiria mexer na torção ou nos perfis. O objetivo realista é tirá-lo da faixa do aileron.

### Melhorias sugeridas no relatório (decisão de 05/12)

A aeronave do relatório é a atual (`my_airplane` com a asa do Hype). Nada abaixo foi analisado ou implementado. Fica como discussão do que um projeto mais detalhado mudaria.

| Problema | Sugestão |
|---|---|
| C_nβ < 0, sem *dutch roll* (divergência direcional) | EV maior (C_vt ≈ 0,09, cerca de +60% de S_v) ou barbatana dorsal/ventral; restrição de C_nβ > 0 na otimização do designTool, que hoje dimensiona a EV só pelo OEI |
| Estabilidade direcional e período curto (nível 3) | aumento de estabilidade pelo FBW: realimentação de α/q no profundor (aula prática 3 do MVO) e amortecedor de guinada, com realimentação de β/r no leme |
| SM_aft 3,4% (AVL) | já tratada pelo critério do FBW. Incluir as naceles no ponto neutro do designTool (Torenbeek, −5,1% da CMA) |
| Trem principal no limite do bordo de fuga (ξ_mlg = 100% da corda local, restrição `gear_te` ativa) | quebra Yehudi no bordo de fuga interno, para alojar o trem sob a asa. O estudo em `_historico/estudo_quebra_asa/` chegou a 70% da corda com W0 0,16% menor, mas o designTool não modela a quebra no peso, no arrasto nem no C_Lmax |
| Estol em η = 0,773, dentro do aileron | geradores de vórtice ou *cuff* no aileron, mais cerca/vortilons perto de η = 0,65 (subseção anterior) |

## Como a asa foi escolhida

O objetivo era um perfil com cruzeiro melhor que o da rodada anterior e C_Lmax de seção crítica acima de 1,304, com washout de no máximo −9° em módulo. A asa do Hype (`otim_au1_175` + `otim_au1_225`, −9°) tem cd de Euler 0,0601 e C_Lmax 1,320. O `f050` tem C_Lmax 1,330 e cd 0,0829. O cruzeiro decidiu.
