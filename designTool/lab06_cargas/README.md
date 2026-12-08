# Atividade 06 — Cargas na asa (NJ-0502)

## Item 1: Envelope de voo (diagramas V-n)

O item pede diagramas V-n para o **início** e o **fim do cruzeiro**.

| Base de cálculo | Valor |
|---|---|
| Modelo AVL | vigente: `otim_au1_175` + `otim_au1_225`, washout **−9°**, incidência **6,678°** (`fwd.avl`, `asa_vigente.json`) |
| Aeronave | `my_airplane` vigente |
| Mach de projeto de cruzeiro | **M_C = MMO = 0,89** (definido pelo professor em sala) |
| Mach de mergulho | **M_D = MMO + 0,07 = 0,96** (definido pelo professor em sala) |

Script: `q1_envelope_voo.py`. Saídas em `resultados_q1/` e `tex_q1/`.

---

### 1.1 Valores pedidos no enunciado

| Parâmetro | Símbolo | Valor | Origem |
|---|---|---|---|
| MTOW | W₀ | **273 280 kgf** (2 680 876 N) | designTool convergido (`run_1_ponto_projeto.py`, Lab 03) |
| Peso no início do cruzeiro | W_ini | **261 172 kgf** (2 562 102 N) | `fuel_weight` do designTool: W₀ × frações de partida, táxi, decolagem e subida |
| Peso no fim do cruzeiro | W_fim | **182 623 kgf** (1 791 530 N) | W_ini × Mf_cruise (Breguet) |
| Área de referência | S_ref | **382,93 m²** | `S_w` (é também o Sref do AVL) |
| Corda de referência | c_ref | **6,904 m** | corda média aerodinâmica (Cref do AVL) |
| Altitude de cruzeiro | h | **35 000 ft** (10 668 m) | `altitude_cruise` |
| Máximo coeficiente de sustentação | C_Lmax | **1,320** | seção crítica da asa vigente, CG dianteiro trimado. O designTool dimensionou com 1,304 |
| Mínimo coeficiente de sustentação | C_Lmin | **−0,80** | definido pelo professor (valor fixo, não depende de C_Lmax) |
| Inclinação da curva de sustentação | C_Lα | **7,020 rad⁻¹** (0,1225 /°) em M 0,89, usada na rajada | AVL, avião completo, asa vigente, i_t = −0,167° |
| ″ (registro) | C_Lα | 6,719 rad⁻¹ (0,1173 /°) em M 0,85 | idem, no Mach de cruzeiro |
| Mach de cruzeiro | M_cr | **0,85** | `Mach_cruise` (ponto de projeto) |
| Mach de projeto de cruzeiro | M_C = MMO | **0,89** | definido pelo professor |
| Mach de mergulho | M_D | **0,96** | MMO + 0,07, definido pelo professor |
| Velocidade de rajada de referência | U_ref | **10,28 m/s EAS** (33,72 ft/s) | FAR 25.341(a)(5)(i) a 35 000 ft |

Atmosfera ISA a 35 000 ft: ρ = 0,3805 kg/m³, a = 296,59 m/s, σ = 0,3106.

### 1.2 Pontos do diagrama

As velocidades estão em EAS, que é o eixo do diagrama. A TAS e o Mach são
os valores a 35 000 ft.

| Ponto | Início EAS [m/s] | Início TAS [m/s] | Início Mach | Fim EAS [m/s] | Fim TAS [m/s] | Fim Mach |
|---|---|---|---|---|---|---|
| V_S1 (estol, n = 1) | 91,0 | 163,3 | 0,551 | 76,1 | 136,5 | 0,460 |
| V_S⁻ (estol negativo em n = −1) | 116,9 | 209,7 | 0,707 | 97,7 | 175,3 | 0,591 |
| **V_A (manobra)** | **143,9** | **258,2** | **0,870** | **120,3** | **215,9** | **0,728** |
| V_B (rajada máxima) | 122,2 | 219,3 | 0,740 | 110,8 | 198,9 | 0,671 |
| V_C (MMO) | 147,1 | 264,0 | 0,890 | 147,1 | 264,0 | 0,890 |
| V_D | 158,7 | 284,7 | 0,960 | 158,7 | 284,7 | 0,960 |

| Grandeza | Início do cruzeiro | Fim do cruzeiro |
|---|---|---|
| W/S | 6 691 Pa | 4 678 Pa |
| n_max / n_min | 2,5 / −1,0 | 2,5 / −1,0 |
| μ_g (razão de massa) | 84,9 | 59,4 |
| K_g (fator de alívio) | 0,828 | 0,808 |
| n de rajada em V_B (+/−) | 1,67 / 0,33 | 1,85 / 0,15 |
| n de rajada em V_C (+/−) | 1,80 / 0,20 | 2,12 / −0,12 |
| n de rajada em V_D (+/−) | 1,43 / 0,57 | 1,61 / 0,39 |
| n na linha de estol em V_C | 2,61 | 3,74 |

**Leitura dos diagramas:**

- A **manobra (2,5 g) domina a rajada** nas duas condições. A rajada
  máxima é 1,80 g no início e 2,12 g no fim, ambas em V_C. O fim do
  cruzeiro tem rajada maior porque está mais leve: menor W/S, logo maior Δn.
- Com M_C = 0,89, os **dois diagramas têm a forma clássica**,
  V_S1 < V_B < V_A < V_C < V_D.
- No início do cruzeiro, porém, V_A fica **colado em V_C**: 144,7 contra
  147,1 m/s EAS, M 0,876 contra 0,890. A linha de estol cruza V_C em 2,58 g,
  só 3% acima de n_max.
- Com o M_C = 0,85 usado antes, V_A ficava acima de V_C.
- No lado negativo, a linha de estol (C_Lmin = −0,80) chega a n = −1 em
  V_S⁻ = 116,9 m/s EAS no início e 97,7 m/s no fim, as duas abaixo de V_C.
  O trecho em n = −1 vai de V_S⁻ até V_C.

Figuras: `resultados_q1/vn_inicio.png` e `resultados_q1/vn_fim.png`.

![V-n início do cruzeiro](resultados_q1/vn_inicio.png)
![V-n fim do cruzeiro](resultados_q1/vn_fim.png)

---

### 1.3 Como foi construído

Segue a FAR/CS-25 e trabalha com velocidade equivalente (EAS). Nessa
escala a linha de estol não depende da altitude. A altitude entra em três
lugares:

- V_C e V_D, que são fixados em Mach;
- a razão de massa μ_g da rajada;
- a conversão EAS → TAS.

**a) Pesos.** O script chama a mesma rotina do ponto de projeto do Lab 03 e
do Lab 04 (`run_1_ponto_projeto.run()`):

1. converge o W₀ do `my_airplane`;
2. roda `fuel_weight` com histórico de frações de massa;
3. calcula W_ini, o peso após a subida;
4. calcula W_fim = W_ini·Mf_cruise.

O ponto de projeto do Lab 04 é a média desses dois pesos (221 898 kgf),
portanto os três números saem da mesma fonte.

**b) Fatores de carga de manobra (FAR 25.337).**

- n_max = 2,1 + 24 000/(W[lb] + 10 000), limitado a [2,5; 3,8]. Para
  W_ini ≈ 5,76×10⁵ lb a fórmula dá 2,14, então vale o piso de **2,5**.
- n_min = **−1,0** até V_C, subindo linearmente até **0** em V_D.

**c) Linhas de estol.**

- Estol positivo: n = ρ₀V_E²S·C_Lmax/(2W).
- Estol negativo: mesma expressão com |C_Lmin| = 0,80.
- V_S1 = √(2W/(ρ₀S·C_Lmax)).
- V_A = V_S1·√n_max, que é o cruzamento da linha de estol com n_max.

**d) Velocidades de projeto (definidas pelo professor em sala).**

| Velocidade | Mach | TAS a 35 000 ft | EAS |
|---|---|---|---|
| V_C | M_C = MMO = 0,89 | 264,0 m/s | 147,1 m/s |
| V_D | M_D = MMO + 0,07 = 0,96 | 284,7 m/s | 158,7 m/s |

A margem de 0,07 é maior que o mínimo de 0,05 da FAR 25.335(b)(2).
O Mach de cruzeiro (0,85) continua sendo o do ponto de projeto, mas não
define V_C.

**e) Rajada (FAR 25.341, fórmula de Pratt).**

- U_ref é interpolado linearmente: 56 ft/s EAS ao nível do mar → 44 ft/s a
  15 000 ft → 20,86 ft/s a 60 000 ft. A 35 000 ft dá 33,72 ft/s.
- Vale U_ref em V_B e V_C, e U_ref/2 em V_D.
- Fórmulas:

  ```
  μ_g = 2(W/S) / (ρ · c̄ · C_Lα · g)        ρ na altitude; c̄ = S/b = 6,013 m (corda média geométrica)
  K_g = 0,88 μ_g / (5,3 + μ_g)
  Δn  = K_g · ρ₀ · U_de · V_E · C_Lα / (2 W/S)
  V_B = V_S1 · √(1 + Δn(V_C, U_ref))        (25.335(d)), limitada a V_C
  ```

- As retas de rajada saem de (0; 1) e passam por 1 ± Δn em V_B, V_C e V_D.
  O polígono tracejado no gráfico liga esses pontos.

**f) C_Lα pelo AVL.** São duas rodadas no `fwd.avl` vigente (`otim_au1_175`
+ `otim_au1_225`, washout −9°), com i_t = −0,167° e todos os controles travados, em dois Mach:

| α (fuselagem) | C_L em M 0,85 | C_L em M 0,89 |
|---|---|---|
| 0° | 0,4692 | 0,4944 |
| 2° | 0,7037 | 0,7394 |
| **C_Lα** | **6,719 rad⁻¹** | **7,020 rad⁻¹** |

- A rajada usa o C_Lα em **M_C = 0,89**, porque é onde ela é avaliada. É
  4,5% maior que em M 0,85, logo mais conservador.
- O i_t e o C_Lmax de seção crítica vêm de `AVL_package/asa_vigente.json`
  quando a torção do `fwd.avl` é a dessa asa (−9°). A asa do Lab 04 ficou
  em `_historico/AVL_asas_antigas/asa_lab04_fwd.avl` / `asa_lab04_aft.avl`.

---

### 1.4 Pontos em aberto / duvidosos

**1. Qual C_Lmax usar — fechado com a asa vigente.**

| Fonte | C_Lmax | V_A início | V_A fim |
|---|---|---|---|
| AVL, seção crítica, asa vigente, CG dianteiro trimado (**usado no diagrama e nas cargas**) | **1,320** | 143,9 m/s EAS (M 0,870) | 120,3 m/s EAS (M 0,728) |
| designTool, 0,9·cl_max·cosΛ (dimensionamento do avião) | 1,304 | 144,7 m/s EAS (M 0,876) | 121,0 m/s EAS (M 0,732) |
| AVL, seção crítica, asa do Lab 04 (−7°, perfil único) | 1,074 | 159,5 m/s EAS (M 0,965): além de V_D | 133,4 m/s EAS (M 0,807) |

- O diagrama e os itens 2 e 3 usam o C_Lmax da asa que voa, 1,320. O
  1,304 continua sendo o número com que o designTool dimensionou o avião.
- O 1,074 é a asa do Lab 04, arquivada em
  `_historico/AVL_asas_antigas/asa_lab04_*.avl`. Com ela o ponto A do início
  do cruzeiro não existia. Os diagramas das variantes 1,30 e 1,074 (de
  novembro) estão em `_historico/lab06_cargas_variantes_clmax/`.

**2. C_Lmax constante com o Mach.** O mesmo C_Lmax (de baixa velocidade) foi
usado até M 0,96. Em transônico o C_Lmax real cai (buffet), então a linha de
estol perto de V_C/V_D é otimista. Isso reforça o ponto 1.

**3. O cruzeiro de alta velocidade do designTool passa do MMO.**

- O `Mach_maxcruise` do designTool é 0,90 a 30 000 ft, acima do MMO = 0,89
  definido em sala.
- Vale comentar no relatório, ou baixar o `Mach_maxcruise` para 0,89.
- Isso não muda o V-n.

**4. Rajada: fórmula estática de Pratt × rajada discreta "1-cosseno".**

- A FAR 25.341(a) vigente pede rajada discreta com análise dinâmica. A
  fórmula de Pratt é a aproximação clássica para o diagrama V-n.
- Também usamos o fator de alívio de perfil de voo F_g = 1, que é
  conservador: U_de = U_ref.
- Como a rajada não é crítica (1,81 g e 2,13 g contra 2,5 g), a escolha não
  muda a condição de projeto.

**5. Qual C_Lα na rajada.**

- Usamos o do avião completo (asa + EH + fuselagem, AVL) em M_C = 0,89, e
  esse mesmo valor em V_B e V_D.
- Em V_D (M 0,96) o Prandtl-Glauert do AVL daria um C_Lα ainda maior, mas
  nesse Mach a teoria linear já não vale.
- A fórmula clássica às vezes usa só o C_Lα da asa.
- Usando o C_Lα de M 0,85, o Δn cairia ~4% (a rajada em V_C no fim do
  cruzeiro iria de 2,13 g para ~2,08 g). A conclusão não muda.

**6. c̄ em μ_g.** Usamos a corda média geométrica S/b = 6,013 m, que é o
que a 25.341 define. Com a CMA (6,904 m), μ_g cai ~13%, K_g cai junto e o
Δn diminui ~1%. Ou seja, a escolha atual é a mais conservadora das duas.

**7. Avisos para o item 2.**

- No início do cruzeiro, V_A está em **M 0,876**, acima do Mach de cruzeiro
  e quase no MMO. O AVL aplica Prandtl-Glauert nesse Mach, mas sem onda de
  choque, então a distribuição de cℓ é uma aproximação.
- Com C_Lmax = 1,320, atingir n = 2,5 em V_A exige C_L = C_Lmax por
  construção. No AVL trimado isso dá **α = 7,36° de fuselagem** no início
  do cruzeiro e 8,95° no fim (item 2).
- O AVL não estola, então ele vai entregar a solução. Mesmo assim, vale
  conferir cℓ/cℓ_max ao longo da envergadura e comentar no relatório.
- Taxa de arfagem do enunciado, q = g(n−1)/V_TAS:
  - início do cruzeiro: q = 0,0567 rad/s;
  - fim do cruzeiro: q = 0,0677 rad/s.
- **V_A não mudou com o novo M_C/M_D:** ele só depende de W, S, C_Lmax e
  n_max. Por isso as condições do item 2 são as mesmas.

**8. CG.**

- O C_Lα e o i_t usados são os do **CG dianteiro** (`fwd.avl`).
- No `aft.avl`, i_t = +1,306° com a asa do Hype: a EH passa a sustentar.
- O C_Lα do avião muda pouco entre os dois CGs.
- Falta decidir em qual CG simular o item 2. O dianteiro dá maior carga
  descendente na EH, logo maior sustentação na asa, e tende a ser o caso
  crítico para a flexão da asa.

---

### 1.5 Histórico que afeta este item

| Mudança | O que mudou | O que não mudou |
|---|---|---|
| **C_Lmin definido pelo professor** (C_Lmin = −0,80 fixo) | Antes era hipótese, −0,8·C_Lmax = −1,043. Muda só a linha de estol negativo: V_S⁻ vai de 102,3 para 116,9 m/s EAS (início) e de 85,6 para 97,7 (fim). | Pesos, V_S1, V_A, V_B, V_C, V_D, toda a rajada e o contorno positivo |
| **M_C/M_D definidos em sala** (M_C = MMO = 0,89; M_D = 0,96) | Antes: M_C = M_cr = 0,85 e M_D = 0,90. Mudam V_C (140,5 → 147,1 m/s EAS), V_D (148,8 → 158,7), V_B, todo o envelope de rajada e o C_Lα da rajada (6,754 → 7,059 rad⁻¹). | Pesos, V_S1 e V_A |
| **`b8f7de4` (22/10)**: `fwd.avl`/`aft.avl` viraram a asa com washout −7° e os `*_washout.avl` foram removidos | A primeira rodada foi com a asa reta (C_Lα = 6,735 rad⁻¹ em M 0,85, i_t = −3,429°). Diferença < 0,3% em C_Lα. | — |

A asa reta agora existe só como cópia local (`fwd_reta.avl`/`aft_reta.avl`,
no `.gitignore`).

---

### 1.6 Como rodar

```bash
cd designTool/lab06_cargas
python q1_envelope_voo.py         # roda designTool + AVL e grava tudo
python q1_envelope_voo.py --tex   # refaz figuras/tabelas a partir do JSON
```

O script ainda aceita `--clmax 1.3` ou `--clmax avl` para gerar variantes
em `resultados_q1/clmax_<tag>/`. Elas não entram no relatório final.

O AVL é chamado por `lab04_aero/avl_tools.py`, que agora escolhe o binário
pela plataforma: `AVL_package/avl337.exe` no Windows e `AVL_package/avl`
(nativo arm64) no macOS.

| Arquivo | Conteúdo |
|---|---|
| `resultados_q1/q1_envelope.json` | todos os dados de entrada e resultados |
| `resultados_q1/q1_pontos_vn.csv` | velocidades características (EAS, TAS, Mach, kt) |
| `resultados_q1/vn_inicio.png`, `vn_fim.png` | diagramas V-n (C_Lmax da asa do Hype, 1,320) |
| `tex_q1/tab_dados.tex` | tabela 1.1 em LaTeX (para o relatório) |
| `tex_q1/tab_velocidades.tex` | tabela 1.2 em LaTeX |

Parâmetros no topo do script: `CLMAX_FONTE`, `CLMIN`, `MMO`,
`DELTA_MD`.

---

## Item 2: AVL em $V_A$ e $n_{\max}$

Condição de manobra do envelope (canto A): $V_A$, $n_z = 2{,}5$, início e
fim do cruzeiro. Modelo `fwd.avl` vigente (CG dianteiro, `otim_au1_175` +
`otim_au1_225`, washout $-9^\circ$), aeronave **trimada** ($C_M = 0$ no profundor) e com taxa de arfagem $q = g(n_z-1)/V_{\mathrm{TAS}}$. O $C_L$
imposto no AVL é o $C_{L,\max}$ da seção crítica desta asa (**1,320**), o canto A do diagrama.

Arquivo único para o relatório: `tex_q2/item2_resultados.tex`
(tabelas + figura + texto). No Overleaf, `\input{item2_resultados}` e
copie `cl_cm_asa.png` para a mesma pasta.

Script: `q2_va_manobra.py`. Saídas em `resultados_q2/` e `tex_q2/`.

### 2.1 Pesos

| Grandeza | Início do cruzeiro | Fim do cruzeiro |
|---|---|---|
| Peso da aeronave | **261 172 kgf** (2 562 102 N) | **182 623 kgf** (1 791 530 N) |
| Peso da asa | 36 148 kgf (354 617 N) | 36 148 kgf (354 617 N) |
| Peso do combustível | 85 870 kgf (842 383 N) | 7 320 kgf (71 811 N) |
| Peso de cada MLG | 4 994 kgf (48 993 N) | 4 994 kgf (48 993 N) |
| Peso de cada motor (instalado) | 9 463 kgf (92 835 N) | 9 463 kgf (92 835 N) |

Asa, MLG e motores não mudam entre as duas massas. A diferença de peso é
o combustível de cruzeiro (Breguet).

### 2.2 Condição de voo e AVL

| Grandeza | Início | Fim |
|---|---|---|
| $V_A$ EAS / TAS | 143,9 / 258,2 m/s | 120,3 / 215,9 m/s |
| Mach | 0,870 | 0,728 |
| $n_z$ | 2,5 | 2,5 |
| $C_L$ alvo / AVL | 1,320 / 1,320 | 1,320 / 1,320 |
| $\alpha$ da fuselagem | 7,36° | 8,95° |
| $i_t$ | −0,167° | −0,167° |
| $\delta_e$ | −5,59° | −6,45° |
| $C_M$ | 0 | 0 |
| $q$ | 0,0570 rad/s | 0,0682 rad/s |
| $qc/2V$ (pedido = AVL) | 0,00076 | 0,00109 |

| Força | Início | Fim |
|---|---|---|
| Sustentação da asa | 6 258 196 N (637 940 kgf) | 4 305 316 N (438 870 kgf) |
| Sustentação da EH | −55 931 N (−5 701 kgf) | +6 562 N (+669 kgf) |
| $n_z W$ | 6 405 254 N | 4 478 824 N |
| $C_L\,q_\infty S$ | 6 405 239 N | 4 478 813 N |

$C_L q_\infty S$ fecha com $n_z W$. Asa + EH ficam ~4 % abaixo: a
diferença é fuselagem e naceles, que o `fs` não integra.

### 2.3 Distribuição na asa

![Distribuição de $c_\ell$ e $c_m$ no $c/4$](resultados_q2/cl_cm_asa.png)

- As duas curvas de $c_\ell$ quase coincidem: o $C_L$ é o mesmo.
- O $\alpha$ maior no fim do cruzeiro acompanha o Mach menor (menos
  $C_{L\alpha}$ por compressibilidade).
- $c_\ell$ vai de 1,02 na raiz a um máximo de 1,47 (início, $\eta \approx 0{,}73$)
  e 1,44 (fim, $\eta \approx 0{,}61$), e cai na ponta.
- $c_m$ no $c/4$ fica em torno de −0,16 na raiz no início e −0,13 no fim.
- A EH sustenta para baixo no início (56 kN) e para cima no fim (7 kN). O i_t de −0,17° quase não carrega a cauda.
- O $C_L$ imposto é o da seção crítica, 1,320. O canto A é o estol da asa.

### 2.4 Como rodar

```bash
cd designTool/lab06_cargas
python q2_va_manobra.py         # AVL + figura + JSON + tex_q2/item2_resultados.tex
python q2_va_manobra.py --tex   # só refaz o arquivo do relatório a partir do JSON
```

| Arquivo | Conteúdo |
|---|---|
| `tex_q2/item2_resultados.tex` | **arquivo único para o relatório** (tabelas, figura e texto) |
| `tex_q2/cl_cm_asa.png` | cópia da figura, para colar no Overleaf junto com o `.tex` |
| `resultados_q2/q2_va_manobra.json` | pesos, forças e solução do AVL |
| `resultados_q2/strips_inicio.csv`, `strips_fim.csv` | $c_\ell$ e $c_m$ no $c/4$ por faixa |
| `resultados_q2/cl_cm_asa.png` | figura da distribuição |

---

## Item 3: Diagramas de esforços da asa

Cargas e esforços na semi-asa nas duas condições do item 2 ($V_A$,
$n_z = 2{,}5$, mesmo caso AVL com o $C_{L,\max}$ da asa vigente = **1,320**).
O script roda de novo o mesmo caso do item 2 para ler as faixas completas
(área de cada faixa) e confere que $C_L$, $\alpha$, $c_\ell$ e $c_m$ saem
idênticos aos de `resultados_q2/strips_*.csv`.

**Relatório (Overleaf):** a seção 3 do `main.tex` é o conteúdo de
`tex_q3/item3_resultados.tex` (a partir do `\section`), com as 14 figuras de
`tex_q3/resultados_esforcos/` na pasta `resultados_esforcos/` do projeto.
Nomes e labels seguem o esqueleto que a equipe montou no Overleaf. A seção
traz só condições de voo, valores de referência e figuras; as referências
(eixo, sinais, posições) estão nas legendas.

Script: `q3_esforcos_asa.py`. Saídas em `resultados_q3/` e `tex_q3/`.

### 3.1 Hipóteses

| Carga | Como entra |
|---|---|
| Sustentação | $L'(y) = q_\infty c_\ell A_{\mathrm{faixa}}/\Delta y$, por faixa do AVL. $\Delta y$ é a largura **projetada em y**: a área do AVL é medida no painel com diedro de 4,5°, então $L' = q_\infty c\,c_\ell/\cos\Gamma$ |
| Peso estrutural da asa | $W_{asa}/2$ por semi-asa, proporcional à corda, de $y = 0$ até a ponta (inclui o trecho dentro da fuselagem) |
| Combustível | $W_{fuel}/2$ por semi-asa, proporcional à corda, no tanque do DT: $0 \le y \le 0{,}98\,b/2$ |
| Motor | concentrado em $y_n = 9{,}92$ m, CG em $x_n + 0{,}5L_n = 22{,}45$ m (como no `weight.py`) |
| MLG | um por semi-asa, em $y_{mlg} = 6{,}95$ m. **Recolhido em cruzeiro:** a carga entra pelo munhão, na longarina traseira (60% da corda, $x = 28{,}16$ m), e não no $x_{mlg} = 31{,}47$ m do DT, que é a roda baixada e cai no bordo de fuga |
| Inércia | peso × $n_z = 2{,}5$, para baixo (arfagem constante, sem aceleração angular) |

- **Tanque corrigido em 07/12 (cargas não recalculadas):** o tanque do
  `my_airplane` passou a ir de $0$ a $0{,}95\,b/2$ e de 19,6% a 60% da corda.
  As cargas desta pasta foram calculadas com o tanque antigo ($0{,}98\,b/2$,
  20–60%). Com o mesmo $W_{fuel}$, o combustível fica um pouco mais para
  dentro: o centroide da distribuição proporcional à corda cai de
  $0{,}385$ para $0{,}378$ da semi-envergadura. Isso reduz o alívio de
  fletor na raiz em cerca de 260 kN·m (estimativa com $n_z = 2{,}5$, início
  do cruzeiro), cerca de +1,3% sobre os 19 552 kN·m. O centroide na corda
  passa de 40% para 39,8%, efeito desprezível no torçor.
- **Eixo do torçor:** 40% da corda local, no meio da caixa do tanque
  (20–60%), que faz o papel das longarinas. O CG da asa (DT: 40% da corda)
  e o centroide do tanque também ficam a 40%, então **asa e combustível
  não geram torção**. Constante `EIXO_C`.
- **Torçor aerodinâmico:** $t = q_\infty c^2 [c_{m,c/4} + 0{,}15\,c_\ell]/\cos\Gamma$
  (a sustentação atua no $c/4$, 15% da corda à frente do eixo).
- **Braços das cargas concentradas até o eixo**, medidos na própria
  estação da carga:
  - motor 6,04 m **à frente** → −1,40 MN·m (pica);
  - MLG 1,65 m **atrás** → +0,20 MN·m (cabra). Constante `XMLG_C`.
- **Integração:** ao longo de $y$, da ponta para a raiz, numa malha de
  6 400 células (~5 mm). As cargas concentradas entram como degraus.
  $T(y)$ é o torque que a parte externa transmite pela seção $y$, em torno
  do eixo local; não é um momento em relação à raiz.
- **Sinais:** forças para cima positivas, fletor positivo levantando a
  ponta, torçor positivo cabrando (eixo $+y$ do AVL).

### 3.2 Resultados

| Esforço | Início do cruzeiro | Fim do cruzeiro |
|---|---|---|
| Sustentação da semi-asa | 3 129 kN | 2 153 kN |
| Cortante na raiz ($y = 0$) | **1 279 kN** | **1 265 kN** |
| Fletor na raiz | **19 552 kN·m** | **18 425 kN·m** |
| Torçor na raiz | **+794 kN·m** | **+365 kN·m** |
| Cortante na junção ($y = 2{,}98$ m) | 1 121 kN | 1 080 kN |
| Fletor na junção | 15 971 kN·m | 14 928 kN·m |
| Torçor na junção | +684 kN·m | +224 kN·m |
| Torçor máximo (logo por fora do motor) | +1 176 kN·m | +855 kN·m |
| Torçor mínimo (logo por dentro do motor) | −225 kN·m | −547 kN·m |

Parcelas na raiz, início do cruzeiro:

| Parcela | Cortante | Fletor | Torçor |
|---|---|---|---|
| Aerodinâmica | +3 129 kN | +41 093 kN·m | +1 993 kN·m |
| Asa estrutural | −443 kN | −5 489 kN·m | 0 |
| Combustível | −1 053 kN | −12 898 kN·m | 0 |
| Motor | −232 kN | −2 302 kN·m | −1 402 kN·m |
| MLG | −122 kN | −851 kN·m | +203 kN·m |

![Cargas, início](resultados_q3/cargas_inicio.png)
![Cargas, fim](resultados_q3/cargas_fim.png)
![Esforços](resultados_q3/esforcos_asa.png)

- **Alívio de combustível:** no início do cruzeiro, o combustível tira
  12,9 MN·m do fletor da raiz. O fletor do início fica 6% acima do do fim.
- **Torçor:** na raiz fica cabrador (+794 kN·m no início, +365 kN·m no fim).
  O motor ainda introduz um degrau picador de 1,40 MN·m, pelo braço de 6 m
  da nacele.

### 3.3 Verificações (impressas pelo script)

- AVL refeito idêntico ao item 2: $\Delta C_L$, $\Delta\alpha$,
  $\Delta c_\ell$ e $\Delta c_m$ = 0.
- Faixas projetadas cobrem $0 \le y \le b/2$. Folga interna < 0,3 mm
  (arredondamento da saída do AVL), extremos a 3–4 mm.
- $\int L'\,dy$ fecha com $L_{asa}/2$ do item 2 a $1\times10^{-4}$.
- Cortante na raiz = $L/2 - n_z(W_{asa}/2 + W_{fuel}/2 + W_{motor} + W_{mlg})$,
  exato.
- $V$, $M$ e $T$ nulos na ponta.

### 3.4 Sensibilidade e pontos em aberto

Cortante e fletor não dependem do eixo do torçor nem do $x$ do trem; só o
torçor depende.

**1. Eixo do torçor** (trem no bordo de fuga, versão anterior), torçor na
raiz em kN·m:

| Eixo | Início | Fim |
|---|---|---|
| c/4 (25%) | +73 | −394 |
| 35% | +806 | +377 |
| 40% | +1 173 | +762 |
| 45% | +1 539 | +1 147 |

Cada 5% de corda muda o torque aerodinâmico na raiz em ~1 MN·m. Com a
linha de c/4, a sustentação passa a atuar sobre o eixo, o torque
aerodinâmico vira só o $c_m$ (de picar) e asa e combustível passam a cabrar.

**2. Posição do trem**, em kN (cortante) e kN·m (fletor e torçor):

| Trem | V raiz início | M raiz início | T raiz início | T raiz fim |
|---|---|---|---|---|
| Roda baixada ($x_{mlg}$ do DT, bordo de fuga) | 1 217 | 19 350 | +1 173 | +762 |
| **Munhão a 60% (adotado)** | 1 217 | 19 350 | **+767** | **+357** |
| Sem trem na asa (todo na fuselagem) | 1 340 | 20 201 | +565 | +154 |

Tirar o trem da asa aumenta o fletor na raiz em 4,4% (o trem alivia a asa).

**3. Enflechamento.** O eixo a 40% é uma reta da raiz à ponta, com 33,7° de
enflechamento. Uma carga em cima do eixo enflechado só gera flexão; a
torção projetada nesse eixo é o mesmo diagrama vezes cos 33,7° = 0,83.

**4. Ficam de fora:** a tração do motor (offset vertical $z_n$), a
sustentação da nacele (superfície própria no AVL) e o $c_m$ positivo de
ponta ($\eta > 0{,}92$, artefato da treliça de vórtices, já comentado no
item 2).

**5. Combustível proporcional à corda**, como pede o roteiro. Proporcional
ao volume do tanque ($\propto c^2$) concentraria mais combustível na raiz e
reduziria o alívio no fletor.

### 3.5 Como rodar

```bash
cd designTool/lab06_cargas
python q3_esforcos_asa.py         # AVL + figuras + CSV + JSON + tex_q3/item3_resultados.tex
python q3_esforcos_asa.py --tex   # só refaz o arquivo do relatório a partir do JSON
```

Depende de `resultados_q2/q2_va_manobra.json` e `strips_*.csv`: rode o
item 2 antes se ele mudar.

| Arquivo | Conteúdo |
|---|---|
| `tex_q3/item3_resultados.tex` | **seção 3 do relatório** (condições de voo, referências, 14 figuras), igual à do Overleaf |
| `tex_q3/resultados_esforcos/*.png` | as 14 figuras do relatório, uma por grandeza e condição |
| `resultados_q3/q3_esforcos_asa.json` | hipóteses, cargas, esforços na raiz e junção por parcela, verificações |
| `resultados_q3/cargas_inicio.csv`, `cargas_fim.csv` | por faixa: $L'$, inércia da asa e do combustível, torçor aerodinâmico [N/m, N·m/m] |
| `resultados_q3/esforcos_inicio.csv`, `esforcos_fim.csv` | $V$, $M$, $T$ a cada ~5 cm |
| `resultados_q3/cargas_*.png`, `esforcos_asa.png` | figuras de conferência (painéis combinados) |
