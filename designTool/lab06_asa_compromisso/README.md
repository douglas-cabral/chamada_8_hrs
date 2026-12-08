# Asa de compromisso: cruzeiro × C_Lmax (NJ-0502)

Esta pasta é separada das outras. Ela não altera o Lab 03, o Lab 04, o
`lab06_perfis_clmax/` (Magrinho) nem o `AVL_package/` oficial. Também não
altera o V-n da Atividade 06.

## 0. Resumo

**Objetivo.** Hoje temos duas asas, cada uma com um defeito:

- **A asa entregue** usa o perfil do Lab 03 em toda a envergadura, com
  washout de −7°. Ela é ótima no cruzeiro transônico, mas o AVL dá C_Lmax de
  **1,074**. Com esse valor, V_A fica acima de V_D no início do cruzeiro.
- **A asa do Magrinho** usa `raiz2_cm06` na raiz, `ponta2_cm14` na região
  externa e washout de −9°. Ela chega a **1,330**, mas os perfis foram
  otimizados só para o cℓ_max do XFOIL. No Euler do Lab 03 (M 0,85, cℓ_ref)
  o arrasto de onda deles é **2,3 vezes** o do perfil do Lab 03.

O objetivo era achar uma asa intermediária, **sem quebra na planta**: C_Lmax
bem acima do entregue, ainda que abaixo do do Magrinho, e cruzeiro bem melhor
que o do Magrinho.

**Resultado:**

| | Entregue (Lab 04) | Magrinho | **Compromisso (esta pasta)** |
|---|---|---|---|
| Perfil da raiz (y = 0 e 2,98 m) | Lab 03 | `raiz2_cm06` | **`otim_au1_175`** |
| Perfil da região externa (y ≥ 21,01 m) | Lab 03 | `ponta2_cm14` | **`otim_au1_225`** |
| Washout (linear, 0° na raiz) | −7° | −9° | **−9°** |
| **C_Lmax trimado, CG dianteiro (AVL)** | 1,074 | 1,330 | **1,320** |
| C_Lmax trimado, CG traseiro | 1,109 | 1,372 | **1,363** |
| **Arrasto de onda da asa vs Lab 03** (Euler, M 0,85) | 0 | **+129%** | **+11,5%** |
| CD de cruzeiro no AVL (induzido + trimagem) | 0,02084 | 0,02046 | 0,02103 |
| e de cruzeiro | 0,798 | 0,704 | 0,742 |
| V_A no início do cruzeiro (EAS) | 159,5 m/s (> V_D) | 143,3 m/s | **143,9 m/s (< V_C = 147,1)** |

Em uma linha: a asa de compromisso perde **0,75%** de C_Lmax em relação à do
Magrinho e tem **1/11 do acréscimo de arrasto de onda** dela. Ela continua acima dos
1,304 do designTool, que é o valor usado no V-n.

Os `.avl` prontos ficam em **[`avl_final/`](avl_final/)**: `fwd.avl`,
`aft.avl` e os `.dat`. Os números completos estão em
[`resultados/final.json`](resultados/final.json).

![Frente de Pareto](resultados/figuras/pareto.png)

---

## 1. O que veio dos labs

| Lab | O que este estudo usa dele |
|---|---|
| Labs 01–02 (designTool) | Ponto de projeto (`ponto_projeto.json`): M 0,85, cℓ_ref = 0,471 no meio do cruzeiro, V2 (M 0,253), Re por metro de corda e o **C_Lmax de asa limpa do designTool, 1,304**. |
| Lab 03 (perfil, Euler) | Perfil da equipe, saído de SLSQP + adjunto no `eulerblock.exe` (min cd em M 0,85, cℓ = cℓ_ref, (t/c)_max ≥ 0,12, batentes Al ≤ −0,05 e Au ≥ 0,05). O relatório (Atividade 6) mostrou que o arrasto de onda depende sobretudo da metade traseira do perfil. A formulação é reaproveitada sem mudanças na Seção 4. |
| Lab 04 (asa, AVL) | Método da seção crítica com o cℓ_max do XFOIL em cada faixa, i_t que zera o profundor no cruzeiro, CG dianteiro e traseiro, livre e trimado. O washout de −7° foi escolhido pelo requisito de decolagem e deu C_Lmax de 1,074. |
| Atividade 06 (V-n) | Com C_Lmax < 1,085, V_A > V_D. Com C_Lmax < 1,262, V_A > V_C. O V-n entregue assumiu 1,304. |
| `lab06_perfis_clmax/` (Magrinho) | Perfis com cℓ_max alto, a cadeia AVL com um perfil por seção (`asa_avl.py`) e a convenção de **fuselagem nivelada no cruzeiro** (o `ANGLE` é recalculado para cada asa). |

**Conferência da cadeia.** A asa entregue foi rodada nesta cadeia com o
`ANGLE` de 4,5° do Lab 04. Os resultados batem com o Lab 04: i_t = −1,143°,
CD = 0,02084 e e = 0,798 são idênticos. O C_Lmax trimado sai **1,080**,
contra 1,074 no Lab 04 (+0,6%). A diferença vem de pequenos detalhes do
procedimento no XFOIL. Por isso a regra de escolha da Seção 5 usa margem de
1%.

## 2. Por que a asa do Magrinho perde no cruzeiro

O Magrinho deixou o cruzeiro transônico como pendência (o Euler só roda no
Windows). Rodei o Euler com a mesma malha e o mesmo solver do `find_alpha` do
Lab 03:

| Perfil | Au1 (raio do BA, r/c = Au1²/2) | t/c | arqueamento | cd Euler | Δ vs Lab 03 | cm | cℓ_max XFOIL, 2 m → 10 m |
|---|---|---|---|---|---|---|---|
| Lab 03 | 0,125 (r/c 0,0078) | 0,122 | −1,2% | 0,05395 | — | −0,164 | 1,532 → 1,785 |
| `raiz2_cm06` | 0,244 (0,0299) | 0,135 | +2,1% | 0,11248 | **+108%** | −0,232 | 2,075 → 2,348 |
| `ponta2_cm14` | 0,247 (0,0304) | 0,130 | +3,7% | 0,13211 | **+145%** | −0,282 | 2,129 → 2,397 |

Esses perfis são mais grossos (13–13,5% contra 12,2%) e têm arqueamento
traseiro forte. Em M 0,85 isso gera choque forte no extradorso. No
`ponta2_cm14` o cd quase não muda com o cℓ (Seção 7), sinal de que o choque
domina o arrasto. Ponderando pela área exposta governada por cada perfil
(0,43 para a raiz e 0,57 para o externo, ver `pareto.py`), a asa dele tem
**+129%** de arrasto de onda.

## 3. Primeira tentativa: interpolar Lab 03 ↔ Magrinho (descartada)

O `familia.py` interpola os coeficientes CST em duas partes independentes:

- frente: coeficientes 1–2 de cada superfície (BA e parte dianteira), peso `tf`;
- trás: coeficientes 3–4 (metade traseira e BF), peso `tr`.

A grade foi de 5 × 5 pontos para cada perfil do Magrinho, todos rodados no
Euler e no XFOIL:

| Família `raiz2_cm06`, corda de 10 m | cℓ_max | Δcd de onda |
|---|---|---|
| Lab 03 (tf = tr = 0) | 1,785 | — |
| só a frente (tf = 1, tr = 0) | 2,255 (**84% do ganho**) | +72% |
| só a traseira (tf = 0, tr = 1) | 1,919 (24% do ganho) | +99% |
| tf = 0,25, tr = 0 | 2,047 | +12% |

Conclusões:

1. O ganho de cℓ_max está quase todo no **bordo de ataque**. A metade
   traseira custa muito arrasto e dá pouco cℓ_max. Isso confirma a Atividade 6
   do Lab 03.
2. Mesmo só a frente sai cara, porque a interpolação muda a espessura e a
   curvatura sem reajustar o resto do perfil. No AVL, as asas montadas com
   esses perfis ficaram longe da frente de Pareto (pontos `*_fXXX_t000` na
   figura). Exemplo: `ponta2_cm14_f075` na região externa satura em C_Lmax
   1,27 com +19,5% de onda.

## 4. Reotimização no Euler com raio de bordo de ataque mínimo

O `otimiza_euler.py` usa **a formulação e o otimizador do Lab 03**
(`03_optimize/optimize.py`: SLSQP, gradiente adjunto do `eulerblock.exe`,
cℓ = cℓ_ref, KS (t/c)_max ≥ 0,12, (t/c)_min ≥ 0,01, batentes do professor).
A única mudança é o batente inferior de **Au1**, que controla o raio do BA.
O Lab 03 saiu com Au1 = 0,125. Aqui o Au1 mínimo foi elevado e o otimizador
reorganiza o resto do perfil para o menor cd possível com esse BA:

| Perfil | Au1 mín. | r/c do BA | cd Euler | Δ vs Lab 03 | cℓ_max 2 m | cℓ_max 10 m | arqueamento | cm |
|---|---|---|---|---|---|---|---|---|
| Lab 03 | 0,125 | 0,0078 | 0,05395 | — | 1,532 | 1,785 | −1,2% | −0,164 |
| `otim_au1_150` | 0,150 | 0,0113 | 0,05564 | +3,1% | 1,714 | 2,026 | −0,7% | −0,174 |
| `otim_au1_175` | 0,175 | 0,0153 | 0,05759 | +6,7% | 1,806 | 2,132 | +0,5% | −0,177 |
| `otim_au1_200` | 0,200 | 0,0200 | 0,05982 | +10,9% | 1,883 | 2,171 | +0,7% | −0,182 |
| `otim_au1_225` | 0,225 | 0,0253 | 0,06206 | +15,0% | 1,941 | 2,181 | +0,9% | −0,186 |

Para o mesmo ganho de cℓ_max, esses perfis **dominam** a família da Seção 3.
Na corda de 10 m, o `otim_au1_225` dá 2,181 com +15%. Os pontos da família com
cℓ_max equivalente custam de +34% a +49%. Todos têm t/c de 0,122 e cm entre
−0,174 e −0,186, perto do Lab 03 (−0,164). Os do Magrinho ficam entre −0,23
e −0,28.

A rodada com Au1 = 0,250 ficou instável e foi descartada.

![Perfis](resultados/figuras/perfis.png)

## 5. Varredura de asas no AVL e regra de escolha

O `estudo_asa.py` usa a cadeia do Magrinho, que é a do Lab 04 com um perfil
por seção:

- Seções da Wing em y = 0 | 2,98 | 21,01 | 21,65 | 28,66 | 31,84 m.
- As duas primeiras recebem o perfil da raiz e as quatro externas o perfil da
  região externa.
- O AVL interpola linearmente entre 2,98 e 21,01 m. A planta é a mesma.
- Washout linear de 0° na raiz até ε na ponta.

Foram 3 rodadas, com 101 casos (asa × washout) no total. Elas combinam
Lab 03 / família / `otim_au1_*` na raiz e na região externa, com ε de −5° a
−11°. Tudo está em `resultados/asa/` e `resultados/pareto.csv`.

**Regra de escolha** (`configuracao_final.py`): **menor arrasto de onda**
entre as asas que atendem as duas condições abaixo.

- **C_Lmax trimado, CG dianteiro ≥ 1,01 × 1,304 = 1,317.** É o valor do V-n
  com 1% de margem para a diferença entre esta cadeia e a do Lab 04.
- **CD de cruzeiro no AVL ≤ 1,01 × 0,02084 = 0,02105.** O induzido mais a
  trimagem não podem piorar mais que 1% em relação ao Lab 04. Sem esse limite,
  a regra iria para ε = −10° ou −11°, com e ≈ 0,71.

A única asa que atende as duas condições com o menor arrasto de onda é
**`otim_au1_175` + `otim_au1_225`, −9°**.

Alternativas próximas, caso a equipe queira outro equilíbrio:

| Asa | ε | C_Lmax | Onda | CD AVL | e | η do estol | Comentário |
|---|---|---|---|---|---|---|---|
| **175 + 225 (escolhida)** | −9° | **1,320** | +11,5% | 0,02103 | 0,742 | 0,77 | atende as duas condições |
| 150 + 225 | −9° | 1,310 | +9,9% | 0,02095 | 0,746 | 0,54 | passa de 1,304 por só 0,4%; o estol vai para dentro |
| 175 + 200 | −9° | 1,302 | +9,1% | 0,02118 | 0,734 | 0,77 | abaixo de 1,304 |
| 225 + 225 (perfil único) | −8° | 1,314 | +15,0% | 0,02093 | 0,745 | 0,77 | um perfil só, mas mais onda |
| 175 + 225 | −10° | 1,330 | +11,5% | 0,02146 | 0,718 | 0,54 | **iguala o C_Lmax do Magrinho**, mas e cai e o CD fica 3% acima do Lab 04 |
| Lab 03 + 225 | −8° | 1,269 | +8,6% | 0,02053 | 0,767 | 0,52 | a raiz do Lab 03 limita o C_Lmax em ~1,27 |

Washout acima de −9° traz pouco ganho. O estol migra para dentro (η ≈ 0,5) e
o CD de cruzeiro sobe rápido.

## 6. Asa final

**Perfis (CST, N1 = 0,5, N2 = 1, x = [Al1..Al4, Au1..Au4]):**

```
otim_au1_175 (raiz):    Al = [-0.19604, -0.08016, -0.26323, -0.05000]
                        Au = [ 0.17500,  0.06210,  0.27881,  0.14767]
otim_au1_225 (externo): Al = [-0.15536, -0.08000, -0.22576, -0.05000]
                        Au = [ 0.22500,  0.05991,  0.31266,  0.14819]
```

Os valores completos, sem arredondamento, estão em
`resultados/perfis_extra.json` e `resultados/final.json`. As coordenadas
estão nos `.dat` de `avl_final/`.

| | `otim_au1_175` | `otim_au1_225` | Lab 03 |
|---|---|---|---|
| t/c máx. (posição) | 0,122 (20,6%) | 0,122 (20,6%) | 0,122 (22,2%) |
| t em 20 / 40 / 60% | 0,1067 / 0,1178 / 0,1058 | 0,1079 / 0,1178 / 0,1053 | 0,1046 / 0,1177 / 0,1066 |
| α no cℓ_ref (Euler) | 1,21° | 0,66° | 1,79° |
| cm0 XFOIL (10 m) | −0,0275 | −0,0305 | −0,0264 |

**Geometria da asa** (`avl_final/fwd.avl`): planta do Lab 04, `ANGLE`
6,678°. Torção nas seções: 0 | −0,84 | −5,94 | −6,12 | −8,10 | −9,00°.

| AVL | CG dianteiro | CG traseiro (com o ANGLE do dianteiro) |
|---|---|---|
| i_t (δe = 0 no cruzeiro) | −0,167° | +1,306° |
| C_Lmax livre | 1,352 | 1,365 |
| **C_Lmax trimado** | **1,320** | **1,363** |
| α de estol | 11,6° | 11,6° |
| δe no estol trimado | −6,4° | −0,4° |
| η do início do estol / planalto | 0,77 / 0,45–0,88 | 0,77 / 0,45–0,88 |
| CD de cruzeiro, e | 0,02103, 0,742 | 0,02106, 0,780 |

![Distribuição no estol](resultados/figuras/estol_final.png)

**V-n**, com as mesmas fórmulas e pesos do `lab06_cargas/q1_envelope_voo.py`:

| | Início do cruzeiro | Fim do cruzeiro |
|---|---|---|
| V_A (EAS) | **143,9 m/s** | 120,3 m/s |
| V_C / V_D | 147,1 / 158,7 m/s | 147,1 / 158,7 m/s |
| C_Lmax mínimo para V_A ≤ V_C | 1,262 (margem de 4,6%) | 0,882 |

O V-n da Atividade 06 foi feito com 1,304. Com 1,320, V_A cai cerca de 0,8
m/s. **O envelope não muda de forma.**

## 7. Fora do ponto de projeto (polar Euler)

O cℓ de cruzeiro vai de ~0,55 (início, W_ini) a ~0,39 (fim). O cℓ_ref é o do
meio do cruzeiro. Rodei a polar com o `polar_euler.py`, de α_ref − 1,5° a
α_ref + 1,0°, e interpolei o cd:

| cd Euler | cℓ 0,39 | cℓ 0,471 | cℓ 0,55 |
|---|---|---|---|
| Lab 03 | 0,04679 | 0,05395 | 0,06469 |
| `otim_au1_175` | 0,04986 | 0,05760 | 0,06845 |
| `otim_au1_225` | 0,05361 | 0,06206 | 0,07320 |
| `raiz2_cm06` | 0,10699 | 0,11248 | 0,11982 |
| `ponta2_cm14` | 0,13472 | 0,13419 | 0,13370 |
| **Asa de compromisso** (0,43/0,57) | **+11,1%** | **+11,5%** | **+10,0%** |
| Asa do Magrinho | +162% | +131% | +97% |

A penalidade da asa de compromisso fica estável em 10–11% em todo o
cruzeiro. Os perfis novos se comportam como o do Lab 03: o cd sobe com o cℓ
na mesma proporção. Já os do Magrinho estão dominados pelo choque em todo o
intervalo.

## 8. Ressalvas (ler antes do relatório)

1. **`ANGLE` de 6,68° em vez de 4,5°.** Isso vem da convenção de fuselagem
   nivelada no cruzeiro, a mesma do Magrinho e da pendência do próprio Lab 04
   (o README do Lab 04 já estimava cerca de 6,5° para −7°). Com os perfis do
   Lab 03, que têm pouco arqueamento, qualquer asa torcida precisa desse
   ângulo. O Magrinho fica em 5,18° porque os perfis dele são muito mais
   arqueados. **A atitude na decolagem e no pouso (tail strike) não foi
   verificada.**
2. **Profundor no estol trimado com CG dianteiro: −6,4°.** A asa entregue
   (fuselagem nivelada) fica em −4,1° e a do Magrinho em −5,8°. A autoridade
   do profundor ainda não foi verificada.
3. **O estol começa em η = 0,77**, dentro da faixa do aileron (η de 0,68 à
   ponta), como no Lab 04 e na asa do Magrinho. O planalto vai de 0,45 a
   0,88. Tirar o estol do aileron exige mudar o afilamento, e a planta ficou
   fora do escopo.
4. **Espessura em 60% da corda** um pouco abaixo da do Lab 03: 0,1058 e
   0,1053 contra 0,1066 (−0,8% e −1,2%). Em 20% e 40% ela é igual ou maior.
   A restrição do Lab 03 é só sobre (t/c)_max. Se a longarina traseira
   exigir t ≥ t_Lab03, basta acrescentar essa restrição no `otimiza_euler.py`.
5. **O Euler é 2D, em M 0,85, sem enflechamento**, como no Lab 03. O "arrasto
   de onda da asa" é um indicador relativo, a média por área, e não o CD de
   onda real da asa enflechada.
6. **CD do AVL: +0,9% em relação ao Lab 04** (0,02103 contra 0,02084, dentro
   do limite). Na comparação com a asa entregue na mesma convenção (fuselagem
   nivelada, −7°: 0,02065, e = 0,765), a diferença é de +1,8%. O e cai
   porque o washout passa de −7° para −9°.
7. **Polar ainda em ponto único de Mach.** A robustez em Mach, discutida na
   Atividade 7 do Lab 03, não foi estudada.

## 9. Ficha para comparar com o outro estudo

Mesmas métricas e mesma convenção (fuselagem nivelada no cruzeiro, método da
seção crítica do Lab 04, Euler do Lab 03 com a malha do `find_alpha`):

| Métrica | Valor |
|---|---|
| Perfis (raiz / região externa) | `otim_au1_175` / `otim_au1_225` (CST na Seção 6) |
| Washout | −9° linear (0° na raiz) |
| ANGLE / i_t (fwd, aft) | 6,678° / −0,167°, +1,306° |
| C_Lmax trimado fwd / aft | 1,3195 / 1,3626 |
| C_Lmax livre fwd / aft | 1,3523 / 1,3647 |
| α de estol / η / δe no estol (fwd) | 11,6° / 0,77 / −6,4° |
| CD de cruzeiro no AVL / e (fwd) | 0,02103 / 0,742 |
| cd Euler, raiz / externo (M 0,85, cℓ 0,471) | 0,05759 / 0,06206 |
| Arrasto de onda da asa vs Lab 03 (0,43·raiz + 0,57·externo) | +11,5% (Magrinho: +129%) |
| cℓ_max XFOIL raiz (10 m) / externo (2 m) | 2,132 / 1,941 |
| V_A no início do cruzeiro | 143,9 m/s EAS (< V_C 147,1) |

Na mesma cadeia, a asa entregue com o ANGLE de 4,5° do Lab 04 dá 1,080 /
0,02084 / 0,798. Com a fuselagem nivelada, dá 1,066 / 0,02065 / 0,765. Vale
conferir se o outro estudo bate com esses números antes de comparar as asas.

## 10. Arquivos e como rodar

Só Windows (`eulerblock.exe`, `xfoil.exe`, `avl337.exe`). As threads de BLAS
ficam fixadas em 1 dentro do `comum.py`. Com 16 processos, cada um com
~1 GB de buffer do OpenBLAS, mais o AVL, o arquivo de paginação estoura.
Use `--proc` entre 8 e 12.

| Arquivo | Função |
|---|---|
| `comum.py` | caminhos, constantes, perfis de referência, wrappers do Euler (`euler_cruzeiro`) e do XFOIL |
| `avaliador.py` | avaliação em paralelo com cache (`resultados/cache_euler.json`, `cache_clmax.json`) |
| `familia.py` | família Lab 03 ↔ Magrinho (frente/trás), Seção 3 |
| `otimiza_euler.py` | otimização do Lab 03 com Au1 mínimo, Seção 4 |
| `registra_otim.py` | registra os ótimos como `otim_au1_XXX` em `resultados/perfis_extra.json` |
| `asa.py` | adaptador da cadeia AVL do Magrinho (modelos em `avl_modelos/`, fora do git) |
| `estudo_asa.py` | varredura de asas × washout, com cache por caso em `resultados/asa/` |
| `pareto.py` | tabela (`resultados/pareto.csv`) e frente de Pareto |
| `configuracao_final.py` | regra de escolha, casos fwd/aft, `avl_final/` e `resultados/final.json` |
| `polar_euler.py` | polar Euler fora do cℓ_ref, Seção 7 |
| `figuras.py` | `perfis.png` e `estol_final.png` |

Ordem completa (os caches tornam as reexecuções instantâneas):

```
python avaliador.py                                   # Lab 03 + perfis do Magrinho
python familia.py raiz2_cm06 ; python familia.py ponta2_cm14
python otimiza_euler.py 0.150 --maxiter 40            # idem 0.175, 0.200, 0.225 (~horas cada)
python registra_otim.py
python estudo_asa.py --lista resultados/lista_referencias.txt --washouts -5,-7,-9,-11 --proc 8
python estudo_asa.py --lista resultados/lista_rodada1.txt --washouts -5,-7,-9,-11 --proc 8
python estudo_asa.py --lista resultados/lista_rodada2.txt --washouts -5,-6,-7,-8,-9 --proc 8
python estudo_asa.py --lista resultados/lista_rodada3.txt --washouts -8,-9,-10 --proc 8
python pareto.py
python configuracao_final.py                          # ou: python configuracao_final.py raiz ponta washout
python polar_euler.py lab03 otim_au1_175 otim_au1_225 raiz2_cm06 ponta2_cm14
python figuras.py
```

Para rodar o AVL na asa final, entre em `avl_final/` e use o
`avl337.exe` do `AVL_package/`. **O i_t da EH é a variável de projeto `it`
do `.avl` e começa em 0.** Ela precisa ser setada no menu `de`, como no
`lab04_aero/avl_tools.py`. Sem isso, o cruzeiro sai errado: com δe = +1,07°
e CD = 0,02164. O controle de trimagem é o `d4` (elevator); o `d1` é o flap.
Cruzeiro trimado com CG dianteiro:

```
load fwd.avl
oper
m
mn 0.85
(enter)
de
1 -0.1668788        (aft.avl: 1 1.3061816)
(enter)
a c 0.4702
d4 pm 0
x
ft                  -> Alpha 0.009, CDtot 0.02103, CDind 0.00775, elevator -0.001
```
