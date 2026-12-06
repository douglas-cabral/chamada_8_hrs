# Reotimização do perfil para C_Lmax (NJ-0502)

> **Histórico (movido para `_historico/` em 05/12).** Este estudo levou à
> escolha da asa do Hype (`otim_au1_175` + `otim_au1_225`, washout −9°,
> C_Lmax 1,320, cd de Euler 0,0601), que é a asa do relatório final. **O
> `f050` da seção 5.4 não foi adotado** (cd de Euler 0,0829). A definição da
> asa final está em `asa_padrao/` e os modelos em `AVL_package/`. Os scripts
> daqui calculam caminhos relativos à pasta antiga (`designTool/lab06_perfis_clmax/`)
> e precisam de ajuste para rodar de novo. A pasta de rascunho `_euler_tmp/`
> foi apagada.

Estudo feito para a Atividade 06. A pasta é separada e não mexe no Lab 03,
no Lab 04 nem no `AVL_package/` oficial.

## 0. Resumo

**Objetivo.** O envelope V-n (Atividade 06, item 1) usa o C_Lmax de asa limpa
do designTool, **1,304**. Pelo método da seção crítica no AVL (Lab 04), a asa
oficial (perfil do Lab 03, washout −7°) só entrega **1,07**. A tarefa era
reotimizar o perfil, podendo usar perfis diferentes na raiz e na ponta (torção
aerodinâmica) além do washout, até o AVL dar C_Lmax ≥ 1,304.

**Asa vigente:** a do Hype, `otim_au1_175` na raiz e `otim_au1_225` por fora, washout −9°, incidência 6,678°. C_Lmax trimado no CG dianteiro **1,320**. O cd de Euler da asa é **0,0601** (Lab 03: 0,0539). O `f050` da Seção 5.4 ficou em 0,0829 e não é mais a asa do relatório. O diagrama V-n usa este 1,320.

**Resultado da rodada 2 (Seção 5), substituído pela Seção 5.4:**

| | Asa atual (Lab 03, −7°) | **Asa final** |
|---|---|---|
| Perfil da raiz (y = 0 e 2,98 m) | Lab 03 | `raiz2_cm06` (cℓ_max 2,33, cm0 −0,059) |
| Perfil da região externa (y ≥ 21 m) | Lab 03 | `ponta2_cm14` (cℓ_max 2,19, cm0 −0,092) |
| Washout (linear, 0 na raiz) | −7° | −9° |
| Incidência da asa (`ANGLE`) | 4,5° | 5,18° |
| **C_Lmax, CG dianteiro, trimado** | 1,071 | **1,329** (meta 1,304, +1,9%) |
| C_Lmax, CG traseiro, trimado | 1,109 (Lab 04) | 1,372 |
| CD de cruzeiro no AVL (CG dianteiro, fuselagem nivelada) | ≈ 0,0204–0,0213 (−6° a −9°) | 0,02046 |
| e de cruzeiro (CG dianteiro, fuselagem nivelada) | 0,77 (−6°) | 0,705 |

Para comparar o cruzeiro, a asa atual também foi recalculada com a fuselagem
nivelada (Seção 5.1). Com o `ANGLE 4,5` do Lab 04, ela dá CD 0,02081 a −7°.

**Premissas:**

- Os perfis respeitam os **batentes do professor** (Al_upper = −0,05 e
  Au_lower = 0,05) e têm pelo menos a espessura do perfil do Lab 03 em 20, 40
  e 60% da corda.
- O cℓ_max é o do XFOIL, como no Lab 04.
- Os `.avl` da rodada 2 ficaram em **`avl_final/`**. A asa vigente está em `AVL_package/fwd.avl` e `aft.avl`.

**Cruzeiro transônico (Euler, M = 0,85, cℓ = 0,471), rodado no Windows:**

| Perfil | α | cℓ | cd | cd / cd do Lab 03 |
|---|---|---|---|---|
| Lab 03 | 1,79° | 0,471 | 0,0539 | 1 |
| `raiz2_cm06` | 1,23° | 0,471 | 0,1125 | 2,09 |
| `ponta2_cm14` | 1,09° | 0,458 | 0,1325 | 2,46 |

O cd da ponta não fechou exatamente em 0,471 (a secante parou em 0,458); entre cℓ 0,46 e 0,50 o cd fica em 0,130–0,132. Os dois perfis novos têm cerca do dobro do arrasto de onda do Lab 03. Saída: `resultados/cruzeiro_euler.csv`.

**Antes do relatório:**

- **Rodada 1 descartada.** Ela usava outros batentes e gerou perfis
  irrealistas (Seção 3).

---

## 1. Por que foi preciso trocar o perfil (e não só o washout)

O critério do Lab 04 (passo 14 da Tab. 3 do roteiro) compara o `cl_norm` do
AVL com o cℓ_max do perfil:

- `cl_norm = cl/cos²Λ ≈ 1,5·cl` (Λ = 35,2°);
- o cℓ_max do perfil é medido no XFOIL, no Re local, na condição V2
  (M = 0,253).

Na prática, cada faixa da asa só chega a cl ≈ cℓ_max/1,5.

| Grandeza | Valor |
|---|---|
| cl médio para C_L = 1,304 trimado | ≈ 1,33 |
| cℓ_max exigido em quase toda a envergadura | ≳ 2,0 |
| cℓ_max do perfil do Lab 03 | 1,50 a 1,75 (ponta → raiz) |
| Melhor resultado com o perfil do Lab 03 em toda a asa | 1,07 (a −9°) |

## 2. Ferramentas montadas e validações

| Arquivo | Função |
|---|---|
| `bin/xfoil` | XFOIL 6.99 compilado para macOS (arm64) a partir do fonte oficial do MIT (gfortran + XQuartz). No Windows, os scripts usam o `xfoil.exe` do Lab 03. |
| `xfoil_tools.py` | Driver do XFOIL para qualquer perfil, no procedimento do Lab 04: 200 painéis, concentração 0,45 no bordo de fuga, varredura com retomada e um último recurso com 240 painéis quando o XFOIL perde a convergência antes do estol. Inclui a versão rápida para a otimização. |
| `curvas_clmax.py` | cℓ_max(Re) de cada perfil nos Re da asa (corda de 2,0 m a 10,0 m), com cache em `resultados/curvas/`. |
| `otimiza_perfil.py` | Reotimização do perfil, formulações v1 e v2. |
| `asa_avl.py` | Seção crítica com **um perfil por seção do AVL**: o limite de cada faixa é interpolado em y entre os perfis vizinhos, como o AVL faz com a linha média. Também nivela a fuselagem. Os modelos ficam em `avl_modelos/`. |
| `estudo_asa.py` | Varredura de configurações × washout. |
| `configuracao_final.py` | Escolhe a configuração final e grava os `.avl` em `avl_final/`. |
| `refaz_curvas.py` | Refaz os pontos de curva em que o XFOIL não capturou o estol. |
| `cruzeiro_euler_windows.py` | Verificação do cruzeiro transônico com o Euler do Lab 03. **Só roda no Windows.** |
| `figuras.py` | Figuras em `resultados/figuras/`. |

**Validações:**

- **XFOIL do Mac × Windows:** para o perfil do Lab 03, o binário do Mac dá
  cℓ_max **1,4% a 2,1% menor** (1,5054 contra 1,5262 em Re = 1,165e7). Todas
  as comparações desta pasta usam o mesmo binário, inclusive a linha de base.
- **Linha de base reproduz o Lab 04:** asa com −7° e perfil do Lab 03.

  | | i_t | C_Lmax trimado | CD de cruzeiro |
  |---|---|---|---|
  | Lab 04 | −1,143° | 1,074 | 0,02084 |
  | Esta pasta | −1,140° | 1,071 | 0,02081 |

- **Ordem das coordenadas:** o AVL e o XFOIL dão o mesmo resultado com o
  intradorso ou o extradorso primeiro. O `airfoil_lab03.dat` começa pelo
  intradorso, mas o Lab 04 não tem erro de sinal de arqueamento.
- **AVL do Mac:** a tabela do `fs` tem duas colunas a mais que a do AVL 3.37
  do Windows. O `read_fs` do `lab04_aero/avl_tools.py` foi corrigido para
  reconhecer as duas versões.

## 3. Rodada 1 (descartada)

**Formulação:**

- objetivo: cℓ_max do XFOIL;
- restrições: (t/c)_max ≥ 0,122 e cm0 ≥ limite;
- batentes: Au ∈ [0,05; 0,50] e **Al ∈ [−0,40; +0,15]**. O Al_upper = −0,05
  do professor foi afrouxado para permitir intradorso côncavo.

O problema estava subrestrito, e o otimizador produziu **perfis em gota**:

- bordo de ataque bulboso, com Au₁ ≈ 0,48 (batente em 0,50);
- espessura máxima de 16–17% a 11% da corda;
- ~5% de espessura em 60% da corda;
- intradorso côncavo;
- **cℓ_max ≈ 3 no XFOIL**, irreal para um perfil limpo.

No papel a asa passava com folga (C_Lmax de até 1,8), mas o caixão de
longarinas e o tanque ficariam rasos, e o cruzeiro em M 0,85 provavelmente
seria ruim. Além disso, o batente do professor não era respeitado. Os
resultados ficaram registrados em `resultados/perfis/`,
`resultados/asa/<config sem "2">.json`, `avl_final_v1/` e
`resultados/final_v1.json`. A geometria está em
`resultados/figuras/perfis_geometria.png`.

**Achado da rodada 1 (fica como observação).** O XFOIL não modela o choque
no bordo de ataque. Em M = 0,253 o Cp sônico é −10,0, e no cℓ_max do XFOIL
o pico de sucção já passou disso em todos os perfis:

| Perfil | Cp mínimo no cℓ_max | cℓ em que o pico fica sônico |
|---|---|---|
| Lab 03 | −28 | 1,08 |
| NACA 4412 | −14,5 | 1,97 |

Ou seja, o critério do roteiro é otimista para qualquer perfil. A equipe
decidiu seguir com o critério do XFOIL, o do Lab 04, e o critério sônico não
é usado no resultado final.

## 4. Rodada 2: reotimização do perfil com os batentes do professor

```
max   cℓ_max(Re_estação, M = 0,253)                XFOIL viscoso
w.r.t. Au(4), Al(4)                                 CST, N1 = 0,5, N2 = 1 (igual ao Lab 03)
s.t.  t(x/c) ≥ t do Lab 03 em x/c = 0,2 | 0,4 | 0,6   (0,1046 | 0,1177 | 0,1066)
      cm0 ≥ cm_lim                                  cm em α = 0 (limita o arqueamento)
      Al_upper = −0,05 ; Au_lower = 0,05             batentes do professor
      Au₁ ∈ [0,05; 0,25] ; Al₁ ∈ [−0,25; −0,05]      limitam o raio do bordo de ataque
      Au₂..₄ ∈ [0,05; 0,50] ; Al₂..₄ ∈ [−0,40; −0,05]
```

**Escolhas da formulação:**

- **Ponto de partida:** o perfil do Lab 03 (ajuste CST exato).
- **Otimizador:** evolução diferencial, 30 gerações × 80 indivíduos (2 480
  avaliações, 25 a 35 min por caso). As restrições entram por penalidade.
- **Espessura:** a restrição em 20–60% da corda substitui a de espessura
  máxima da rodada 1 e protege o caixão de longarinas e o tanque (20–60% da
  corda no designTool).
- **Raio do bordo de ataque:** o limite em Au₁/Al₁ impede o nariz bulboso.
  Para comparar: Lab 03 tem 0,125/−0,232 e o NACA 4412, 0,195/−0,145.

**Resultados:**

| Caso | Re | cm_lim | cℓ_max | α do cℓ_max | cm0 | t/c máx (pos.) | t em 0,2/0,4/0,6 | Arqueamento (pos.) |
|---|---|---|---|---|---|---|---|---|
| Lab 03 (ref.) | 1,2e7–5,8e7 | — | 1,51–1,75 | 15–17° | −0,026 | 0,118 (0,44) | 0,105/0,118/0,107 | −1,2% |
| **`raiz2_cm06`** | 5,83e7 | −0,06 | **2,332** | 23,3° | −0,059 | 0,130 (0,27) | 0,129/0,128/0,107 | 2,1% (0,58) |
| `raiz2_cm10` | 5,83e7 | −0,10 | 2,380 | 24,0°* | −0,098 | 0,123 (0,24) | 0,123/0,122/0,115 | 3,6% (0,64) |
| `ponta2_cm10` | 1,74e7 | −0,10 | 2,188 | 23,0° | −0,092 | 0,133 (0,40) | 0,130/0,133/0,125 | 4,0% (0,64) |
| **`ponta2_cm14`** | 1,74e7 | −0,14 | **2,191** | 22,5° | −0,092 | 0,125 (0,42) | 0,122/0,125/0,118 | 3,7% (0,64) |

\* α no limite da varredura (24°): o estol pode não ter sido capturado, então
o cℓ_max é um limite inferior.

**Observações:**

- **Os perfis são convencionais:** bordo de ataque arredondado, parecido com
  o do NACA 4412; espessura máxima de 12–13% entre 25% e 45% da corda;
  intradorso convexo, como exige Al ≤ −0,05. O arqueamento vem do extradorso
  e é traseiro (máximo a ~60% da corda).
- **Batentes ativos:** o limite do raio do bordo de ataque (Au₁ ≈ 0,25,
  Al₁ ≈ −0,25) e, no `raiz2_cm06`, a espessura em 60% da corda.
- **Limite de cm0 na ponta não atuou:** com −0,10 e com −0,14 o otimizador
  parou em cm0 = −0,092. Por isso `ponta2_cm10` e `ponta2_cm14` são
  praticamente o mesmo perfil.
- **cℓ_max ≈ 2,2–2,4 a α ≈ 23°:** é alto para um perfil limpo; o XFOIL em
  Re ~1e7–6e7 tende a superestimar. Mas fica na faixa de um NACA 4412 no
  XFOIL (2,0–2,2), não nos ~3 da rodada 1.
- **Arquivos:** coeficientes CST em `resultados/perfis_v2/<caso>.json` e
  coordenadas em `<caso>.dat`.

![Geometria dos perfis v2](resultados/figuras/perfis_geometria_v2.png)

## 5. Estudo da asa e configuração final

### 5.1 Procedimento

Para cada configuração, o washout varia linearmente de 0 na raiz até ε na
ponta, com ε = 0, −3, −6, −9 e −12°. As seções do AVL ficam em y = 0, 2,98,
21,01, 21,65, 28,66 e 31,84 m. Em cada ponto a cadeia do Lab 04 é refeita:

1. **Incidência da asa (`ANGLE`)** ajustada para a fuselagem voar nivelada no
   cruzeiro (M 0,85, C_L 0,4702), que é o critério do item 3 do Lab 04.
   - Com o perfil arqueado a sustentação nula se desloca.
   - Sem esse ajuste a fuselagem cruzaria inclinada para baixo e a EH teria
     de empurrar muito para baixo (na rodada 1, e = 0,39).
2. **i_t** que zera o profundor no cruzeiro.
3. **CD e e de cruzeiro** no AVL. Só arrasto induzido e de trimagem; o CD0 é
   o do designTool e não há arrasto de onda.
4. **Seção crítica** em V2 (M 0,253), livre e trimada, CG dianteiro, com o α
   de estol refinado por Newton sobre o AVL.

### 5.2 Resultados

C_Lmax trimado com CG dianteiro (meta: 1,304), com CD e e de cruzeiro.
Cada célula: C_Lmax · CD · e.

| Configuração (raiz + externo) | ε = 0° | −3° | −6° | −9° | −12° | ε da meta |
|---|---|---|---|---|---|---|
| `raiz2_cm06` + `ponta2_cm10` | 1,019 · 0,02529 · 0,41 | 1,123 · 0,02289 · 0,51 | 1,220 · 0,02133 · 0,61 | 1,309 · 0,02055 · 0,69 | 1,384 · 0,02062 · 0,71 | −8,84° |
| **`raiz2_cm06` + `ponta2_cm14`** | 1,043 · 0,02447 · 0,44 | 1,146 · 0,02232 · 0,54 | 1,242 · 0,02099 · 0,64 | **1,329 · 0,02046 · 0,70** | 1,401 · 0,02075 · 0,71 | −8,14° |
| `raiz2_cm10` + `ponta2_cm10` | 1,136 · 0,02359 · 0,46 | 1,236 · 0,02205 · 0,54 | 1,329 · 0,02132 · 0,60 | 1,410 · 0,02141 · 0,62 | 1,450 · 0,02231 · 0,59 | −5,19° |
| `raiz2_cm10` + `ponta2_cm14` | 1,159 · 0,02301 · 0,49 | 1,259 · 0,02171 · 0,57 | 1,350 · 0,02122 · 0,62 | 1,428 · 0,02154 · 0,63 | 1,458 · 0,02266 · 0,58 | −4,48° |
| `raiz2_cm10` (único) | 1,157 · 0,02308 · 0,49 | 1,256 · 0,02175 · 0,57 | 1,347 · 0,02124 · 0,62 | 1,423 · 0,02153 · 0,62 | 1,457 · 0,02263 · 0,58 | −4,58° |
| Lab 03 (raiz) + `ponta2_cm14` | 0,988 · 0,02595 · 0,40 | 1,093 · 0,02335 · 0,49 | 1,191 · 0,02155 · 0,60 | 1,281 · 0,02057 · 0,69 | 1,331 · 0,02040 · 0,73 | −10,40° |
| Lab 03 (asa toda, ref.) | 0,848 · 0,02083 · 0,67 | 0,950 · 0,02021 · 0,75 | 1,034 · 0,02037 · 0,77 | 1,071 · 0,02133 · 0,73 | — | não atinge |

**Leitura:**

- **Raiz com cm0 ≥ −0,10** (perfil mais arqueado): atinge a meta com pouca
  torção (−4,5° a −5°), mas o cruzeiro piora ~3% (CD ≈ 0,0213). O
  arqueamento maior pede mais carga negativa na EH: i_t ≈ −4,6°.
- **Raiz com cm0 ≥ −0,06:** precisa de −8° a −9°. O CD de cruzeiro do AVL
  (0,0205) fica equivalente ao da asa atual com a fuselagem nivelada
  (0,0204–0,0213 entre −6° e −9°). O e é um pouco menor (0,70 contra 0,73–0,77),
  porque o perfil mais arqueado pede mais carga negativa na EH. Acima de −9°
  o CD volta a subir.
- **Manter o perfil do Lab 03 na raiz e trocar só a região externa também
  funciona, desde que com −10,4° de torção.** É a opção que preserva o perfil
  transônico validado no Euler onde está a maior área, e tem o menor CD do
  AVL (0,02039). Fica como alternativa (Seção 6, ponto 3).
- **Torção demais leva o estol para a raiz.** Com −12° o estol migra para
  η ≈ 0,5 nas configurações com raiz cm0 ≥ −0,10 e o ganho satura.

### 5.4 Trade-off de cruzeiro (asa vigente)

A asa da Seção 5.3 dobra o arrasto de onda (Seção 6, ponto 1). A linha
estudada interpola o CST do Lab 03 até o `ponta2_cm14` e, em cada passo,
mede o cℓ_max no XFOIL (Re da ponta, M de V2) e o cd no Euler (M 0,85,
cℓ 0,471). Saída: `resultados/linha_tradeoff/resumo.json`.

| Fração | cℓ_max | cd Euler |
|---|---|---|
| 0 (Lab 03) | 1,613 | 0,0539 |
| 0,25 | 1,863 | 0,0639 |
| **0,50 (`f050`)** | **2,009** | **0,0829** |
| 0,75 | 2,113 | 0,1056 |
| 1 (`ponta2_cm14`) | 2,200 | 0,1325 |

O cℓ_max precisa ficar perto de 2,0 na maior parte da envergadura para o
AVL chegar a C_L 1,304. O `f050` é o primeiro passo nessa faixa, e o custo
de cd por cℓ_max sobe depois de 0,25. No AVL, com o `f050` em toda a asa:

| Washout | C_Lmax trimado (CG dianteiro) | CD de cruzeiro (AVL) |
|---|---|---|
| 0° | 1,063 | 0,02176 |
| −3° | 1,162 | 0,02080 |
| −6° | 1,251 | 0,02065 |
| **−9°** | **1,330** | **0,02129** |

Adotado: **`f050` em toda a asa, washout −9°, incidência 5,302°, i_t dianteiro −1,228°, i_t traseiro +0,243°.** A margem sobre 1,304 é a mesma da Seção 5.3. O estol continua em η ≈ 0,77. Os arquivos oficiais são `AVL_package/fwd.avl`, `aft.avl` e `f050.dat`.

Não adotados:

- washout −8,02°, que a busca automática escolhe: C_Lmax 1,307, margem pequena;
- `f025` na raiz e `f050` por fora: em −9° o C_Lmax trimado fica em 1,294 e não fecha a meta.

### 5.3 Configuração da rodada 2 (substituída pela 5.4)

**Regra de escolha** (`configuracao_final.py`): entre os pontos da varredura
das configurações com perfil novo na raiz que atingem 1,304, o de menor CD de
cruzeiro no AVL. Resultado: **`raiz2_cm06` + `ponta2_cm14` com −9°**, com 2%
de margem sobre a meta. A meta exata (1,304) seria atingida com −8,14°.

Dados de trimagem do modelo:

| Grandeza | Valor |
|---|---|
| `ANGLE` (incidência da asa) | 5,178° |
| i_t, CG dianteiro (`fwd.avl`) | −2,789° |
| i_t, CG traseiro (`aft.avl`) | −1,319° |
| Cruzeiro, CG dianteiro (M 0,85, C_L 0,4702) | α = 0,006°, δe ≈ 0, **CD = 0,02046**, e = 0,705 |
| Cruzeiro, CG traseiro | CD = 0,02000, e = 0,784 |

Seção crítica (V2, M 0,253, critério do Lab 04):

| Caso | α_max (fuselagem) | **C_Lmax** | δe | η do estol |
|---|---|---|---|---|
| CG dianteiro, livre | 11,67° | 1,358 | 0 | 0,81 |
| **CG dianteiro, trimado** | 11,68° | **1,329** | −5,7° | 0,81 |
| CG traseiro, livre | 11,67° | 1,370 | 0 | 0,81 |
| CG traseiro, trimado | 11,67° | 1,372 | +0,3° | 0,81 |

- A asa vê α + 5,18° (16,9° no estol).
- Planalto de cl/cℓ_max: η de 0,63 a 0,91.

![Estol da configuração final](resultados/figuras/estol_final.png)

**Arquivos da rodada 2 (não são mais a asa vigente):**

1. Abra o AVL **de dentro de `avl_final/`**. Os `.dat` dos perfis
   (`raiz2_cm06.dat`, `ponta2_cm14.dat`) e da fuselagem são lidos por caminho
   relativo.
2. Fixe o i_t no menu `de`, variável 1: −2,789 no `fwd.avl` e −1,319 no
   `aft.avl`.

## 6. Pontos em aberto / duvidosos

1. **Cruzeiro transônico da rodada 2.** No mesmo Euler e na mesma malha do
   Lab 03 (M 0,85, cℓ = 0,471), o cd passa de 0,0539 (Lab 03) para 0,1125
   na raiz e 0,1325 na ponta. A asa vigente (Seção 5.4) fica em 0,0829. O
   CD de cruzeiro do AVL não inclui esse arrasto de onda.
2. **Washout de −9° é alto** (a asa atual tem −7°). Isso afeta a fabricação e
   o comportamento fora do projeto. Com −8,14° a meta é atingida exatamente.
3. **Alternativa: perfil do Lab 03 na raiz + `ponta2_cm14` com −10,4°.**
   - Vantagens: preserva o perfil transônico na raiz e tem o menor CD do AVL.
   - Desvantagens: mais torção e margem pequena. Com −12° o estol vai para a
     raiz (η = 0,47).
   - Escolha da equipe, conforme o resultado do Euler.
4. **Estol na região do aileron.** O estol começa em η ≈ 0,81, dentro da faixa
   do aileron (η de 0,68 à ponta), como no Lab 04.
5. **Profundor:** no estol trimado com CG dianteiro ele chega a −5,7° (no
   Lab 04 era −2°). Vale checar a autoridade do profundor.
6. **cℓ_max do XFOIL é otimista.** Ver a Seção 3: não modela o choque no
   bordo de ataque, e em Re alto tende a superestimar. Afeta igualmente o
   Lab 04.
7. **XFOIL do Mac é ~2% conservador** em relação ao do Windows. Rodando tudo no
   Windows, os C_Lmax subiriam um pouco.
8. **Incidência da asa mudou** de 4,5° para 5,18°. A atitude da fuselagem em
   decolagem e pouso não foi verificada.

## 7. Como rodar

```bash
cd designTool/lab06_perfis_clmax
python otimiza_perfil.py raiz2_cm06 --proc 8                  # ~25-35 min por caso
python refaz_curvas.py                                        # se algum ponto de curva falhou
python estudo_asa.py raiz2_cm06_ponta2_cm14 --washouts 0,-3,-6,-9,-12
python configuracao_final.py                                  # escolha + avl_final/
python figuras.py
python cruzeiro_euler_windows.py                              # SÓ no Windows
```

No macOS, use `caffeinate -i` nas rodadas longas. O repouso do Mac congela os
processos; uma rodada perdeu ~40 min assim.

## 8. Alterações fora desta pasta

- `lab04_aero/avl_tools.py`: o `read_fs` agora lê também a tabela do AVL
  nativo de Mac. A escolha do binário por plataforma já tinha sido feita no
  item 1 da Atividade 06.
- `AVL_package/avl`: binário do AVL para macOS, copiado na mesma ocasião.
