# Dinâmica de voo da NJ-0502 (seção 2.5 do exame)

Modos dinâmicos, níveis de qualidade de voo e simulações não lineares em malha
aberta da aeronave final. O simulador é o do A300 do MVO-32
(`../analise_dinamica_A300/`, `MAIN_completo.m` + `dynamics.m`) adaptado à
NJ-0502. A pasta do A300 não foi alterada.

## Como rodar

```
cd analise_MVO32/analise_dinamica_NJ0502
python gera_dados_nj0502.py          # só se o Lab 04 (Seção 3) mudar
matlab -batch "MAIN_NJ0502"          # ~1 min; saídas em resultados/
```

- Testado no MATLAB R2025a. Usa só o `fsolve` (Optimization Toolbox). Não
  precisa do Control System Toolbox: o `damp` foi trocado por uma listagem
  própria dos autovalores.
- O R2025a usa licença online. No terminal do Claude Code o MATLAB só abriu
  fora do sandbox, porque dentro dele o licenciamento falha com o erro 5201.

## Condição e dados

Cruzeiro, M 0,85, 35 000 ft (10 668 m), CG traseiro (x_cg = 29,910 m), massa
no meio do cruzeiro (221 897 kg), C_L = 0,470. É a condição da Seção 3 do
Lab 04 (`designTool/lab04_aero/resultados_s3/s3_estabilidade.json`, asa
final), a mesma da tabela de derivadas do relatório.

`gera_dados_nj0502.py` lê esse JSON e escreve `dados_nj0502.m`
(`aircraft`, `trim_par`, `deriv`, `cond`):

- **Derivadas:** já estão na convenção do MVO. Como no roteiro do Lab 04,
  troca-se o sinal de C_Yβ, C_Yp, C_Yr, C_ℓδa, C_ℓδr, C_nδa e C_nδr. O
  `dynamics.m` usa F_aero = [−D; −Y; −L], ou seja, Y positivo para a
  esquerda. O C_nβ não muda de sinal: o A300 tem +0,157 e a NJ-0502 tem
  −0,130 na mesma convenção.
- **C_D0, C_Dα, C_Dα²:** ajuste quadrático da polar do Lab 04, CG traseiro.
- **Massa e inércias:** as mesmas do Lab 04. I_xz = 1,13·10⁶ kg·m².
- **Motor:** T_max = 777,2 kN (2 motores) e T = T_max·(ρ/ρ0)^0,8. O expoente
  0,8 é o do A300. O motor fica x_p = 7,46 m à frente e z_p = 2,99 m abaixo
  do CG (centro da nacele do `my_airplane`), com i_p = 0.

## O que mudou em relação ao A300

| Arquivo | Situação |
|---|---|
| `dynamics.m`, `aero_loads_completo.m`, `prop_loads_completo.m`, `trim_function_completo.m`, `DCM.m`, `ISA.m`, `skew.m`, `ode4xy.m`, `simula_eq_completo.m`, `simula_doublet_leme.m`, `OHara_plot.m` | copiados sem alteração |
| `aero_databank_completo.m` | mesmas expressões do A300; as derivadas vêm de `dados_nj0502.m` |
| `MAIN_NJ0502.m` | novo: trimagem, linearização, modos, níveis, simulações e figuras |
| `lineariza.m` | Jacobianas por diferenças centrais, igual ao `MAIN_completo.m` |
| `modos_nj0502.m` | identifica os modos nas partições longitudinal [V α q θ h] e látero-direcional [β φ p r] |
| `niveis_mil8785c.m` | nível de cada modo pela MIL-F-8785C, classe III, categoria B |
| `simula_ate_limite.m` | RK4 igual ao `ode4xy.m`, mas para a simulação quando \|β\| > 30°, \|φ\| > 90° ou α sai de [−10°, 25°]. Sem isso a divergência direcional leva a integração a NaN. |
| `simula_doublet_profundor.m` | doublet de ±1° (o A300 usa ±3°, ver abaixo) |
| `simula_doublet_aileron.m` | doublet de ±5°, no formato do doublet de leme |
| `figura_resposta.m` | figura 3×2 e exportação em PNG |

O h entra na partição longitudinal porque a variação de densidade e de
empuxo com a altitude altera a fugoide. Sem ele, a fugoide sai com ζ = 0,076;
com ele, 0,041, igual à matriz completa.

**Doublet de profundor de ±1°.** Com margem estática de 3,4%, a razão
C_mδe/C_mα é cerca de 8,7. Um doublet de ±3° leva α a +4,8° e o fator de
carga a cerca de 2,2 g, longe de uma pequena perturbação. Com ±1°, Δα fica
em 1,6°.

## Resultados (rodada de 05/12)

**Trimagem:** V = 252,10 m/s, α = θ = −0,14°, manete 33,4%, T = 101,5 kN,
i_t = 1,479° e δe = 0. No AVL o i_t é 1,306°. A diferença vem do momento do
empuxo: o motor fica 2,99 m abaixo do CG, e o C_m aerodinâmico de −0,0095 no
trim o compensa.

**Modos** (`resultados/modos.csv`, `resultados/tab_modos.tex`):

| Modo | λ [1/s] | ω_n [rad/s] | ζ | t½ ou T₂ | Nível (MIL-F-8785C) |
|---|---|---|---|---|---|
| Período curto | −0,469 ± 0,389i | 0,609 | 0,770 | t½ = 1,5 s | **3** (CAP = 0,026 s⁻²; nível 2 exige ≥ 0,038) |
| Fugoide | −0,0013 ± 0,0315i | 0,0315 | 0,041 | T = 200 s | 1 (ζ ≥ 0,04, no limite) |
| Rolamento | −1,568 | | | τ_R = 0,64 s | 1 |
| Espiral | +0,0288 | | | T₂ = 24 s | 1 (T₂ ≥ 20 s) |
| *Dutch roll* | não existe | | | | **não atende** |
| Direcional aperiódico | +0,681 e −0,682 | | | T₂ = 1,0 s | **divergência direcional** |

n/α = 14,3 g/rad.

**Simulações** (`resultados/sim_*.png`):

| Caso | Resultado |
|---|---|
| Equilíbrio, 100 s | trim mantido (\|Δα\| < 10⁻¹⁵ grau) |
| Doublet de profundor ±1°, 600 s | período curto bem amortecido; fugoide de cerca de 200 s, pouco amortecida (ΔV entre −1,5 e +1,2 m/s, Δh entre −34 e +36 m) |
| β₀ = +2° | β cresce até cerca de 22° e o diedro rola o avião: \|φ\| > 90° em 5,3 s |
| Doublet de leme ±5° | \|φ\| > 90° em 6,1 s |
| Doublet de aileron ±5° | \|φ\| > 90° em 8,9 s |
| φ₀ = +20° | a glissada gerada pela inclinação dispara a divergência: α sai da faixa em 6,3 s |

`resultados/ohara_periodo_curto.png` põe o período curto no diagrama de
O'Hara. O ponto cai em "Unacceptable" por causa da frequência baixa.

## Leitura dos resultados

- **Látero-direcional.** Com C_nβ < 0 não há *dutch roll*: o par vira duas
  raízes reais, uma instável com T₂ = 1 s. Em malha aberta a aeronave não é
  pilotável lateralmente. As causas estão no `BRIEFING_RELATORIO.md`, seção
  "Estabilidade e controle": EV dimensionada só pelo OEI (C_vt = 0,056) e
  fuselagem do AVL com contribuição desestabilizante cerca de 2 vezes maior
  que a estimativa de Munk.
- **Período curto.** O nível 3 vem da frequência baixa, que acompanha a
  margem de 3,4% no CG traseiro. O amortecimento (0,77) é nível 1.
- **Com FBW.** Os dois problemas são típicos de estabilidade relaxada e se
  corrigem com aumento de estabilidade: realimentação de α/q no profundor
  (como na aula prática 3 do MVO com o A300) e de β/r no leme (amortecedor
  de guinada com estabilidade direcional artificial). Isso não foi
  implementado. Por decisão do grupo (05/12), a aeronave fica como está, e o
  aumento de estabilidade entra no relatório como sugestão.

## Ressalvas

- Só o CG traseiro foi analisado, porque o Lab 04 só tem derivadas nessa
  condição. No CG dianteiro (margem maior) o período curto seria mais rápido.
- Os limites da MIL-F-8785C em `niveis_mil8785c.m` foram escritos de
  memória e precisam ser conferidos com o material do MVO-32. O mesmo vale
  para o critério de CAP do nível 3.
- O banco aerodinâmico é linear, sem efeito de Mach nas derivadas. Fora da
  faixa de pequenas perturbações as simulações látero-direcionais só mostram
  a tendência, e por isso são interrompidas.
- O corpo do AVL também troca o sinal do C_Yr: a EV sozinha dá +0,287, o
  modelo completo dá −0,175 na convenção do AVL. O efeito nos modos é
  pequeno perto do efeito do C_nβ.
