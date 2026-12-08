# NJ-0502 — PRJ-22 / PRJ-23 (ITA)

Avião de transporte para 320 passageiros, Mach de cruzeiro 0,85 a
35 000 ft e alcance de 8 000 nmi. O MMO do requisito é 0,90. O envelope V-n
do Lab 06 usa M_C = 0,89, definido em sala.

A **aeronave final** é a do `my_airplane`
(`designTool/designTool/standard_airplane.py`) com a **asa do Hype**: planta
trapezoidal, perfis `otim_au1_175` (raiz) e `otim_au1_225` (ponta) e washout
de −9°. Todos os labs leem essa mesma aeronave.

## Mapa das pastas

```
designTool/                          (raiz do git)
├── README.md                        este arquivo
├── analise_MVO32/                   simulador de dinâmica de voo do MVO-32 (MATLAB)
│   ├── analise_dinamica_A300/       original do curso (A300), sem alteração
│   └── analise_dinamica_NJ0502/     adaptado à NJ-0502: modos, níveis, simulações
└── designTool/
    ├── designTool/                  pacote do designTool (análise da aeronave)
    ├── projeto_conceitual/          PRJ-22: run_airplane.py, thrustmatch_test_script.py e os outros scripts
    │   └── resultados/              figuras de julho, polar_curves_accumulator.json, figuras_trem/
    ├── aeronave_final/              vistas (planta, perfil, frente, 3D) e diagrama de projeto da aeronave final
    ├── asa_padrao/                  definição da asa do Hype: parametros.json, clmax.py, BRIEFING_RELATORIO.md
    ├── AVL_package/                 fwd.avl, aft.avl, perfis do Hype, gerador dos .avl, AVL 3.37
    ├── lab01_doe/                   Lab 01: sensibilidade, correlação e triagem (DOE)
    ├── lab02_opt/                   Lab 02: SLSQP, aeronave padrão, multiobjetivo
    │   └── reotimizacao_nacele_livre/   2ª etapa (13 variáveis): de onde saiu a aeronave final
    ├── lab03_perfil/                Lab 03: ponto de projeto, Euler (EulerBlock), XFOIL
    ├── lab04_aero/                  Lab 04: i_t, C_Lmax (seção crítica), polares, washout, estabilidade
    ├── lab06_cargas/                Lab 06: envelope V-n, manobra em V_A, esforços na asa
    └── _historico/                  o que não entra no relatório final (ver o README de lá)
```

## De onde cada coisa é lida

| O quê | Arquivo | Quem lê |
|---|---|---|
| Aeronave (geometria, pesos, motor, missão) | `designTool/designTool/standard_airplane.py`, bloco `my_airplane` | `lab02_opt/otimizacao_NJ0502/opt_common.py` (`get_baseline()`), usado pelos Labs 02, 03, 04 e 06 |
| Asa (i_w, i_t, washout, C_Lmax, CST, cl_max dos perfis) | `asa_padrao/parametros.json`, `AVL_package/asa_vigente.json` | Lab 04 (`ponto_projeto.py`, `q4_*`), Lab 06 (`q1`) |
| Modelos AVL | `AVL_package/fwd.avl`, `aft.avl` | Lab 04 e Lab 06, via `lab04_aero/avl_tools.py` |
| Ponto de projeto (meio do cruzeiro) | `lab03_perfil/airfoil_mod/run_1_ponto_projeto.py` | Labs 03, 04 e 06 |

**Não mude o `clmax_w` (1,773) do `my_airplane`.** Ele redimensiona o avião
(W0, S_w, trem), e o AVL e as cargas teriam de ser refeitos. Com ele o
designTool usa C_Lmax limpo = 1,304. A asa do Hype entrega 1,320 no AVL, ou
seja, cobre o valor do dimensionamento.

## Ficha da aeronave final

**designTool** (`my_airplane`, rodado em 05/12)

| Grandeza | Valor |
|---|---|
| W0 / W_vazio | 273 280 kgf / 141 603 kgf |
| W no início / meio / fim do cruzeiro | 261 172 / 221 898 / 182 623 kgf |
| T0 (2 motores, BPR 9,6) / T0/W0 | 777,2 kN / 0,290 |
| W0/S | 713,6 kgf/m² |
| Asa: S / AR / b / Λ c/4 | 382,93 m² / 10,59 / 63,68 m / 35,20° |
| Asa: c_raiz / c_ponta / CMA / afilamento | 10,02 m / 2,00 m / 6,904 m / 0,20 |
| EH: S / b · EV: S / b | 53,59 m² / 15,53 m · 40,66 m² / 8,41 m |
| Fuselagem: L / D | 65,09 m / 5,96 m |
| Naceles x_n / y_n / z_n | 19,416 / 9,92 / −2,985 m |
| Trem principal x_mlg / y_mlg / z_lg | 31,466 / 6,95 / −5,807 m |
| CG dianteiro / traseiro / PN (designTool) | 28,717 / 29,910 / 30,601 m |
| Margem estática dianteira / traseira (designTool) | 27,3% / 10,0% |
| Tanque de combustível (semi-envergadura / corda) | 0–95% / 19,6–60% (corrigido em 07/12; era 0–98% / 20–60%) |
| C_Lmax limpo (dimensionamento) / C_Lmax decolagem | 1,304 / 2,225 |
| Restrições do Lab 02 | todas atendidas (as mais apertadas a −0,0004, tolerância do SLSQP) |

**Asa do Hype** (`asa_padrao/parametros.json`)

| Grandeza | Valor |
|---|---|
| Perfis | `otim_au1_175` em y = 0 e 2,98 m; `otim_au1_225` de 21,01 m até a ponta (31,84 m) |
| i_w (fuselagem nivelada no cruzeiro) / washout | 6,678° / −9° (linear) |
| i_t no cruzeiro: CG dianteiro / traseiro | −0,167° / +1,306° |
| C_Lmax de seção crítica, trimado: CG dianteiro / traseiro | 1,320 / 1,363 (estol em η ≈ 0,77) |
| CD no cruzeiro (AVL + CDp), CG dianteiro | 0,02103 (e = 0,742) |
| cd de Euler da asa (raiz / ponta / média) | 0,0576 / 0,0621 / 0,0601 (perfil do Lab 03: 0,0539) |

**Aerodinâmica no AVL** (Lab 04 rodado de novo em 05/12 com a asa do Hype;
ponto de projeto M 0,85, C_L 0,470)

| Grandeza | CG dianteiro | CG traseiro |
|---|---|---|
| i_t que zera o δe no cruzeiro | −0,168° | +1,304° |
| C_Lmax de seção crítica: trimado / sem trimagem | 1,319 / 1,352 | 1,362 / 1,364 |
| α de estol (fuselagem) / início do estol | 11,6° / η = 0,773 | 11,6° / η = 0,773 |
| CD no cruzeiro: AVL + CDp / designTool | 0,02103 / 0,02183 (−3,7%) | 0,02106 / 0,02183 (−3,5%) |

- O C_Lmax de 1,319 confere com o 1,320 do Hype. O estol começa dentro da
  faixa do aileron (η de 0,68 a 1,0).
- **Washout** (`q4_washout.py`, de 0° a −10°): −9° é o menor que dá
  C_Lmax ≥ 1,304 no caso crítico (CG dianteiro, trimado); −8° dá 1,293. Sem
  torção a asa teria C_Lmax 1,034 e CD 0,02252 no cruzeiro.
- **Estabilidade** (`s3_estabilidade.py`, CG traseiro, asa final):
  C_Lα = 6,745/rad, C_mα = −0,230/rad, X_np = 30,146 m. A margem estática no
  AVL é **3,4%**, contra 10,0% no designTool. A diferença são as naceles, que
  o ponto neutro do designTool não inclui (detalhes no BRIEFING). Com FBW o
  professor aceita SM_aft > 0, então 3,4% atende.
- **C_nβ = −0,130/rad** (AVL, CG traseiro): a aeronave é instável
  direcionalmente. A EV ficou pequena (C_vt = 0,056, dimensionada só pelo
  OEI) e o corpo do AVL é muito desestabilizante. Ver BRIEFING.
- Ajuste da polar (CG traseiro, sem trimagem): C_D0 = 0,02162,
  C_Dα = 0,2058/rad, C_Dα² = 1,4182/rad².

**Cargas** (Lab 06, CG dianteiro, n = 2,5 em V_A; início / fim do cruzeiro)

| Grandeza | Início | Fim |
|---|---|---|
| V_A [m/s EAS] | 143,9 (M 0,870) | 120,3 (M 0,728) |
| V_C / V_D [m/s EAS] | 147,1 / 158,7 | 147,1 / 158,7 |
| n de rajada em V_C | 1,80 | 2,12 |
| α / δe trimados em V_A | 7,36° / −5,59° | 8,95° / −6,45° |
| Cortante / fletor / torçor na raiz | 1 279 kN / 19 552 kN·m / +794 kN·m | 1 265 kN / 18 425 kN·m / +365 kN·m |

**Dinâmica de voo** (`analise_MVO32/analise_dinamica_NJ0502/`, cruzeiro, CG
traseiro; níveis pela MIL-F-8785C, classe III, categoria B)

| Modo | Resultado | Nível |
|---|---|---|
| Período curto | ω_n = 0,61 rad/s, ζ = 0,77, CAP = 0,026 s⁻² | 3 (CAP baixo) |
| Fugoide | T = 200 s, ζ = 0,041 | 1 |
| Rolamento | τ_R = 0,64 s | 1 |
| Espiral | instável, T₂ = 24 s | 1 |
| *Dutch roll* | não existe: divergência direcional com T₂ = 1,0 s | não atende |

Em malha aberta, toda perturbação látero-direcional (β₀, doublet de leme ou
de aileron, φ₀) leva a |φ| > 90° em 5 a 9 s.

## Seções do relatório final e onde estão os dados

| Seção | Pastas |
|---|---|
| Introdução e projeto conceitual | `projeto_conceitual/` (PRJ-22) e `aeronave_final/` (vistas atuais) |
| Otimização | `lab01_doe/` (DOE), `lab02_opt/` (1ª etapa: SLSQP 11 variáveis, aeronave padrão, multiobjetivo) e `lab02_opt/reotimizacao_nacele_livre/` (2ª etapa, 13 variáveis, aeronave final; histórico e tabelas PRJ-22 \| 1ª etapa \| final em `etapas_otimizacao.py`) |
| Perfil | `lab03_perfil/` (perfil base, ponto de projeto, Euler, XFOIL) e `asa_padrao/` (perfis do Hype: CST, t/c, cl_max no XFOIL, cd no Euler) |
| Aerodinâmica refinada (AVL) | `lab04_aero/` (itens 3, 4, 5 e washout) e `AVL_package/` |
| Estabilidade | `lab04_aero/` (Seção 3: `s3_estabilidade.py`), margens do designTool (ficha acima) e `analise_MVO32/analise_dinamica_NJ0502/` (modos, níveis, simulações) |
| Cargas (V-n, manobra, esforços) | `lab06_cargas/` |
| Requisitos / matriz de conformidade | restrições da aeronave final (`lab02_opt/reotimizacao_nacele_livre/resultados/etapas_restricoes.csv` e `tex/tab_etapas_restricoes.tex`), a ficha acima e a seção "Estabilidade e controle" do BRIEFING |
| Entregáveis (.avl e perfis) | `AVL_package/fwd.avl`, `aft.avl`, `otim_au1_175.dat`, `otim_au1_225.dat`, `fuseB737_nondim.dat` |

`asa_padrao/BRIEFING_RELATORIO.md` resume a asa do Hype para quem for
escrever as seções de aerodinâmica e cargas.

## Pendências conhecidas

- O script que gerou os perfis `otim_au1_175`/`otim_au1_225` não está no
  repositório. Os `.dat` foram reconstruídos dos coeficientes CST
  (`asa_padrao/parametros.json`). Se alguém do grupo tiver o script, vale
  incluir.
- Os limites da MIL-F-8785C usados em
  `analise_MVO32/analise_dinamica_NJ0502/niveis_mil8785c.m` precisam ser
  conferidos com o material do MVO-32.

## Itens não atendidos (decisão de 05/12)

A aeronave fica como está. Os itens abaixo entram no relatório como não
atendidos, com sugestões de melhoria para um projeto mais detalhado. A tabela
completa está no BRIEFING, seção "Melhorias sugeridas no relatório".

- **C_nβ < 0 e divergência direcional** (sem *dutch roll*): EV maior ou
  amortecedor de guinada pelo FBW.
- **Período curto no nível 3** (CAP baixo no CG traseiro): aumento de
  estabilidade longitudinal pelo FBW.
- **Início do estol em η = 0,773**, dentro do aileron: geradores de vórtice
  ou *cuff* no aileron.
- **Trem principal no bordo de fuga**: quebra Yehudi para alojá-lo sob a asa.

## Como rodar

Python 3 com `numpy`, `scipy` e `matplotlib`. O AVL, o XFOIL e o EulerBlock
são executáveis Windows. Cada lab tem um README com a ordem de execução. Os
scripts acham o pacote `designTool` sozinhos, de qualquer pasta.

A dinâmica de voo roda no MATLAB (testado no R2025a, com o Optimization
Toolbox): `matlab -batch "MAIN_NJ0502"` de dentro de
`analise_MVO32/analise_dinamica_NJ0502/`.
