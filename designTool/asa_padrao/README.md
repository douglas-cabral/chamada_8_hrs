# Asa padrão — NJ-0502

Para escrever o relatório, comece por `BRIEFING_RELATORIO.md`.

Esta é a asa do Hype, a asa da aeronave. Planta trapezoidal, sem quebra no bordo de fuga. Dois perfis: `otim_au1_175` nas estações y = 0 e 2,98 m, `otim_au1_225` de y = 21,01 m até a ponta. Washout −9°, incidência 6,678°. O C_Lmax trimado no CG dianteiro é 1,320.

Os números estão em `parametros.json`. As cópias desta pasta repetem os arquivos que os scripts realmente abrem:

| O que | Arquivo que o script lê |
|---|---|
| Avião no AVL | `AVL_package/fwd.avl` e `AVL_package/aft.avl` |
| Perfis | `AVL_package/otim_au1_175.dat` e `otim_au1_225.dat` |
| Incidência, i_t, C_Lmax | `AVL_package/asa_vigente.json` |

`_historico/AVL_asas_antigas/asa_lab04_fwd.avl` e `asa_lab04_aft.avl` são a asa antiga do Lab 04 (perfil do Lab 03, washout −7°, incidência 4,5°). Não são a asa padrão.

## Ao refazer cada lab

- **Lab 02.** O designTool continua com `clmax_w = 1,773` em `standard_airplane.py`. Trocar esse número redimensiona o avião. t/c e cℓ_max por corda desta asa estão em `parametros.json`.
- **Lab 03.** O perfil único `AVL_package/airfoil_lab03.dat` é o resultado antigo do Euler. A asa padrão são os dois `.dat` acima. Os coeficientes CST, para repetir o perfil, estão em `parametros.json`.
- **Lab 04.** Incidência de cauda, geometria do AVL e cℓ_max da seção crítica passam a sair desta asa. O cℓ_max usado no critério do roteiro é a tabela do Hype (`asa_padrao/clmax.py`), não a curva antiga do perfil do Lab 03. A variante no plano normal ao bordo de ataque continua na curva antiga até ser refeita no XFOIL.
- **Lab 06.** O envelope, a manobra em V_A e os esforços já leem `fwd.avl` e `asa_vigente.json`.
