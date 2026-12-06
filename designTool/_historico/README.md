# _historico — o que não entra no relatório final

Material guardado para consulta. Nada daqui é lido pelos scripts dos labs, e
vários scripts daqui não rodam mais sem ajustar caminhos, porque foram
escritos para a posição antiga das pastas.

| Pasta | O que é | Por que saiu |
|---|---|---|
| `pipeline/` | Orquestrador dos Labs 2 → 3 → 4 (planta no SLSQP, perfil no Euler/XFOIL, i_w/i_t no AVL), de outubro | A última rodada falhou (W0 308 t, restrição de empuxo violada), e o `estado.json` guarda a asa antiga (perfil do Lab 03, washout −7°, i_w 4,5°). O `opt_common.get_baseline()` lia esse `estado.json`. Desde 05/12 lê só o `standard_airplane.py` |
| `package_prj/` | Exemplos do professor para o Lab 02 (otimização sem/com restrição, multiobjetivo) | Não são usados por nenhum script |
| `lab06_perfis_clmax/` | Estudo de reotimização dos perfis para subir o C_Lmax (rodadas 1 e 2, `f050`) | Levou à escolha da asa do Hype, que está em `asa_padrao/` e `AVL_package/`. Ver o aviso no topo do README dela |
| `lab06_cargas_variantes_clmax/` | Diagramas V-n de novembro com C_Lmax 1,30 e 1,074 (asa do Lab 04) | O relatório final usa o C_Lmax da asa do Hype (1,320) |
| `estudo_quebra_asa/` | Quebra Yehudi do bordo de fuga para alojar o trem | Não foi adiante (o designTool não modela a quebra). A reotimização com nacele livre e o gerador dos `.avl`, que estavam na mesma pasta, foram para `lab02_opt/reotimizacao_nacele_livre/` e `AVL_package/gerador/` |
| `AVL_asas_antigas/` | `asa_lab04_fwd/aft.avl` (Lab 04: perfil do Lab 03, −7°, i_w 4,5°, C_Lmax 1,074), `f050.dat`, `raiz2_cm06.dat`, `ponta2_cm14.dat` | Asas que não entram no relatório final (ver `asa_padrao/BRIEFING_RELATORIO.md`) |

Os resultados do Lab 04 da asa antiga (26/09) foram sobrescritos em 05/12 e
continuam no histórico do git. O relatório entregue do Lab 04 usa aqueles
números.
