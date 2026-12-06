'''
Requisitos acumulados da NJ-0502 (Labs 2-4) e ganchos para labs futuros.

Para acrescentar exigencia de um lab novo:
  - restricao do designTool: append em RESTRICOES_EXTRA (g >= 0, mesmo
    formato de opt_common.CONSTRAINTS);
  - checagem AVL/XFOIL: funcao extra em CHECAGENS_EXTRA, (estado) -> dict
    {nome, ok, valor, limiar, msg}.
'''

# Perfil (XFOIL, decolagem / V2, MAC)
CLMAX_ALVO = 1.80
CLMAX_MIN = 1.77
CLMAX_MAX = 1.83

# Margem AVL no CG traseiro (FBW): 0 < SM_aft < 10%.
# Nao substitui a SM empirica do designTool (Lab 02).
SM_AVL_MIN = 0.0
SM_AVL_MAX = 0.10

# Item 3: fuselagem quase nivelada no cruzeiro
ALPHA_FUSE_MAX_DEG = 0.2

# Trem (Lab 02, opt_common.XI_MLG_MAX): 0.50 <= xi_mlg <= 1.00 da corda local
# (teto 0.70 so com quebra de asa; no trapezio o otimo fica em xi=1).
# Nacele (Lab 04 -> Lab 02): x_n, y_n sao DVs; spray 22 deg, nac_aft_le,
# nac_gnd (0.5 m), nac_mlg (borda interna >= y_mlg+1 m). z_n acompanha a asa.

# Labs futuros: lista vazia de proposito
RESTRICOES_EXTRA = []
CHECAGENS_EXTRA = []
