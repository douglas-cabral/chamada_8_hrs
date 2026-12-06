# Sample script on how to use the balance function from designTool.
# Remember to save this script in the same directory as designTool.py

# IMPORTS
# Projeto conceitual (PRJ-22). Roda de qualquer pasta: o pacote designTool
# esta na pasta de cima e as saidas (figuras, json) vao para resultados/.
import os as _os, sys as _sys
_AQUI = _os.path.dirname(_os.path.abspath(__file__))
_sys.path.insert(0, _os.path.dirname(_AQUI))
_os.makedirs(_os.path.join(_AQUI, 'resultados'), exist_ok=True)
_os.chdir(_os.path.join(_AQUI, 'resultados'))

from designTool.standard_airplane import standard_airplane
from designTool.geometry import geometry
from designTool.performance import thrust_matching
from designTool.balance import balance
import numpy as np
import pprint

# Load a sample case already defined in designTools.py:
airplane = standard_airplane('my_airplane')

# Execute the geometry function
geometry(airplane)

# Guess values for initial iteration
W0_guess = airplane['inputs']['W0_guess']
T0_guess = airplane['inputs']['n_engines']*airplane['inputs']['engine']['Tmax']

# Execute the weight and thrust estimation
thrust_matching(W0_guess, T0_guess, airplane)

# Execute the balance analysis
balance(airplane)

bal = airplane['balance']
geo = airplane['geometry']
xm_w = geo['xm_w']
cm_w = geo['cm_w']

xcg_fwd = bal['xcg_fwd']
xcg_aft = bal['xcg_aft']
xcg_fwd_pct_mac = (xcg_fwd - xm_w) / cm_w * 100
xcg_aft_pct_mac = (xcg_aft - xm_w) / cm_w * 100

# Print results
print("airplane['balance'] = " + pprint.pformat(bal))
print()
print(f"xcg_fwd: {xcg_fwd:.4f} m  ({xcg_fwd_pct_mac:.2f} % MAC)")
print(f"xcg_aft: {xcg_aft:.4f} m  ({xcg_aft_pct_mac:.2f} % MAC)")
