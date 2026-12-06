'''
This script executes the Fokker 100 example
'''

#IMPORTS
# Projeto conceitual (PRJ-22). Roda de qualquer pasta: o pacote designTool
# esta na pasta de cima e as saidas (figuras, json) vao para resultados/.
import os as _os, sys as _sys
_AQUI = _os.path.dirname(_os.path.abspath(__file__))
_sys.path.insert(0, _os.path.dirname(_AQUI))
_os.makedirs(_os.path.join(_AQUI, 'resultados'), exist_ok=True)
_os.chdir(_os.path.join(_AQUI, 'resultados'))

from designTool.standard_airplane import standard_airplane
from designTool.analyze import analyze
from designTool.moment_of_inertia import moment_of_inertia

#=========================================

# SETUP

# Define airplane dictionary
airplane = standard_airplane('my_airplane')

#=========================================

# EXECUTION

# Run standard test case and show results
analyze(airplane, plot=True, print_log=True)

# Execute the moment of inertia calculation
# for given factors of fuel and payload weight.
moment_of_inertia(airplane, fuel_frac=0.476, payload_frac=1.0)

# Print results
print('Computed Moments of Inertia')
print(airplane['moment_of_inertia'])