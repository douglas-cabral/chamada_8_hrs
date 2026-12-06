# Sample script on how to use the full analysis function from designTool.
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
from designTool.analyze import analyze
import numpy as np
import pprint

# Load a sample case already defined in designTools.py:
airplane = standard_airplane('my_airplane')

# Execute the analysis function
analyze(airplane, print_log=True, plot=True)
