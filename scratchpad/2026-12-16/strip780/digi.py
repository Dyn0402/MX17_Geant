"""digi.py -- response.digitizer.run with the resistive strips on 780 um: only the gap funnel uses the strip position, and it is moved here.
Usage: digi.py STRIP_CENTRE_UM <arguments of response.digitizer.run>"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from response.common import constants as C
from response.solver import kernels as K
c = float(sys.argv.pop(1)) * 1e-6; C.ESL_PITCH_M = 780e-6
K.esl_phase = lambda x: np.mod(np.asarray(x, float) - c, C.ESL_PITCH_M)
from response.digitizer import run
raise SystemExit(run.main())
