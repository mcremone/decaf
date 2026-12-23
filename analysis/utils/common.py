from coffea.util import save
import numpy as np
import os

def match(a, b, val):
    combinations = a.cross(b, nested=True)
    return (combinations.i0.delta_r(combinations.i1)<val).any()

def sigmoid(x,a,b,c,d):
    """
    Sigmoid function for trigger turn-on fits.
    f(x) = c + (d-c) / (1 + np.exp(-a * (x-b)))
    """
    return c + (d-c) / (1 + np.exp(-a * (x-b)))


#########
## BTag wp
## 2024 (Summer24): only the UParTAK4 tagger is supported by BTV.
## https://btv-wiki.docs.cern.ch/ScaleFactors/Run3Summer24/
## Applied to Jet_btagUParTAK4B in NanoAODv15.

upartak4WPs = {
    '2024': {
        'loose'  : 0.0246,
        'medium' : 0.1272,
        'tight'  : 0.4648,
        'xtight' : 0.6298,
        'xxtight': 0.9739
    },
}

btagWPs = {
    'upartak4': upartak4WPs
}
    
common = {}
common['match'] = match
common['sigmoid'] = sigmoid
common['btagWPs'] = btagWPs
path = "decaf/analysis/data/" if "srv" in os.getcwd() else "data/"   ### to make it run with coffea4bees
save(common, f'{path}/common.coffea')
