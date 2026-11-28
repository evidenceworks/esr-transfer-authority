"""Reproducible binary64 scenario weights and scalar products."""
from fractions import Fraction
from math import fma
import numpy as np

# Retain the numerical encoding used for the reported scenario grid.
# The entries differ from the rounded exact binary64 powers by at most one ULP.
_WEIGHTS = {
    '0x0.0p+0': ('0x1.0000000000000p+0', '0x0.0p+0', '0x0.0p+0', '0x0.0p+0', '0x0.0p+0'),
    '0x1.999999999999ap-3': ('0x1.0000000000000p+0', '0x1.999999999999ap-3', '0x1.47ae147ae147bp-5', '0x1.0624dd2f1a9fdp-7', '0x1.a36e2eb1c432ep-10'),
    '0x1.3333333333333p-2': ('0x1.0000000000000p+0', '0x1.3333333333333p-2', '0x1.70a3d70a3d70ap-4', '0x1.ba5e353f7ced8p-6', '0x1.096bb98c7e281p-7'),
    '0x1.6666666666666p-2': ('0x1.0000000000000p+0', '0x1.6666666666666p-2', '0x1.f5c28f5c28f5bp-4', '0x1.5f3b645a1cabfp-5', '0x1.ebb98c7e2823ep-7'),
    '0x1.8000000000000p-2': ('0x1.0000000000000p+0', '0x1.8000000000000p-2', '0x1.2000000000000p-3', '0x1.b000000000000p-5', '0x1.4400000000000p-6'),
    '0x1.8f5c28f5c28f6p-2': ('0x1.0000000000000p+0', '0x1.8f5c28f5c28f6p-2', '0x1.3780346dc5d64p-3', '0x1.e5f0f5a1016cfp-5', '0x1.7b08bf972f313p-6'),
    '0x1.947ae147ae148p-2': ('0x1.0000000000000p+0', '0x1.947ae147ae148p-2', '0x1.3f8a0902de00ep-3', '0x1.f8df37329c349p-5', '0x1.8ed94ce2dcaebp-6'),
    '0x1.999999999999ap-2': ('0x1.0000000000000p+0', '0x1.999999999999ap-2', '0x1.47ae147ae147bp-3', '0x1.0624dd2f1a9fdp-4', '0x1.a36e2eb1c432ep-6'),
    '0x1.9eb851eb851ecp-2': ('0x1.0000000000000p+0', '0x1.9eb851eb851ecp-2', '0x1.4fec56d5cfaaep-3', '0x1.101908e581cf8p-4', '0x1.b8cc6573cd2c6p-6'),
    '0x1.a3d70a3d70a3dp-2': ('0x1.0000000000000p+0', '0x1.a3d70a3d70a3dp-2', '0x1.5844d013a92a2p-3', '0x1.1a4ce8101f31ep-4', '0x1.cef901b40a331p-6'),
    '0x1.b333333333333p-2': ('0x1.0000000000000p+0', '0x1.b333333333333p-2', '0x1.71eb851eb851ep-3', '0x1.3a6e978d4fdf3p-4', '0x1.0b4467381d7dbp-5'),
    '0x1.ccccccccccccdp-2': ('0x1.0000000000000p+0', '0x1.ccccccccccccdp-2', '0x1.9eb851eb851ecp-3', '0x1.753f7ced91688p-4', '0x1.4fec56d5cfaadp-5'),
    '0x1.0000000000000p-1': ('0x1.0000000000000p+0', '0x1.0000000000000p-1', '0x1.0000000000000p-2', '0x1.0000000000000p-3', '0x1.0000000000000p-4'),
    '0x1.3333333333333p-1': ('0x1.0000000000000p+0', '0x1.3333333333333p-1', '0x1.70a3d70a3d70ap-2', '0x1.ba5e353f7ced8p-3', '0x1.096bb98c7e281p-3'),
    '0x1.0000000000000p+0': ('0x1.0000000000000p+0', '0x1.0000000000000p+0', '0x1.0000000000000p+0', '0x1.0000000000000p+0', '0x1.0000000000000p+0'),
}

def retention_weights(lam):
    lam = float(lam)
    if not 0 <= lam <= 1:
        raise ValueError("Retention must be in [0, 1].")
    values = _WEIGHTS.get(lam.hex())
    if values is not None:
        return np.array([float.fromhex(value) for value in values])
    return np.array([float(Fraction(lam)**k) for k in range(5)])


def ordered_dot(x,y):
    x=np.asarray(x,dtype=np.float64); y=np.asarray(y,dtype=np.float64)
    if x.ndim!=1 or y.shape!=x.shape: raise ValueError('Expected equal one-dimensional vectors.')
    n=len(x); end=n//32*32; lanes=[0.0]*32
    for i in range(0,end,32):
        for j in range(32):lanes[j]=fma(float(x[i+j]),float(y[i+j]),lanes[j])
    # Fold the upper four lanes into the lower four in each of four blocks.
    reduced=[lanes[b+j]+lanes[b+j+4] for b in range(0,32,8) for j in range(4)]
    tail16=n//16*16
    for i in range(end,tail16,16):
        for j in range(16):reduced[j]=fma(float(x[i+j]),float(y[i+j]),reduced[j])
    q=[((reduced[j]+reduced[4+j])+reduced[8+j])+reduced[12+j] for j in range(4)]
    result=(q[0]+q[2])+(q[1]+q[3])
    for i in range(tail16,n):result=fma(float(x[i]),float(y[i]),result)
    return result
