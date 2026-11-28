"""Compile and call the common-future classifier for Local Group coordinates."""
import ctypes
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from check_group_flow_3d import NEIGHBORS, los
from group_flow_orbits import G

BASE = Path(__file__).resolve().parent
H0 = 70.
TIME_GYR = 977.79222 / H0
BUFFER = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")


class Future:
    def __init__(self, center, mass=2., neighbors=1., core=.12, external_core=.22, merging_pair=False):
        source = BASE / "escape_edge_future.cpp"
        cache = BASE.parent / "tmp/escape_edge"
        cache.mkdir(parents=True, exist_ok=True)
        so = cache / (hashlib.sha256(source.read_bytes()).hexdigest()[:16]+".so")
        if not so.exists():
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                built = Path(tmp)/"future.so"
                subprocess.run(["g++","-O3","-std=c++17","-fPIC","-shared","-fopenmp",
                                str(source),"-o",str(built)],check=True)
                os.replace(built,so)
        cfun = ctypes.CDLL(str(so)).classify_edge
        cfun.argtypes = [ctypes.c_int,BUFFER,BUFFER,ctypes.c_double,ctypes.c_double,ctypes.c_double,
                         ctypes.c_int,BUFFER,BUFFER,ctypes.c_double,ctypes.c_double,ctypes.c_int,
                         np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS"),BUFFER]
        cfun.restype = None
        self.cfun, self.core, self.external_core = cfun, core, external_core
        self.offset = np.ascontiguousarray(center,dtype=float)
        self.merge_time = .5 if merging_pair else 0.
        self.mu = G*mass*1e12/H0**2
        self.sources = np.array([np.r_[d*los(l,b)-center,G*m/H0**2*neighbors]
                                 for l,b,d,m in NEIGHBORS.values() if neighbors],dtype=float).reshape(-1,4)

    def classify(self, x, v_kms, step=.008, duration=12.):
        x = np.ascontiguousarray(x,dtype=float).reshape(-1,3)
        v = np.ascontiguousarray(v_kms/H0,dtype=float).reshape(-1,3)
        if x.shape!=v.shape or not np.isfinite(x).all() or not np.isfinite(v).all():
            raise ValueError("Expected finite, paired Cartesian triples")
        labels = np.empty(len(x),np.int32)
        times = np.empty(len(x))
        self.cfun(len(x),x,v,self.mu,self.core,self.external_core,len(self.sources),self.sources,self.offset,self.merge_time,
                  duration, int(np.ceil(duration/step)),labels,times)
        return labels, times
