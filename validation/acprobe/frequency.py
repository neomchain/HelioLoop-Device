"""Repeat the six unreflected sweeps retaining signed impedance measurements."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .. import diagnose_controls as native
from ..native import cases
from .probe import GRID

def run(exe,template):
    with TemporaryDirectory(prefix="hl_signed_") as tmp:
        base=Path(tmp)/"native"
        jobs=[(label,p,300,False,1) for label,p in cases()]
        previous=native.FREQUENCY
        try:
            native.FREQUENCY=int(GRID[-1])
            info=native.native_batch(base,exe.resolve(),template.resolve(),jobs,False)
        finally:
            native.FREQUENCY=previous
        report=dict(run=info,sha256={k:sha256(path.read_bytes()).hexdigest() for k,path in (("exe",exe),("template",template))},
             columns=["f_Hz","C_nF_cm2","G_reported_S_cm2","Z_re_ohm_cm2","Z_im_ohm_cm2","G_from_Z_S_cm2","C_from_Z_nF_cm2"],samples={})
        for label,p in cases():
            path=base/"results"/(label+".cf")
            txt=path.read_text("latin1").split("Simulation of C-f curves")[-1]
            if f"{label}.def" not in txt or bool(p.spectrum)!=("Calculation under illumination" in txt):
                raise ValueError(f"Wrong operating conditions in {label}")
            raw=np.array([list(map(float,line.split()[:5])) for line in txt.strip().splitlines()[-7:]])
            np.testing.assert_allclose(raw[:,0],GRID,rtol=1e-8)
            y=1/(raw[:,3]+1j*raw[:,4])
            cap=y.imag*1e9/(2*np.pi*raw[:,0])
            with np.load(native.DATA/label/"native.npz") as f:
                delta=abs(raw[:,:3]-f["cf"])
            report["samples"][label]=dict(rows=np.c_[raw,y.real,cap].tolist(),max_abs_delta_from_original_f_C_G=delta.max(axis=0).tolist())
        return report

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--template",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    output=run(args.exe,args.template)
    args.output.write_text(json.dumps(output,allow_nan=False,indent=2)+"\n",encoding="utf-8")
