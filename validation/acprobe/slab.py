"""Independent dark-slab terminal controls. Recompute with python -m validation.acprobe.slab."""

import json
from pathlib import Path
import argparse
from dataclasses import replace

import numpy as np
from scipy.constants import epsilon_0, elementary_charge

from helioloop_device import Device,LinearResponse

from .probe import GRID,jobs,VT

HERE=Path(__file__).resolve().parent
LIMITS=json.loads((HERE/"criteria.json").read_text("utf8"))


def theory(p,frequencies,*,omit=False):
    """Continuum intrinsic admittance for equal mobilities and equal contact speeds."""
    layer,=p.layers
    if (layer.nc!=layer.nv or layer.doping or layer.mu_n!=layer.mu_p or
        len(set(p.left_contact+p.right_contact))!=1):
        raise ValueError("Requires symmetric intrinsic slab")
    length=layer.width_um*1e-4
    epsilon=epsilon_0*layer.eps/100
    density=layer.nc*np.exp(-layer.eg/(2*VT))
    sigma=2*elementary_charge*layer.mu_n*density
    alpha=1j*2*np.pi*np.asarray(frequencies)*epsilon/sigma
    k=length*np.sqrt((1+alpha)*sigma/(epsilon*layer.mu_n*VT))
    r=p.left_contact[0]*length/(layer.mu_n*VT)
    numerator=(1+alpha)*(1+r/4 if omit else 1)
    h=numerator/(2+(1+alpha)*r+alpha*k/np.tanh(k/2))
    return sigma/length*(1+alpha-2*h)


def secant(iv):
    """Two independent perturbation sizes in V, mA/cm²."""
    v,j=np.asarray(iv).T
    return np.array([(j[2+w]-j[2-w])*1e-3/(v[2+w]-v[2-w]) for w in (1,2)])


def ac(p,cells):
    device=Device(replace(p,cells_per_layer=cells))
    response=LinearResponse(device,device.equilibrium())
    return np.array([response.admittance(f) for f in GRID])


def impedance(row):
    data=np.array(row["cf"])
    np.testing.assert_allclose(data[:,0],GRID,rtol=1e-8)
    return 1/(data[:,3]+1j*data[:,4])


def relative(value,expected):
    return float(np.max(abs(value/expected-1)))


def evaluate():
    native=json.loads((HERE/"native.json").read_text("utf8"))["samples"]
    out={}
    def check(name,v):
        return dict(error=v,limit=LIMITS[name],passed=bool(v<=LIMITS[name]))
    dual={}
    for label,p,_,_ in jobs():
        if len(p.layers)!=1:
            continue
        ac_native=impedance(native[label])
        dc=secant(native[label]["iv"])
        helio=ac(p,160)
        if p.layers[0].doping:
            dual[label]=(ac_native,dc,helio)
            continue
        full=theory(p,GRID)
        omitted=theory(p,GRID,omit=True)
        exact_dc=theory(p,0.).real
        errors=[relative(ac(p,n),full) for n in [20,40,80]]+[relative(helio,full)]
        out[label]=dict(physical_dc_S_cm2=exact_dc,native_secants_S_cm2=dc.tolist(),
            apparent_q_C=elementary_charge*dc[0]/exact_dc,
            native_low_f_G_over_secant=ac_native[0].real/dc[0],
            physical_f_G_C=np.c_[GRID,full.real,full.imag*1e9/(2*np.pi*GRID)].tolist(),
            diagnostic_f_G_C=np.c_[GRID,omitted.real,omitted.imag*1e9/(2*np.pi*GRID)].tolist(),
            mesh_errors_at_20_40_80_160=errors,
            checks=dict(
              physical_solver=check("intrinsic_complex_relative",errors[-1]),
              mesh=check("helioloop_mesh_80_vs_160_relative",relative(ac(p,80),helio)),
              native_dc=check("intrinsic_dc_relative",relative(dc,exact_dc)),
              native_ac=check("intrinsic_complex_relative",relative(ac_native,full)),
              native_low_f_vs_dc=check("intrinsic_dc_to_low_frequency_relative",relative(ac_native[0].real,dc[0])),
              counterfactual=check("intrinsic_omitted_drive_counterfactual_relative",relative(ac_native,omitted))
            ))
    out["exchange"]={key:check("carrier_exchange_symmetry_relative",relative(a,b))
                     for key,a,b in zip(("native_ac","native_dc","physical_solver"),dual["pfilm"],dual["nfilm"])}
    return out


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--strict",action="store_true",help="Require physical agreement from native probes as well.")
    args=parser.parse_args()
    result=evaluate()
    text=json.dumps(result,indent=2,allow_nan=False)
    if args.output:
        args.output.write_text(text+"\n",encoding="utf8")
    else:
        print(text)
    failed=[]
    for case,entry in result.items():
        for key,obj in entry.get("checks",entry).items():
            if key=="counterfactual":
                continue
            if not obj["passed"] and (args.strict or not key.startswith("native")):
                failed.append(f"{case}/{key}")
    if failed:
        raise SystemExit(", ".join(failed))


if __name__=="__main__":
    run()
