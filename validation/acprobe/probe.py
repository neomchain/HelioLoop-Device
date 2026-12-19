"""Optional external DC/AC probe. No inputs from this script enter the simulator."""

import argparse
from dataclasses import replace
from hashlib import sha256
import json
from math import log
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from helioloop_device import Layer, Project
from ..native import cases, deck, set_field
from ..compare import table

VT = .0259
GRID = np.logspace(3, 6, 7)


def jobs():
    """Name, fixture, fixed work functions (left and right), positive contact."""
    film=Layer("film",1.,0.,eg=.8,nc=1.e18,nv=1.e18,mu_n=100.,mu_p=100.)
    base=Project("symmetry",(film,),spectrum=(),left_contact=(1e7,1e7),right_contact=(1e7,1e7),statistics_convention="legacy-25.9mV")
    midgap=film.chi+film.eg/2
    for label,speed in (("fast",1e7),("slow",1e4),("medium",1e5)):
        p=replace(base,left_contact=(speed,speed),right_contact=(speed,speed))
        yield label,p,(midgap,midgap),1
    yield "reversebias",base,(midgap,midgap),-1
    for label,sign in (("pfilm",-1),("nfilm",1)):
        part=replace(film,doping=sign*1e15)
        yield label,replace(base,layers=(part,)),(None,None),1

    model=replace(next(cases())[1],spectrum=(),statistics_convention="legacy-25.9mV")
    emitter,body=model.layers
    left=emitter.chi+VT*log(emitter.nc/emitter.doping)
    right=body.chi+body.eg-VT*log(body.nv/(-body.doping))
    for label,phi in (
        ("flat",(None,None)),("leftfixed",(left,None)),("rightfixed",(None,right)),
        ("bothfixed",(left,right)),("barrier",(left,right-0.1))
    ):
        yield label,model,phi,1
        yield label+"mirror",replace(model,layers=model.layers[::-1]),phi[::-1],-1


def make_deck(project,template,work,bias):
    text=set_field(deck(project,template),"voltage V applied to",str(bias))
    def contact(block,w):
        if w is None:
            return block
        block=set_field(block,"flatband","0")
        block=set_field(block,"recalculate",f"0\nFi_m : {w:.12f} [eV]")
        return block
    prefix,sections=text.split("\nback contact\n")
    left,layers=sections.split("\nlayer\n",1)
    layers,right=layers.split("\nfront contact\n")
    return prefix+"\nback contact\n"+contact(left,work[0])+"\nlayer\n"+layers+"\nfront contact\n"+contact(right,work[1])


def external(root,exe,template,fixtures=jobs):
    root.mkdir()
    for f in exe.parent.iterdir():
        if f.is_file() and (f==exe or f.suffix.lower() in (".uir",".dll",".txt")):
            shutil.copy2(f,root/f.name)
        if f.is_dir() and f.name in ("def","script","generation","spectrum","absorption","filter","grading","materials","occupation","optcapt","scaling","measurements"):
            shutil.copytree(f,root/f.name)
    (root/"results").mkdir()
    body="// SCAPS script\nset quitscript.quitSCAPS\nset script_display_mode.fully_suppressed\n"
    hashes={}
    for label,p,phi,bias in fixtures():
        d=root/"def"/(label+".def")
        d.write_text(make_deck(p,template,phi,bias),encoding="latin1")
        hashes[label]=sha256(d.read_bytes()).hexdigest()
        body+=f"""load definitionfile {label}.def
clear actions
action workingpoint.temperature 300
action workingpoint.voltage 0
action workingpoint.frequency 1000000
action dark
"""
        if len(p.layers)==1:
            body+=f"""action iv.doiv
action iv.startV -0.0002
action iv.stopV 0.0002
action iv.points 5
action iv.continueafterVoc
calculate singleshot
save results.iv {label}.iv
clear actions
action dark
"""
        body+=f"""action cf.docf
action cf.startf 1000
action cf.stopf 1000000
action cf.points.per.decade 2
calculate singleshot
save results.cf {label}.cf
save results.ac {label}.ac
"""
    path=root/"script/probe.script"
    path.write_text(body+"set quitscript.quitSCAPS\n",encoding="ascii")
    run=subprocess.run([str(root/exe.name),path.name],cwd=root,check=False,
        timeout=240,creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
    if run.returncode not in (0,6):
        raise RuntimeError(f"Reference program exit {run.returncode}")
    return dict(script_sha256=sha256(path.read_bytes()).hexdigest(),deck_sha256=hashes,exit=run.returncode)


def rows(folder,label,key,header,marker,count):
    text=(folder/f"{label}.{key}").read_text("latin1")
    block=text.split(header)[-1]
    if f"{label}.def" not in block or "Calculation in dark" not in block:
        raise ValueError(f"Unexpected measurement in {label}.{key}")
    data=block.split(marker)[-1].splitlines()[1:]
    data=[list(map(float,line.split())) for line in [line for line in data if line.strip()][:count]]
    if len(data)!=count:
        raise ValueError(f"Incomplete measurement in {label}.{key}")
    return np.array(data)


def parse(root,fixtures=jobs):
    folder=root/"results"
    for label,p,work,bias in fixtures():
        ac=folder/(label+".ac")
        txt=ac.read_text("latin1")
        if f"{label}.def" not in txt or float(re.search(r"Calculation at actual bias voltage\s+(\S+)",txt)[1])!=0 or float(re.search(r"Calculation at actual frequency\s+(\S+)",txt)[1])!=GRID[-1]:
            raise ValueError(f"Incorrect AC point {label}")
        cf=rows(folder,label,"cf","Simulation of C-f curves","f(Hz)",7)
        np.testing.assert_allclose(cf[:,0],GRID,rtol=1e-8)
        a=table(ac,"i\t")
        result=dict(work_function_eV=work,bias_setting=bias,cf=cf[:,:5].tolist(),ac_endpoints=a[[0,-1],:16].tolist())
        if len(p.layers)==1:
            iv=rows(folder,label,"iv","Simulation of I-V curves","v(V)",5)
            iv=iv[iv[:,0].argsort()]
            np.testing.assert_allclose(iv[:,0],np.linspace(-2e-4,2e-4,5),atol=1e-10)
            result["iv"]=iv[:,:2].tolist()
        yield label,result


def compare(root,rea,samples,pairs=None):
    for key,values in samples.items():
        path=root/key
        path.mkdir()
        np.savetxt(path/"cf.tsv",values["cf"],delimiter="\t",fmt="%.8e")
    if pairs is None:
        pairs=(("fast","reversebias"),("pfilm","nfilm"),("flat","bothfixed"),("flat","flatmirror"))
    for a,b in pairs:
        args={k:dict(kind="path",path=str(root/name)) for k,name in (("left",a),("right",b))}
        data=json.loads(subprocess.check_output(["node",str(rea),"compare-artifacts",json.dumps(args),"--json"],timeout=120))
        info=data["normalized_result"]
        yield f"{a}_vs_{b}",dict(provider=data["provider"],status=info["status"],summary=info["summary"],evidence_id=data["evidence_id"])


def main(fixtures=jobs,pairs=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--template",type=Path,required=True)
    parser.add_argument("--rea",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    with TemporaryDirectory(prefix="hl_acprobe_") as tmp:
        root=Path(tmp)
        info=external(root/"native",args.exe.resolve(),args.template.resolve(),fixtures)
        samples=dict(parse(root/"native",fixtures))
        report=dict(sha256={k:sha256(path.read_bytes()).hexdigest() for k,path in (("exe",args.exe),("template",args.template))},
           cf_columns=["Hz","nF/cm2","S/cm2","Zre_ohm_cm2","Zim_ohm_cm2"],
           iv_columns=["V","mA/cm2"],
           ac_endpoint_columns=["index","um","Jn_re","Jn_im","Jp_re","Jp_im","Jd_re","Jd_im","J_re","J_im","psi_re","psi_im","Fn_re","Fn_im","Fp_re","Fp_im"],
           run=info,samples=samples)
        if args.rea:
            report["rea"]=dict(compare(root,args.rea.resolve(),samples,pairs))
        args.output.write_text(json.dumps(report,allow_nan=False,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
