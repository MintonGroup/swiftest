"""Moshup–Squannit, McMahon & Scheeres (2010), Tables 1–3. SI throughout."""
import argparse
import hashlib
import io
from pathlib import Path
import tempfile
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
from scipy.constants import astronomical_unit, c, Julian_year
from scipy.spatial.transform import Rotation
import swiftest
from swiftest.shape import load_shape

HERE = Path(__file__).resolve().parent
DATA = HERE / "runs"
URL = "https://sbnarchive.psi.edu/pds4/non_mission/gbo.ast.jpl.radar.shape_models_V1_0.zip"
SHA = "d8cbc8d847c7568d7ddf06b92b4ae5ab2775bcb3dd0e1116050a2d75a468112e"
MA, MB = 2.353e12, 1.35e11
A, E = 2548., .0004
AS, ES = .642*astronomical_unit, .6884
GM = 1.3271244e20
G1 = 1e17
INC, NODE = 168.07, -28.1487
YEAR = 2*np.pi*np.sqrt(AS**3/GM)
MU = 6.67430e-11*(MA+MB)
N = np.sqrt(MU/A**3)
P = 2*np.pi/N
Z = np.array([0.,0.,1.])

def meshes():
    DATA.mkdir(exist_ok=True)
    archive = DATA / "radar.zip"
    if not archive.exists():
        with urlopen(URL, timeout=60) as response:
            raw = response.read()
        if hashlib.sha256(raw).hexdigest()!=SHA:
            raise ValueError("Unexpected PDS bundle")
        archive.write_bytes(raw)
    raw = archive.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=SHA:
        raise ValueError("Invalid local PDS bundle")
    models=[]
    with tempfile.TemporaryDirectory() as tmp, ZipFile(io.BytesIO(raw)) as bundle:
        for body in ["primary","secondary"]:
            name=f"a66391_1999kw4_{body}.obj"
            path=Path(tmp)/name
            path.write_bytes(bundle.read(next(p for p in bundle.namelist() if p.endswith('/'+name))))
            m=load_shape(path,unit="km",repair=False).to("m").centered()
            m.check()
            assert m.nface == (9168 if body=="primary" else 2292)
            models.append(m)
    return models

def run(kind, steps, days=None):
    alpha,beta=meshes()
    full=not kind.startswith("beta")
    dark="dark" in kind
    flip=kind.endswith("in")
    duration=YEAR if days is None else days*86400
    count=round(duration/P*steps)
    dt=duration/count
    with tempfile.TemporaryDirectory() as root:
        sim=swiftest.Simulation(simdir=root,integrator="whm",DU="m",MU="kg",TU="s",
            general_relativity=False,rotation=True,facet_radiation=not dark,
            dt=dt,tstop=duration,istep_out=max(1,steps//16),verbose=False)
        # The mutual orbit starts at periapse in the xy plane. Tilt the primary 3 degrees in the full runs.
        alpha_rot=Rotation.from_euler("x",3,degrees=True)
        primary=dict(shape=alpha,shape_lmax=2 if kind.startswith("quad") else 0,rot=alpha_rot.apply(Z)*360/(2.7645*3600),
            attitude=np.roll(alpha_rot.as_quat(),1)) if full else dict(radius=1.)
        sim.add_body(name="Moshup",mass=MA,rh=Z*0,vh=Z*0,**primary)
        # Explicit input attitudes refer to the PDS axes. The two long-axis directions are distinct.
        moon={} if full else dict(Ip=[.4]*3)
        ecc=E if full else 0.
        sim.add_body(name="Squannit",mass=MB,shape=beta,rh=[A*(1-ecc),0.,0.],
            vh=[0.,N*A*np.sqrt((1+ecc)/(1-ecc)),0.],rot=Z*np.degrees(N),
            attitude=[0.,0.,0.,1.] if flip else [1.,0.,0.,0.],**moon)
        # Start at heliocentric aphelion, with the Sun on the solar ascending node.
        frame=Rotation.from_euler("ZX",[NODE,INC],degrees=True)
        outer=sim.add_external_perturbers(host_rh=frame.apply([-AS*(1+ES),0.,0.]),
            host_vh=frame.apply([0.,-np.sqrt(GM/AS*(1-ES)/(1+ES)),0.]), step_multiplier=1,verbose=False)
        outer.add_body(name="Sun",Gmass=GM,radius=6.957e8,luminosity=4*np.pi*c*G1,rh=Z*0,vh=Z*0)
        sim.run()
        ds=sim.to_xarray("data")
        b=ds.sel(name="Squannit")
        t=b.time.values
        r,v=b.rh.values,b.vh.values
        x=Rotation.from_quat(np.roll(b.attitude.values,-1,axis=1)).apply([1.,0.,0.])
        h=np.cross(r,v)
        angle=np.degrees(np.arctan2(np.sum(np.cross(r,x)*h,axis=1)/np.linalg.norm(h,axis=1),np.sum(r*x,axis=1)))
        angle=(angle+90)%180-90
        ledger=sim.ledger
        l=ledger[ledger.name=="facet_radiation"]
        work=np.zeros_like(t) if dark else np.asarray(l.E)
        lz=np.zeros_like(t) if dark else np.asarray(l.L.z)
        assert np.isclose(t[-1],duration)
        path=DATA/f"{kind}_{steps}.npz"
        np.savez(path,t=t,a=b.a.values,e=b.e.values,angle=angle,work=work,lz=lz,h=h,r=r,v=v)
        print(path,len(t),t[-1],b.a.values[[0,-1]],angle.min(),angle.max(),work[-1],lz[-1],flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("kind",choices=[k+"_"+o for k in ["both","beta","quad"] for o in ["in","out","dark","dark_in"]])
    p.add_argument("steps",type=int)
    p.add_argument("--days",type=float)
    args=p.parse_args()
    run(args.kind,args.steps,args.days)
