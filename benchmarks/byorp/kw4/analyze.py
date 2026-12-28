"""Compare the circular secular prediction with paired WHM trajectories."""
import csv
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import uniform_filter1d
from compare import A, AS, DATA, ES, G1, HERE, INC, Julian_year, MB, N, P, YEAR, meshes

def secular():
    """Eq. (93) at e=0. Average projected facet areas over the Sun's orbit and synchronous rotation."""
    _, beta=meshes()
    a,b,c=beta.vertices[beta.faces].transpose(1,0,2)
    area=np.cross(b-a,c-a)/2
    normal=area/np.linalg.norm(area,axis=1)[:,None]
    # The paper's +x (outward) and +y (prograde) are opposite the PDS axes for the Fig. 10 case.
    phase=np.arange(720)*np.pi/360
    inc=np.radians(INC)
    pole=np.stack([np.sin(phase)*np.sin(inc),np.cos(phase)*np.sin(inc),np.full_like(phase,np.cos(inc))])
    # Over solar longitude the mean positive incidence cosine is the projected normal length divided by pi.
    mean=np.sqrt(np.maximum(0.,1-(normal@pole)**2)).mean(axis=1)/np.pi
    coeff=-(mean@area)*[-1,-1,1]
    pressure=G1/AS**2/np.sqrt(1-ES**2)
    rate=2/N*pressure*(2/3)*coeff[1]/MB*100*Julian_year
    print("Mean area vector (m²)",coeff,"circular da/dt (cm/yr)",rate)
    return rate

def fluence(t):
    """Cumulative normalized inverse-square flux is unwrapped true anomaly divided by 2 pi."""
    m=2*np.pi*t/YEAR-np.pi
    u=m.copy()
    for _ in range(10):
        u-=(u-ES*np.sin(u)-m)/(1-ES*np.cos(u))
    f=np.arctan2(np.sqrt(1-ES**2)*np.sin(u),np.cos(u)-ES)
    return (np.unwrap(f)+np.pi)/(2*np.pi)

def measure(kind,side,steps):
    dark='dark_in' if side=='in' and kind!='beta' else 'dark'
    with np.load(DATA/f"{kind}_{side}_{steps}.npz") as lit,np.load(DATA/f"{kind}_{dark}_{steps}.npz") as control:
        t=lit['t']
        assert np.array_equal(t,control['t']) and np.isclose(t[-1],YEAR)
        da=100*(lit['a']-control['a'])
        f=fluence(t)
        # Short-period oscillations are much larger than the signal. Fit a free intercept.
        rate=np.polyfit(f,da,1)[0]*Julian_year/YEAR
        def window(n):
            start=t<n*P
            end=t>YEAR-n*P
            return (da[end].mean()-da[start].mean())/(f[end].mean()-f[start].mean())*Julian_year/YEAR
        row=[kind,side,steps,rate,window(16),window(32),1.5*P*rate/(100*A),abs(lit['angle']).max(),lit['lz'][-1]]
        print(kind,side,steps,*[round(v,4) for v in row[3:]])
        return row,t,da,f

if __name__=="__main__":
    theory=secular()
    rows=[]
    for kind in ("beta","both","quad"):
        for side in ("in","out"):
            for steps in (64,128):
                row,t,da,f=measure(kind,side,steps)
                rows.append(row)
    with (HERE/"rates.csv").open("w",newline="") as fp:
        writer=csv.writer(fp,lineterminator="\n")
        writer.writerow(["model","PDS_x","steps_per_period","fit_cm_yr","end16_cm_yr","end32_cm_yr","kepler_equivalent_dP_s_yr","max_abs_libration_deg","photon_Lz_kg_m2_s"])
        writer.writerows(rows)
