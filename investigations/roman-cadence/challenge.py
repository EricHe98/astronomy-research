"""Falsification check using the real PSF, jitter and background of the bright southern neighbour."""
from sky import *
import argparse

CHALLENGE=14.743


def run(block,allow_jump=False):
    tagname=block+("_jump" if allow_jump else "")
    rows,obs,cube=stack(block,allow_jump)
    with np.load(path(LEAD,block)) as z:
        idx=np.flatnonzero(z["role"]=="target").item()
        t0=read("targets").set_index("id").loc[LEAD]
        pos=np.column_stack([(z["ra"]-t0.ra)*np.cos(np.deg2rad(t0.dec)),z["dec"]-t0.dec])*3600
        dist=np.linalg.norm(pos-pos[idx],axis=1)
        j=np.flatnonzero((z["role"]=="near")&(dist>.45)&(dist<1.25))
        star=j[np.argmax(z["flux0"][j])]
        target=pos[idx]
        rival=pos[star]
        scale=z["flux0"][idx]/z["flux0"][star]
        zp=np.nan_to_num(z["zp"])
    cube*=10**(.4*zp[:,None,None])
    optical=read("optical").set_index("id").loc[LEAD]
    t=(rows.hjd-rows.hjd.iloc[0]).to_numpy()
    shape=design(t,optical.f0,CHALLENGE)
    # Modulate the neighbour's observed image with an asymmetric triangular wave.
    # The 5 per cent half range is in units of the *target's* anchor flux.
    phase=(CHALLENGE*t+.237)%1
    wave=1-2*abs(phase-.35)/np.where(phase<.35,.35,.65)
    rad=np.hypot(E-rival[0],N-rival[1])
    taper=np.clip((.35-rad)/.14,0,1)
    fake=cube*(1+.05*scale*wave[:,None,None]*taper[None,:,:])
    out=[]
    for key,controls in zip(["pointing","field"],nuisance(rows,fake)):
        x=np.column_stack([shape,controls])
        q,groups,n=model(t,fake,x)
        p,images,info=locate(q[0])
        diff=np.linalg.norm(p[0]-p[1])
        d0=np.linalg.norm(p[0]-target)
        d1=np.linalg.norm(p[1]-rival)
        out.append(dict(visit=block,method=key,n=len(t),f=optical.f0,g=CHALLENGE,
                    rival_east=rival[0],rival_north=rival[1],half_range=.05*scale,
                    first_east=p[0,0],first_north=p[0,1],test_east=p[1,0],test_north=p[1,1],
                    first_error=d0,second_error=d1,separation=diff,passed=d0<.10 and d1<.10 and diff>.45))
        np.savez(C/f"challenge-{tagname}-{key}.npz",maps=images)
    p=pd.DataFrame(out)
    save(p,"challenge_"+tagname)
    print(p.round(4).to_string(index=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("block",choices=["early","late"])
    parser.add_argument("--allow-jump",action="store_true")
    args=parser.parse_args()
    run(args.block,args.allow_jump)
