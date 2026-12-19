"""Conditional scales to interpret the proposed orbits and brightness changes."""
from astropy.constants import GM_sun,R_sun
from catalogues import np,read,save


def fraction(width):
    return -np.expm1(-.4*np.log(10)*width)


def main():
    x=read("targets")
    cols="source_id frequency_error bp_rp pmra pmdec parallax parallax_error ruwe ipd_frac_multi_peak".split()
    q=x.merge(read("field")[cols],on="source_id",validate="one_to_one")
    # Pietrzynski et al. (2019), 49.59 +/- 0.09 statistical +/- 0.54 systematic kpc.
    mod=5*np.log10(49590/10)
    q["G_if_LMC_no_extinction"]=q.phot_g_mean_mag-mod
    q["model_loss_percent"]=100*fraction(q.width)
    q["period_h"]=24*q.period
    q["period_error_s"]=86400*q.period**2*q.frequency_error
    q["parallax_snr"]=q.parallax/q.parallax_error
    # Keplerian circular illustrative binary, same mass in both components.
    for total in [1,2,6]:
        sep=(GM_sun.value*total*(86400*q.period/(2*np.pi))**2)**(1/3)/R_sun.value
        q[f"a_Rsun_at_{total}Msun"]=sep
        q[f"lobe_Rsun_at_{total}Msun"]=sep*.49/(.6+np.log(2.))
    save(q,"physical")
    print("Illustrative distance modulus",round(mod,4),"mag")
    for key in ["primary","positive"]:
        z=q[q[key]]
        print(key,len(z))
        for c in ["period_h","period_error_s","phot_g_mean_mag","G_if_LMC_no_extinction","bp_rp",
                  "ipd_frac_multi_peak","model_loss_percent","a_Rsun_at_2Msun","lobe_Rsun_at_2Msun"]:
            print(c,np.round(z[c].quantile([.25,.5,.75]).to_numpy(),4))


if __name__=="__main__":
    main()
