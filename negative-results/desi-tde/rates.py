"""Illustrative expected counts, with every input printed."""
import json
epochs=6435196
cases={'skeptical':(5e-6,0.1,0.05),'nominal':(2e-5,0.3,0.15),'optimistic':(5e-5,0.5,0.3)}
out={k:{'rate_per_galaxy_year':r,'visibility_years':t,'end_to_end_completeness':c,'expected':epochs*r*t*c} for k,(r,t,c) in cases.items()}
print(json.dumps(out,indent=1)); json.dump(out,open('negative-results/desi-tde/rates.json','w'),indent=1)
