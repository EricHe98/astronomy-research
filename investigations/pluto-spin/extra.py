from judge import *
def extrapolate():
 with open(ROOT/'extra.csv','w',newline='') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(['proposal','group','emission_mjd','solar_angle','moon','sine0','sine1','sine2','fixed0','wobble0'])
  for pid in [10786,1658]:
   d=future(pid)
   for m in (0,1):
    pars=read(2,m)
    vals=np.array([forecast(m,d,k,pars[k][0]) for k in ['sine0','sine1','sine2','fixed0','wobble0']])
    for i,row in enumerate(d):
     w.writerow([pid,int(row[7]),f'{row[0]:.7f}',f'{row[2]:.6f}',m,*[f'{y:.6f}' for y in vals[:,i]]])
if __name__=='__main__':extrapolate()
