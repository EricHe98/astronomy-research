from archive import C
import requests,json
def observations():
 path=C/'mpc617.json'
 if not path.exists():
  r=requests.get('https://data.minorplanetcenter.net/api/get-obs',json={'desigs':['617'],'output_format':['ADES_DF']},timeout=100)
  r.raise_for_status()
  z=r.json()[0]['ADES_DF']
  assert len(z)>1000
  path.write_bytes(r.content)
 return json.loads(path.read_bytes())[0]['ADES_DF']
if __name__=='__main__':
 import collections
 r=observations()
 print(len(r),r[-1],flush=True)
 print(collections.Counter(a.get('stn') for a in r if a.get('obsTime','')>='2010').most_common(25))
