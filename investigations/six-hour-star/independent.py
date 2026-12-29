from obtain import *
import gzip
import pandas as pd
TARGET="4690516883290136832"
def gaia(b):
 if b.startswith(b'PK'):
  with zipfile.ZipFile(io.BytesIO(b)) as z:
   items=[z.read(n) for n in z.namelist() if n.endswith((".csv",".csv.gz"))]
 else:items=[b]
 d=pd.concat([pd.read_csv(io.BytesIO(gzip.decompress(a) if a.startswith(b"\x1f\x8b") else a),dtype={"source_id":str,"transit_id":str}) for a in items],ignore_index=True)
 assert set(d.source_id)=={TARGET} and d.transit_id.is_unique
 return d
def gd():
 return download("gphot.zip","https://gea.esac.esa.int/data-server/data",dict(RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",ID=TARGET,RELEASE="Gaia DR4",FORMAT="csv",DATA_STRUCTURE="DATAMODEL_GAIA",VALID_DATA="false"),gaia)
