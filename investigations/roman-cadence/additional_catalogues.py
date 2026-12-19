"""Get only the same six catalogue columns around the four fixed positions in the other programmes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from catalogues import acquire,fs,cKDTree
from windows import read,unit,C
from counterpart_images import FOUR


def fetch(workers):
    d=read("additional_frames")
    stars=read("targets")
    p=stars[stars.id.isin(FOUR)]
    sky=cKDTree(unit(p.ra,p.dec))
    sub=d[d.eligible]
    assert len(sub)==sub.fileSetName.nunique()==328
    (C/"additional_patches").mkdir(exist_ok=True)
    s3=fs.S3FileSystem(anonymous=True,region="us-east-1")
    with ThreadPoolExecutor(workers) as pool:
        for i,_ in enumerate(pool.map(lambda a:acquire(a,sky,s3),sub.itertuples()),1):
            if i%50==0:
                print(i,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=4)
    fetch(parser.parse_args().workers)
