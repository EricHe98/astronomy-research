"""Read verifiable square cutouts from Roman ASDF L2 images over HTTP ranges.

The ASDF block index identifies planes. Walk length-prefixed LZ4 chunks, and
use partial reads only when the LZ4 token proves the chunk is all literals.
"""
import hashlib
import io
import re
import struct

import asdf
import lz4.block
import numpy as np
import requests
import yaml
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


class RomanImage:
    def __init__(self, dataset, program=1055):
        self.url = (f'https://stpubdata.s3.us-east-1.amazonaws.com/roman/public/'
                    f'{program}/L2/{dataset}_cal.asdf')
        self.session = requests.Session()
        self.session.mount('https://', HTTPAdapter(max_retries=Retry(
            total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])))
        self.transferred = 0
        self.version = None
        self.etag = None
        head = self.read(0, 131072)
        while b'\n...\n' not in head and len(head) < 4 * 1024**2:
            head += self.read(len(head), 131072)
        tree = head[:head.index(b'\n...\n') + 5]
        self.header_hash = hashlib.sha256(tree).hexdigest()
        self.asdf = asdf.open(io.BytesIO(tree), lazy_load=True, memmap=False, lazy_tree=True)
        self.root = self.asdf['roman']
        self.meta = self.root['meta']
        index = self.read(self.size - 8192, 8192).split(b'#ASDF BLOCK INDEX\n')[-1]
        self.offsets = yaml.safe_load(index.decode('ascii'))
        self.planes = {}
        for key in ('data', 'dq', 'err', 'dq2'):
            m = re.search(rb'\n  '+key.encode()+rb': !core/ndarray-[^\n]+\n    source: (\d+)\n    datatype: (\w+)\n    byteorder: (\w+)\n    shape: \[(\d+), (\d+)\]',tree)
            if m is None:
                raise ValueError(f'Missing or unrecognized {key} format')
            src, kind, order, ny, nx = m.groups()
            if order != b'little':
                raise ValueError('Unsupported byte order')
            self.planes[key] = (self.offsets[int(src)], np.dtype(kind.decode()).newbyteorder('<'), int(ny), int(nx))

    def read(self, start, n):
        headers = {'Range': f'bytes={start}-{start+n-1}'}
        if self.etag:
            headers['If-Match'] = self.etag
        with self.session.get(self.url, headers=headers, timeout=(15,90), stream=True) as r:
            r.raise_for_status()
            cr = r.headers.get('Content-Range','')
            if r.status_code != 206 or not cr.startswith(f'bytes {start}-{start+n-1}/'):
                raise ValueError(f'Bad range response: {cr}')
            self.size = int(cr.split('/')[1])
            self.etag = r.headers['ETag']
            self.version = r.headers.get('x-amz-version-id')
            payload = r.content
        if len(payload) != n:
            raise IOError('Incomplete response')
        self.transferred += n
        return payload

    def patch(self, key, x0, y0, side):
        off, dtype, ny, nx = self.planes[key]
        if min(x0,y0)<0 or x0+side>nx or y0+side>ny:
            raise ValueError('Patch crosses edge')
        header = self.read(off,54)
        if header[:4] != b'\xd3BLK' or int.from_bytes(header[30:38],'big') != nx*ny*dtype.itemsize:
            raise ValueError('Invalid ASDF block')
        pos = off + 6 + int.from_bytes(header[4:6],'big')
        lo = (y0*nx+x0)*dtype.itemsize
        hi = ((y0+side-1)*nx+x0+side)*dtype.itemsize
        if header[10:14] == bytes(4):
            raw = self.read(pos+lo,hi-lo)
        elif header[10:14] == b'lz4\x00':
            raw = bytearray()
            cursor = 0
            while cursor < hi:
                prefix = self.read(pos,9)
                length = struct.unpack('>I', prefix[:4])[0]
                uncompressed = int.from_bytes(prefix[4:8], 'little')
                if not 0 < uncompressed <= nx*ny*dtype.itemsize or length < 5:
                    raise ValueError('Invalid compressed chunk')
                left, right = max(0,lo-cursor), min(uncompressed,hi-cursor)
                if left < right:
                    # A literal-only LZ4 block has one token, a length field,
                    # and exactly the advertised number of literal bytes.
                    q, rem = divmod(max(0,uncompressed-15),255)
                    expected = b'\xf0' + b'\xff'*q + bytes([rem])
                    if (uncompressed >= 15 and length == 4+len(expected)+uncompressed
                            and self.read(pos+8,len(expected)) == expected):
                        raw.extend(self.read(pos+8+len(expected)+left,right-left))
                    else:
                        decoded = lz4.block.decompress(self.read(pos+4,length))
                        if len(decoded) != uncompressed:
                            raise ValueError('LZ4 length mismatch')
                        raw.extend(decoded[left:right])
                cursor += uncompressed
                pos += 4 + length
        else:
            raise ValueError(f'Unsupported compression {header[10:14]!r}')
        if len(raw) != hi-lo:
            raise IOError('Incomplete plane patch')
        flat = np.frombuffer(raw,dtype=dtype)
        return np.stack([flat[i*nx:i*nx+side] for i in range(side)])

    def close(self):
        self.asdf.close()
        self.session.close()
