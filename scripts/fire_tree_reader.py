"""Read small HDF5 metadata pages and contiguous data ranges over HTTP."""
from functools import lru_cache
import io
from threading import local

import h5py
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

_thread=local()


def session():
    if not hasattr(_thread,"http"):
        _thread.http=requests.Session()
        _thread.http.mount("https://",HTTPAdapter(max_retries=Retry(total=3,backoff_factor=.4,
                                  status_forcelist=[429,500,502,503,504])))
    return _thread.http


def download_range(url,start,end):
    headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"}
    with session().get(url,headers=headers,stream=True,timeout=60) as response:
        response.raise_for_status()
        field=response.headers.get("Content-Range","")
        prefix=f"bytes {start}-{end}/"
        if not field.startswith(prefix):
            raise ValueError("The data server did not honor the byte range")
        size=int(field[len(prefix):])
        data=response.content
    if len(data)!=end-start+1:
        raise IOError("Incomplete tree range")
    return data,size


class Metadata(io.RawIOBase):
    def __init__(self,url):
        self.url=url
        self.size=download_range(url,0,7)[1]
        self.position=0

    def tell(self):
        return self.position

    def seek(self,offset,whence=0):
        reference=(0,self.position,self.size)[whence]
        self.position=reference+offset
        return self.position

    @lru_cache(maxsize=128)
    def page(self,i):
        start=i*32768
        return download_range(self.url,start,min(self.size,start+32768)-1)[0]

    def readinto(self,buffer):
        start=self.position
        end=min(self.size,start+len(buffer))
        if end<=start:
            return 0
        pages=b"".join(self.page(i) for i in range(start//32768,(end-1)//32768+1))
        buffer[:end-start]=pages[start%32768:start%32768+end-start]
        self.position=end
        return end-start


class Tree:
    def __init__(self,url):
        self.url=url
        self.fields={}
        mapping=dict(link="progenitor.main.index",snap="snapshot",phantom="am.phantom",
                     dis0="host.distance",dis1="host2.distance",vel0="host.velocity",vel1="host2.velocity")
        header=Metadata(url)
        self.size=header.size
        with h5py.File(header,"r") as f:
            for field,name in mapping.items():
                array=f[name]
                if array.chunks or array.id.get_offset() is None:
                    raise ValueError("This extractor requires contiguous HDF5 storage")
                self.fields[field]=(array.id.get_offset(),array.dtype,1 if array.ndim==1 else array.shape[1])
        header.page.cache_clear()

    def array(self,name,lo,hi):
        offset,dtype,cols=self.fields[name]
        size=dtype.itemsize*cols
        start,end=offset+lo*size,offset+hi*size-1
        raw,total=download_range(self.url,start,end)
        if total!=self.size:
            raise ValueError("Tree length changed during extraction")
        values=np.frombuffer(raw,dtype=dtype)
        return values.reshape(-1,cols) if cols>1 else values
