"""Thin binding to the installed Gmsh 4.x C API. All allocated arrays freed.
Native OpenCASCADE fragmentation makes material interfaces share topology.
"""
from typing import Any as _EDAAny
import ctypes as C
import ctypes.util
import threading
import logging
from ..observability import emit
from ..errors import WorkerError
from pathlib import Path
import numpy as np
from ..spec import require

I=C.c_int; Z=C.c_size_t; D=C.c_double; P=C.POINTER; IP=P(I); ZP=P(Z); DP=P(D)
LOCK=threading.RLock()

class Gmsh:
    def __init__(self: 'Gmsh') -> None:
        library=ctypes.util.find_library('gmsh')
        require(library is not None,"Gmsh shared library unavailable")
        self.lib=C.CDLL(library)
        self.lib.gmshFree.argtypes=[C.c_void_p];self.lib.gmshFree.restype=None
    def call(self: 'Gmsh',name: '_EDAAny',types: '_EDAAny',*args: '_EDAAny') -> None:
        f=getattr(self.lib,'gmsh'+name);f.argtypes=[*types,IP];f.restype=None
        err=I();f(*args,C.byref(err));require(err.value==0,"Gmsh "+name+" failed: "+str(err.value))
    def __enter__(self: 'Gmsh') -> 'Gmsh | None':
        LOCK.acquire()
        initialized=False
        try:
            self.call('Initialize',[I,P(C.c_char_p),I,I],0,None,0,0)
            initialized=True
            self.option('General.Terminal',0)
            self.call('ModelAdd',[C.c_char_p],b'eda_conformal')
            return self
        except BaseException:
            try:
                if initialized:self.call('Finalize',[])
            except Exception as exc:
                emit(logging.ERROR,"native_cleanup_failed",error_type=type(exc).__name__)
            finally:LOCK.release()
            raise
    def __exit__(self: 'Gmsh',exc_type: '_EDAAny',exc: '_EDAAny',tb: '_EDAAny') -> 'bool':
        try:self.call('Finalize',[])
        except Exception as cleanup:
            emit(logging.ERROR,"native_cleanup_failed",error_type=type(cleanup).__name__)
            if exc is None:raise WorkerError("Native CAD cleanup failed") from cleanup
        finally:LOCK.release()
        return False
    def option(self: 'Gmsh',key: '_EDAAny',value: '_EDAAny') -> None:self.call('OptionSetNumber',[C.c_char_p,D],key.encode(),value)
    def array(self: 'Gmsh',p: '_EDAAny',n: '_EDAAny',dtype: '_EDAAny') -> '_EDAAny':
        try:return np.ctypeslib.as_array(p,shape=(n,)).astype(dtype,copy=True) if n else np.empty(0,dtype)
        finally:
            if p:self.lib.gmshFree(p)
    def field_add(self: 'Gmsh',kind: '_EDAAny') -> '_EDAAny':
        f=self.lib.gmshModelMeshFieldAdd;f.argtypes=[C.c_char_p,I,IP];f.restype=I;err=I()
        tag=f(kind.encode(),-1,C.byref(err));require(err.value==0 and tag>0,"Gmsh mesh field creation")
        return tag
    def field_number(self: 'Gmsh',tag: '_EDAAny',key: '_EDAAny',value: '_EDAAny') -> None:
        self.call('ModelMeshFieldSetNumber',[I,C.c_char_p,D],tag,key.encode(),value)
    def field_numbers(self: 'Gmsh',tag: '_EDAAny',key: '_EDAAny',values: '_EDAAny') -> None:
        a=np.ascontiguousarray(values,dtype=float)
        self.call('ModelMeshFieldSetNumbers',[I,C.c_char_p,DP,Z],tag,key.encode(),a.ctypes.data_as(DP),a.size)
    def background(self: 'Gmsh',tag: '_EDAAny') -> None:self.call('ModelMeshFieldSetAsBackgroundMesh',[I],tag)
    def import_step(self: 'Gmsh',path: '_EDAAny') -> '_EDAAny':
        p=IP();n=Z()
        self.call('ModelOccImportShapes',[C.c_char_p,P(IP),P(Z),I,C.c_char_p],str(path).encode(),C.byref(p),C.byref(n),1,b'step')
        return self.array(p,n.value,np.int32).reshape(-1,2)
    def fragment(self: 'Gmsh',volumes: '_EDAAny') -> 'list[_EDAAny] | None':
        if len(volumes)==1:return [volumes]
        a=np.ascontiguousarray(volumes[:1],np.int32).ravel();b=np.ascontiguousarray(volumes[1:],np.int32).ravel()
        out=IP();n=Z();maps=P(IP)();counts=ZP();m=Z()
        self.call('ModelOccFragment',[IP,Z,IP,Z,P(IP),P(Z),P(P(IP)),P(ZP),P(Z),I,I,I],
                  a.ctypes.data_as(IP),a.size,b.ctypes.data_as(IP),b.size,C.byref(out),C.byref(n),C.byref(maps),C.byref(counts),C.byref(m),-1,1,1)
        self.array(out,n.value,np.int32)
        try:return [self.array(maps[i],counts[i],np.int32).reshape(-1,2) for i in range(m.value)]
        finally:
            if maps:self.lib.gmshFree(maps)
            if counts:self.lib.gmshFree(counts)
    def mass(self: 'Gmsh',tag: '_EDAAny') -> '_EDAAny':
        out=D();self.call('ModelOccGetMass',[I,I,P(D)],3,int(tag),C.byref(out));return out.value
    def nodes(self: 'Gmsh') -> 'tuple[_EDAAny, ...]':
        ids=ZP();ni=Z();coords=DP();nc=Z();param=DP();np_=Z()
        self.call('ModelMeshGetNodes',[P(ZP),P(Z),P(DP),P(Z),P(DP),P(Z),I,I,I,I],
                  C.byref(ids),C.byref(ni),C.byref(coords),C.byref(nc),C.byref(param),C.byref(np_),-1,-1,0,0)
        i=self.array(ids,ni.value,np.int64);x=self.array(coords,nc.value,float).reshape(-1,3)
        self.array(param,np_.value,float);return i,x
    def elements(self: 'Gmsh',tag: '_EDAAny',kind: '_EDAAny') -> '_EDAAny':
        ids=ZP();ni=Z();nodes=ZP();nn=Z()
        self.call('ModelMeshGetElementsByType',[I,P(ZP),P(Z),P(ZP),P(Z),I,Z,Z],
                  kind,C.byref(ids),C.byref(ni),C.byref(nodes),C.byref(nn),tag,0,1)
        i=self.array(ids,ni.value,np.int64);t=self.array(nodes,nn.value,np.int64).reshape(-1,4 if kind==4 else 10)
        require(len(i)==len(t),"Gmsh element count");return t
    def refs(self: 'Gmsh',kind: '_EDAAny') -> '_EDAAny':
        name=C.c_char_p();dim=I();order=I();n=I();coords=DP();nc=Z();primary=I()
        self.call('ModelMeshGetElementProperties',[I,P(C.c_char_p),IP,IP,IP,P(DP),P(Z),IP],
                  kind,C.byref(name),C.byref(dim),C.byref(order),C.byref(n),C.byref(coords),C.byref(nc),C.byref(primary))
        if name:self.lib.gmshFree(name)
        return self.array(coords,nc.value,float).reshape(n.value,dim.value)
