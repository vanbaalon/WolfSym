"""Bounded F32-only safetensors plus content-addressed JSON manifests; no pickle."""
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import numpy as np
from dataclasses import asdict
from .features import VERSION as FEATURES,Shape
from .model import VERSION,Config,initialize,QUANTIZATION
from ..contracts import ACTION_V2
from ..serialization import digest_json

MAX_BYTES=128<<20


def sha(path):
    if Path(path).stat().st_size>MAX_BYTES:raise ValueError('artifact exceeds byte bound')
    result=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1<<20),b''):result.update(block)
    return result.hexdigest()


def atomic(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.part');temp.write_bytes(data);os.replace(temp,path)


def unique_pairs(pairs):
    out={}
    for key,value in pairs:
        if key in out:raise ValueError('duplicate JSON key')
        out[key]=value
    return out


def write_tensors(path,tensors):
    header={};pieces=[];offset=0
    for name,array in sorted(tensors.items()):
        value=np.asarray(array,dtype='<f4')
        if not np.isfinite(value).all():raise ValueError('non-finite checkpoint tensor')
        raw=value.tobytes();header[name]={'dtype':'F32','shape':list(value.shape),'data_offsets':[offset,offset+len(raw)]}
        offset+=len(raw);pieces.append(raw)
    encoded=json.dumps(header,separators=(',',':')).encode()
    encoded+=b' '*((-len(encoded))%8)
    if offset+len(encoded)+8>MAX_BYTES:raise ValueError('checkpoint exceeds byte bound')
    atomic(path,struct.pack('<Q',len(encoded))+encoded+b''.join(pieces))


def read_tensors(path,expected):
    path=Path(path)
    if path.is_symlink() or path.stat().st_size>MAX_BYTES:raise ValueError('invalid checkpoint size/path')
    raw=path.read_bytes()
    if len(raw)<10:raise ValueError('truncated safetensors')
    length=struct.unpack('<Q',raw[:8])[0]
    if not 2<=length<=1<<20 or length+8>len(raw):raise ValueError('invalid safetensors header bound')
    header=json.loads(raw[8:8+length],object_pairs_hook=unique_pairs)
    if set(header)!=set(expected):raise ValueError('checkpoint tensor names differ')
    body=memoryview(raw)[8+length:];result={};intervals=[]
    for name,shape in expected.items():
        item=header[name]
        if set(item)!={'dtype','shape','data_offsets'} or item['dtype']!='F32' or item['shape']!=list(shape):raise ValueError('checkpoint tensor shape/dtype mismatch')
        start,end=item['data_offsets']
        if type(start) is not int or type(end) is not int or start<0 or end>len(body) or end-start!=math.prod(shape)*4:raise ValueError('invalid tensor offsets')
        array=np.frombuffer(body[start:end],dtype='<f4').reshape(shape).copy()
        if not np.isfinite(array).all():raise ValueError('non-finite checkpoint')
        intervals.append((start,end));result[name]=array
    cursor=0
    for start,end in sorted(intervals):
        if start!=cursor:raise ValueError('overlap or hole in safetensors')
        cursor=end
    if cursor!=len(body):raise ValueError('trailing checkpoint bytes')
    return result


def save(directory,parameters,*,shape=None,training=None,optimizer=None):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    shape=shape or Shape()
    temporary=directory/'weights.pending';write_tensors(temporary,parameters)
    weight_sha=sha(temporary);weight_name=weight_sha+'.safetensors';os.replace(temporary,directory/weight_name)
    manifest={'schema':'neural-checkpoint/1','architecture':VERSION,'configuration':asdict(Config()),
              'features':FEATURES,'action_version':ACTION_V2,'shape':asdict(shape),
              'weights':weight_name,'weights_sha256':weight_sha,
              'parameter_count':sum(a.size for a in parameters.values()),
              'score_quantization':{'version':'score-grid/1','step':QUANTIZATION,'rounding':'nearest_ties_even','tie_break':'action_id'},
              'usage':'engineering_only','training':training or {}}
    if optimizer is not None:
        temporary=directory/'optimizer.pending';write_tensors(temporary,optimizer)
        checksum=sha(temporary);name=checksum+'.safetensors';os.replace(temporary,directory/name)
        manifest['optimizer']={'file':name,'sha256':checksum}
    manifest['id']=digest_json(manifest)
    atomic(directory/'checkpoint.json',(json.dumps(manifest,indent=2)+'\n').encode())
    return manifest


def load(directory):
    directory=Path(directory);path=directory/'checkpoint.json'
    if path.stat().st_size>1<<20:raise ValueError('checkpoint manifest too large')
    manifest=json.loads(path.read_text(),object_pairs_hook=unique_pairs)
    body=dict(manifest);ident=body.pop('id')
    if ident!=digest_json(body) or body['schema']!='neural-checkpoint/1' or body['architecture']!=VERSION or body['features']!=FEATURES or body['action_version']!=ACTION_V2:
        raise ValueError('incompatible checkpoint manifest')
    Config(**body['configuration']);shape=Shape(**body['shape'])
    if body.get('score_quantization')!={'version':'score-grid/1','step':QUANTIZATION,'rounding':'nearest_ties_even','tie_break':'action_id'}:
        raise ValueError('incompatible score quantization')
    if 'optimizer' in body:
        opt=body['optimizer'];checksum=opt['sha256'];path=directory/opt['file']
        if (len(checksum)!=64 or any(c not in '0123456789abcdef' for c in checksum)
            or opt['file']!=checksum+'.safetensors' or path.is_symlink()
            or not path.resolve().is_relative_to(directory.resolve()) or path.stat().st_size>MAX_BYTES):
            raise ValueError('invalid optimizer artifact path/size')
    name=body['weights'];weight=directory/name
    if name!=body['weights_sha256']+'.safetensors' or not weight.resolve().is_relative_to(directory.resolve()) or weight.stat().st_size>MAX_BYTES or sha(weight)!=body['weights_sha256']:
        raise ValueError('checkpoint weight checksum/path mismatch')
    expected={k:v.shape for k,v in initialize().items()}
    return read_tensors(weight,expected),manifest,shape
