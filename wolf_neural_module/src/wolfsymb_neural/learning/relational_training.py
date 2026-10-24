"""Paired bounded sparse/DAG geometry pilot; identical cases, orders and updates."""
from collections import defaultdict
import base64
import json
from pathlib import Path
import time
import numpy as np
from .. import kernel
from ..contracts import Budget
from ..garden.store import GardenStore
from ..serialization import digest_json,load_json
from . import relational as R,controller as M,controller_data as D
from .arithmetic import Encoder
from .checkpoint import atomic,sha,write_tensors,read_tensors


def frames(dataset,maximum=16):
    dataset=Path(dataset);_,manifest=D.load(dataset);groups=defaultdict(list);held=[]
    for case in manifest['cases']:
        if 'tensors' not in case:continue
        (groups[case['component']] if case['split']=='train' else held).append(case)
    chosen=[g[i] for i in range(max(map(len,groups.values()),default=0)) for _,g in sorted(groups.items()) if i<len(g)][:maximum]
    rows=[]
    with GardenStore(manifest.get('garden_directory',dataset/'garden')) as store:
        for case in [*chosen,*held]:
            blob=store.db.execute('SELECT blob FROM nodes WHERE id=?',(case['root'],)).fetchone()[0]
            expr=kernel.decode(base64.b64encode(store.read_blob(blob)).decode());prepared=Encoder().prepare(expr,budget=Budget(max_nodes=400000,max_coefficient_bits=131072))
            if len(prepared.nodes)>512:continue
            path=Path(case.get('artifact_directory',dataset))/'cases'/f'{case["id"]}.safetensors';b=read_tensors(path,case['tensors']['shapes'])
            targets=np.full(len(b['x']),len(prepared.nodes)-1,np.int32);indices={kernel.digest(n):i for i,n in enumerate(prepared.nodes)}
            for i,a in enumerate(case['actions']):
                targets[i]=indices[a['target']]
                variable=a.get('arguments',{}).get('variable','')
                if variable and variable not in indices:raise ValueError('sparse variable correspondence missing')
            rows.append({'id':case['id'],'split':case['split'],'graph':prepared.sparse(),'targets':targets,'variable_nodes':np.array([indices.get(a.get('arguments',{}).get('variable',''),prepared.sparse()['root']) for a in case['actions']]+[prepared.sparse()['root']]*(len(b['x'])-len(case['actions'])),np.int32),'has_variable':np.array([bool(a.get('arguments',{}).get('variable')) for a in case['actions']]+[False]*(len(b['x'])-len(case['actions'])),np.float32),'x':b['x'],'labels':b})
    return rows,manifest['id']


def save(directory,p,state,optimizer):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True);artifacts={}
    for name,values in (('weights',p),('optimizer',optimizer)):
        path=directory/(name+'.pending');write_tensors(path,values);checksum=sha(path);path.replace(directory/(checksum+'.safetensors'))
        artifacts[name]={'file':checksum+'.safetensors','sha256':checksum}
    m={'schema':'relational-training/1','architecture':state['configuration']['backbone'],**artifacts,'training':state,'production_promoted':False}
    m['id']=digest_json(m);atomic(directory/'checkpoint.json',(json.dumps(m,indent=2)+'\n').encode());return m


def train(dataset,directory,*,seed=0,backbone='sparse',epochs=3,maximum=16,seconds=300,max_steps=None):
    if backbone not in ('sparse','cheap64') or not 1<=epochs<=20 or not 0<seconds<=3600:raise ValueError('bounded relational configuration')
    import mlx.core as mx
    mx.set_memory_limit(24<<30)
    rows,dataset_id=frames(dataset,maximum);training=[r for r in rows if r['split']=='train'];validation=[r for r in rows if r['split']=='validation']
    if not training or not validation:raise ValueError('geometry pilot partition shortage')
    configuration={'dataset_id':dataset_id,'seed':seed,'backbone':backbone,'epochs':epochs,'training_ids':[r['id'] for r in training],
                   'validation_ids':[r['id'] for r in validation],'lr':3e-4,'weight_decay':.01,
                   'sources':{name:sha(path) for name,path in [('geometry',Path(R.__file__)),('controller',Path(M.__file__)),('trainer',Path(__file__))]}}
    rng=np.random.default_rng(seed);weights=R.initialize(seed) if backbone=='sparse' else M.initialize(seed,width=64)
    directory=Path(directory)
    if (directory/'checkpoint.json').exists():
        m=load_json(directory/'checkpoint.json');body=dict(m);ident=body.pop('id')
        if digest_json(body)!=ident or m['schema']!='relational-training/1' or m['training']['configuration']!=configuration:raise ValueError('geometry resume identity differs')
        def read(name,expected):
            artifact=m[name];path=directory/artifact['file']
            if artifact['file']!=artifact['sha256']+'.safetensors' or path.is_symlink() or sha(path)!=artifact['sha256']:raise ValueError('geometry artifact checksum/path')
            return read_tensors(path,expected)
        weights=read('weights',{k:v.shape for k,v in weights.items()});optimizer=read('optimizer',{prefix+k:v.shape for prefix in ('m.','v.') for k,v in weights.items()})
        state=m['training'];rng.bit_generator.state=state['rng']
    else:
        optimizer={prefix+k:np.zeros_like(v) for prefix in ('m.','v.') for k,v in weights.items()}
        state={'configuration':configuration,'epoch':0,'position':0,'order':None,'step':0,'history':[]}
    p={k:mx.array(v) for k,v in weights.items()};optimizer={k:mx.array(v) for k,v in optimizer.items()};started=time.monotonic();last=started;jobs=0
    def predict(w,frame,xp):return R.forward(w,frame,xp=xp) if backbone=='sparse' else M.forward(w,xp.array(frame['x']),xp=xp)
    def checkpoint():
        state['rng']=rng.bit_generator.state
        return save(directory,{k:np.asarray(v) for k,v in p.items()},state,{k:np.asarray(v) for k,v in optimizer.items()})
    def evaluate():
        w={k:np.asarray(v) for k,v in p.items()};regrets=[];parity=True
        for frame in validation:
            out=predict(w,frame,np);actual=np.asarray(predict(p,frame,mx));parity&=bool(np.allclose(out,actual,atol=1e-5,rtol=1e-4))
            mask=frame['labels']['mask']>0
            if not mask.any():continue
            choice=np.where(mask,out[:,0],-1e9).argmax();benefit=frame['labels']['benefit']
            regrets.append(float(benefit[mask].max()-benefit[choice]))
        if not parity:raise ValueError('sparse NumPy/MLX parity failed')
        return {'mean_best_known_regret':float(np.mean(regrets)),'numpy_mlx_parity':parity}
    if 'initial_validation' not in state:state['initial_validation']=evaluate()
    while state['epoch']<epochs:
        if state['order'] is None:state['order']=rng.permutation(len(training)).tolist()
        while state['position']<len(state['order']):
            if time.monotonic()-started>seconds-1 or max_steps is not None and jobs>=max_steps:
                checkpoint();return {'status':'checkpointed','step':state['step']}
            frame=training[state['order'][state['position']]];b={k:mx.array(v[None,...]) for k,v in frame['labels'].items()}
            value,grads=mx.value_and_grad(lambda w:M.loss(w,b,xp=mx,predictions=predict(w,frame,mx)[None,...]))(p)
            norm=mx.sqrt(sum(mx.sum(g*g) for g in grads.values()));mx.eval(value,norm)
            if not np.isfinite(float(value)) or not np.isfinite(float(norm)):raise ValueError('non-finite sparse loss/gradient')
            step=state['step']+1;clip=mx.minimum(1.,1./mx.maximum(norm,1e-12))
            for k in p:
                g=grads[k]*clip;m=.9*optimizer['m.'+k]+.1*g;v=.999*optimizer['v.'+k]+.001*g*g
                optimizer['m.'+k]=mx.contiguous(m);optimizer['v.'+k]=mx.contiguous(v)
                p[k]=mx.contiguous(p[k]*(1-3e-4*.01)-3e-4*(m/(1-.9**step))/(mx.sqrt(v/(1-.999**step))+1e-6))
            mx.eval(p,optimizer);state['step']=step;state['position']+=1;jobs+=1
            if time.monotonic()-last>=240:checkpoint();last=time.monotonic()
        state['epoch']+=1;state['position']=0;state['order']=None;state['history'].append({'epoch':state['epoch'],**evaluate()});checkpoint()
    report={'schema':'relational-pilot/1','configuration':configuration,'initial_validation':state['initial_validation'],'history':state['history'],
            'updates':state['step'],'parameters':sum(v.size for v in weights.values()),'peak_memory_bytes':mx.get_peak_memory(),
            'seconds':time.monotonic()-started,'checkpoint_id':checkpoint()['id'],'production_promoted':False,'native_deployment':False}
    atomic(directory/'report.json',(json.dumps(report,indent=2)+'\n').encode());return report
