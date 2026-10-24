"""Functional ns-s engineering reference; the same equations run in NumPy/MLX.

Stage A: depth-ordered bottom-up sum/max/attention pooling and 3 width-64
layers. Stage B: two pre-norm width-128 transformers, four heads, FF width 512.
All arithmetic/weights are float32. No symbol names or positional embeddings.
"""
from dataclasses import asdict,dataclass
import numpy as np
from .features import NODE_DIM,VARIABLE_DIM,ARG_DIM,GOAL_DIM

VERSION='ns-s-engineering/1'
VALUE_BINS=np.linspace(-4,4,17,dtype=np.float32)
QUANTIZATION=1e-3


@dataclass(frozen=True)
class Config:
    stage_a: int=64
    stage_b: int=128
    a_layers: int=3
    b_layers: int=2
    heads: int=4
    feedforward: int=512

    def __post_init__(self):
        if asdict(self)!={'stage_a':64,'stage_b':128,'a_layers':3,'b_layers':2,'heads':4,'feedforward':512}:
            raise ValueError('only versioned ns-s engineering architecture is supported')


def initialize(seed=0):
    rng=np.random.default_rng(seed);p={}
    def linear(name,i,o):
        p[name+'.w']=rng.normal(0,(2/(i+o))**.5,(i,o)).astype(np.float32)
        p[name+'.b']=np.zeros(o,np.float32)
    def norm(name):
        p[name+'.g']=np.ones(128,np.float32);p[name+'.b']=np.zeros(128,np.float32)
    linear('a0',NODE_DIM+3*64,64);linear('a1',64,64);linear('a2',64,64)
    p['child_attention']=rng.normal(0,.125,64).astype(np.float32)
    linear('node_projection',64,128);linear('variable_projection',VARIABLE_DIM,128);linear('goal_projection',GOAL_DIM,128)
    for i in range(2):
        for k in ('q','k','v','o'):linear(f'b{i}.{k}',128,128)
        linear(f'b{i}.ff0',128,512);linear(f'b{i}.ff1',512,128)
        norm(f'b{i}.n0');norm(f'b{i}.n1')
    p['operation_embedding']=rng.normal(0,.125,(10,16)).astype(np.float32)
    linear('action',3*128+64+16+ARG_DIM,64)
    linear('policy',64,1);linear('cost',64,2);linear('value',128,17);linear('stop',128,1)
    return p


def softmax(x,xp,axis=-1):
    e=xp.exp(x-xp.max(x,axis=axis,keepdims=True))
    return e/xp.maximum(xp.sum(e,axis=axis,keepdims=True),1e-20)


def context(p,b,*,xp=np,max_depth=None):
    def linear(x,name):return x@p[name+'.w']+p[name+'.b']
    def gelu(x):return .5*x*(1+xp.tanh(.7978845608028654*(x+.044715*x*x*x)))
    def norm(x,name):
        centered=x-xp.mean(x,axis=-1,keepdims=True)
        return centered/xp.sqrt(xp.mean(centered*centered,axis=-1,keepdims=True)+1e-5)*p[name+'.g']+p[name+'.b']
    B,N,_=b['node'].shape;V=b['variable'].shape[1]
    h=xp.zeros((B,N,64),dtype=xp.float32);adj=b['adj'];edges=adj>0
    levels=int(np.max(b['level'])) if max_depth is None else max_depth
    for level in range(levels+1):
        summed=adj@h
        maxima=xp.max(xp.where(edges[:,:,:,None],h[:,None,:,:],-1e9),axis=2)
        maxima=xp.where(xp.sum(adj,axis=-1,keepdims=True)>0,maxima,0)
        logits=h@p['child_attention']
        alpha=softmax(xp.where(edges,logits[:,None,:],-1e9),xp)*edges
        # Empty child sets must have a nonsingular backward pass as well as a
        # finite forward result. Tiny denominators square to subnormal zero.
        alpha=alpha/xp.maximum(xp.sum(alpha,axis=-1,keepdims=True),1)
        attended=alpha@h
        x=xp.concatenate((b['node'],summed,maxima,attended),axis=-1)
        for i in range(3):x=gelu(linear(x,'a'+str(i)))
        active=(b['level']==level)*b['node_mask']
        h=xp.where(active[:,:,None]>0,x,h)
    local=h
    x=xp.concatenate((linear(h,'node_projection'),linear(b['variable'],'variable_projection'),
                      linear(b['goal'],'goal_projection')[:,None,:]),axis=1)
    mask=xp.concatenate((b['node_mask'],b['variable_mask'],xp.ones((B,1),dtype=xp.float32)),axis=1)
    x=x*mask[:,:,None];T=x.shape[1]
    for i in range(2):
        name=f'b{i}';z=norm(x,name+'.n0')
        def heads(key):return linear(z,name+'.'+key).reshape(B,T,4,32).transpose(0,2,1,3)
        q,k,v=heads('q'),heads('k'),heads('v')
        scores=(q@k.transpose(0,1,3,2))*.1767766952966369
        attention=softmax(xp.where(mask[:,None,None,:]>0,scores,-1e9),xp)
        update=(attention@v).transpose(0,2,1,3).reshape(B,T,128)
        x=x+linear(update,name+'.o')
        x=(x+linear(gelu(linear(norm(x,name+'.n1'),name+'.ff0')),name+'.ff1'))*mask[:,:,None]
    return local,x


def forward(p,b,*,xp=np,max_depth=None,return_nodes=False,encoded=None):
    def linear(x,name):return x@p[name+'.w']+p[name+'.b']
    def gelu(x):return .5*x*(1+xp.tanh(.7978845608028654*(x+.044715*x*x*x)))
    local,x=context(p,b,xp=xp,max_depth=max_depth) if encoded is None else encoded
    B,N,_=local.shape
    indices=xp.arange(B)[:,None]
    target=x[indices,b['target']]
    root=x[xp.arange(B),b['root']]
    variable=x[indices,N+b['action_variable']]*b['has_variable'][:,:,None]
    root_actions=xp.broadcast_to(root[:,None,:],target.shape)
    features=xp.concatenate((target,root_actions,variable,b['subset']@local,
                             p['operation_embedding'][b['operation']],b['arguments']),axis=-1)
    action=gelu(linear(features,'action'))
    result={'policy':xp.where(b['action_mask']>0,linear(action,'policy')[:,:,0],-1e9),
            'cost':linear(action,'cost')*b['action_mask'][:,:,None],
            'value':linear(root,'value'),'stop':linear(root,'stop')[:,0]}
    if return_nodes:result['nodes']=local
    return result


def ranking(logits,actions):
    values=np.asarray(logits,dtype=np.float32)
    if values.shape!=(len(actions),) or not np.isfinite(values).all():raise ValueError('non-finite or incompatible policy scores')
    return sorted(range(len(actions)),key=lambda i:(-round(float(values[i])/QUANTIZATION),actions[i].id))
