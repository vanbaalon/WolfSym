"""Sparse, typed DAG and variable-pair ablation; no N*N*hidden tensors.

The deployment control is the cheap arithmetic MLP. This experimental encoder
retains incidence and composes pair relations; it is not a complete invariant.
"""
import numpy as np
from . import controller


def initialize(seed=0):
    p=controller.initialize(seed);rng=np.random.default_rng(seed)
    def weight(key,i,o):p[key]=rng.normal(0,.03,(i,o)).astype(np.float32)
    weight('graph.input',96,16);weight('graph.up',16,16);weight('graph.down',16,16)
    weight('graph.base',16,16);weight('graph.exponent',16,16)
    weight('graph.pair',4,16);weight('graph.relation',16,16);weight('graph.action',32,412)
    return p


def update(values,indices,items,xp,*,add=False):
    if xp is np:
        values=values.copy()
        if add:np.add.at(values,indices,items)
        else:values[indices]=items
        return values
    indices=xp.array(indices)
    return values.at[indices].add(items) if add else values.at[indices].add(items-values[indices])


def context(p,g,*,xp=np):
    node=xp.array(g['node']);edges=np.asarray(g['edges']);levels=np.asarray(g['level'])
    h=xp.tanh(node@p['graph.input']);n=h.shape[0]
    # Each pass visits actual edges and active nodes only. Node roles distinguish
    # the base/exponent of a power; add/mul remain permutation invariant.
    for level in range(1,int(levels.max())+1):
        active=np.flatnonzero(levels==level);selected=edges[levels[edges[:,0]]==level]
        if not len(active):continue
        messages=xp.zeros((n,16),dtype=xp.float32)
        if len(selected):
            parent,child=selected[:,0],selected[:,1]
            messages=update(messages,parent,h[xp.array(child)]@p['graph.up'],xp,add=True)
            for parent_id in active:
                if g['node'][parent_id,4]:
                    kids=edges[edges[:,0]==parent_id,1]
                    if len(kids)==2:
                        role=h[kids[0]]@p['graph.base']+h[kids[1]]@p['graph.exponent']
                        messages=update(messages,np.array([parent_id]),role[None,:],xp,add=True)
        h=update(h,active,xp.tanh(h[xp.array(active)]+messages[xp.array(active)]),xp)
    # Reverse messages contain parent context without erasing the local form.
    for level in range(int(levels.max()),0,-1):
        selected=edges[levels[edges[:,0]]==level]
        if not len(selected):continue
        parent,child=selected[:,0],selected[:,1];messages=xp.zeros((n,16),dtype=xp.float32)
        messages=update(messages,child,h[xp.array(parent)]@p['graph.down'],xp,add=True)
        touched=np.unique(child);h=update(h,touched,xp.tanh(h[xp.array(touched)]+messages[xp.array(touched)]),xp)
    pair=xp.array(g['pair']);v=pair.shape[0]
    if v:
        # Composition through a third variable distinguishes triangle structure.
        squared=pair@pair
        pair_input=xp.stack((pair,squared,pair*squared,xp.eye(v,dtype=xp.float32)),axis=-1)
        relation=xp.sum(xp.tanh(pair_input@p['graph.pair']),axis=1)/max(1,v)
        incidence=xp.array(g['incidence']);local=incidence@relation/xp.maximum(xp.sum(incidence,axis=-1,keepdims=True),1)
        h=xp.tanh(h+local@p['graph.relation'])
    return h


def forward(p,frame,*,xp=np):
    h=context(p,frame['graph'],xp=xp);targets=np.asarray(frame['targets'],np.int32)
    root=xp.broadcast_to(h[frame['graph']['root']][None,:],(len(targets),16))
    target=h[xp.array(targets)]
    if 'variable_nodes' in frame:target=target+h[xp.array(frame['variable_nodes'])]*xp.array(frame['has_variable'])[:,None]
    extras=xp.concatenate((root,target),axis=-1)@p['graph.action']
    return controller.forward(p,xp.array(frame['x'])+extras,xp=xp)
