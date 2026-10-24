import copy
import json
import sqlite3

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import owned_curriculum as C,owned_staging as S,search_seed_families as F


def partition():
    held={related for role,related in C.RECIPES.values() if role=='validation' and related}
    return {'records':[{'family':f,'split':'validation' if f in held else 'train','component':f} for f in F.FAMILIES]}


def descriptor(recipe='q_product_coefficient',stage=0):
    return next(d for d in C.descriptors(partition(),count=120) if d.get('recipe')==recipe and d['stage']==stage)


def test_variant_preserves_original_and_does_not_leak_context():
    f='linear_elimination';key=F.candidates(f)[0]['key']
    original=F.candidate(f,key)['build']()[0]
    assert F.candidate_variant(f,key,0)['build']()[0]==original
    assert F.candidate_variant(f,key,1)['build']()[0]!=original
    assert F.candidate(f,key)['build']()[0]==original
    for bad in (-1,True,100001):
        with pytest.raises(ValueError):F.candidate_variant(f,key,bad)


def test_capture_stages_and_related_mechanisms_keep_whole_component():
    rows=list(C.descriptors(partition(),count=240))
    related=[r for r in rows if r.get('recipe')=='coordinate_pullback']
    assert len({r['component'] for r in related})==1
    assert related[0]['component']=='legacy/linear_elimination'
    assert len({r['family'] for r in related})==3
    bad=partition();bad['records'].append({'family':'linear_elimination','split':'validation','component':'different'})
    with pytest.raises(ValueError):list(C.descriptors(bad,count=120))


@pytest.mark.parametrize('recipe',list(C.RECIPES))
def test_registered_calculations_regenerate_and_keep_guards(recipe):
    d=descriptor(recipe);row=C.row(d);again=C.regenerate(row['provenance'])
    assert row==again
    assert row['provenance']['external_expression_used'] is False
    assert row['split']==C.RECIPES[recipe][0]
    assert kernel.decode(row['expression_cbor']).kind in {'add','mul','pow','number','symbol'}
    assert all(c['kind']=='nonzero' for c in row['conditions'])


def screened(ident,split='train',component=None,key=None,leaves=150):
    return {'status':'screened','row':{'id':ident,'split':split,'component':component or ident,
        'provenance':{'descriptor':{'family':ident}}},'canonical':key or ident,'renaming':key or ident,
        'digest':ident,'stratum':'under_100' if leaves<100 else '100_299','leaves':leaves}


def test_selection_excludes_entire_leaking_component_and_deduplicates():
    rows=[screened('a',component='A',key='reserved'),screened('b',component='A'),screened('c'),
          screened('d','validation',key='c'),screened('e'),screened('f',key='e')]
    chosen,report=S.select(rows,{'reserved'},train=5,validation=2)
    assert {r['row']['id'] for r in chosen}=={'d','e'}
    assert set(report['excluded_components'])=={'A','c'}
    assert report['shortages']=={'train':4,'validation':1}
    assert S.select(list(reversed(rows)),{'reserved'},train=5,validation=2)[1]['excluded_components']==report['excluded_components']


def test_small_controls_cannot_fill_missing_large_seeds():
    chosen,report=S.select([screened(str(i),leaves=40) for i in range(20)],train=10,validation=10)
    assert not chosen and report['shortages']['train']==10


def test_screen_runs_in_real_disposable_worker_and_retains_provenance():
    result=S._worker({'descriptor':descriptor(),'timeout':25})
    assert result['status']=='screened',result
    assert result['independent_defined_points']==8 and result['row']['conditions']


def test_only_frozen_key_columns_are_required(tmp_path):
    with sqlite3.connect(tmp_path/'corpus.sqlite') as db:
        db.execute('CREATE TABLE tasks(digest TEXT,fingerprint TEXT,split TEXT)')
        db.executemany('INSERT INTO tasks VALUES(?,?,?)',[('a','A','train'),('b','B','test'),('c','C','validation')])
    keys,digests,receipts=S.held_keys([tmp_path])
    assert keys=={'B','C'} and digests=={'b','c'} and receipts[0]['key_rows']==2
