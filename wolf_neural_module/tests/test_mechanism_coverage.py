from copy import deepcopy
import pytest
from wolfsymb_neural.learning import mechanism_coverage as M


def descriptor(key='elim:deg=7,nested=False',family='linear_elimination',kind='legacy'):
    return {'schema':'owned/1','kind':kind,'family':family,'component':'ancestry','key':key,'index':0,'variant':0}


def test_instance_parameters_do_not_hide_structural_or_recipe_shift():
    a=descriptor();b=descriptor('elim:deg=11,nested=False');b.update(index=9,variant=3)
    assert M.mechanism(a)==M.mechanism(b)
    assert M.mechanism(a)!=M.mechanism(descriptor('elim:deg=5,nested=True'))
    assert M.mechanism(a)!=M.mechanism(descriptor('',family='coordinate_pullback/1',kind='fresh'))


def test_metadata_audit_distinguishes_same_ancestry_and_unseen_mechanism_without_reading_blobs():
    case={'id':'a','component':'ancestry','split':'train','expression_cbor':'not-decodable','tensors':{'missing':'never-read'},
        'provenance':{'descriptor':descriptor(),'source_root_id':'root','external_expression_used':False}}
    evaluation=[{'id':str(i),'component':'ancestry','descriptor':d,'expression_cbor':'never-read'} for i,d in enumerate(
        (descriptor('elim:deg=11,nested=False'),descriptor('elim:deg=5,nested=True'),descriptor('',family='coordinate_pullback/1',kind='fresh')))]
    r=M.audit([case,{**case,'id':'b'}],evaluation)
    assert r['seen_component_cases']==3 and r['seen_mechanism_cases']==1
    assert r['fitting_mechanisms'][0]['original_roots']==1
    assert [c['matching_fitting_roots'] for c in r['cases']]==[1,0,0]
    other=deepcopy(case);other.update(component='other',id='other')
    other['provenance'].update(source_root_id='other-root',descriptor={**descriptor(),'component':'other'})
    assert M.audit([case,other],evaluation)['cases'][0]['matching_fitting_roots']==1
    assert not r['expression_blobs_opened'] and not r['partition_changed']
    bad=deepcopy(case);bad['provenance']['evaluation_only']=True
    with pytest.raises(ValueError,match='fitting'):M.audit([bad],evaluation)
    bad=deepcopy(case);bad['inner_split']='transfer'
    with pytest.raises(ValueError,match='reserved'):M.audit([bad],evaluation)


def test_missing_or_conflicting_descriptor_is_not_coverage():
    with pytest.raises(ValueError,match='unresolved'):M.mechanism({'family':'linear_elimination'})
    case={'id':'a','component':'other','split':'train','provenance':{'descriptor':descriptor(),'external_expression_used':False}}
    with pytest.raises(ValueError,match='component'):M.audit([case],[])
