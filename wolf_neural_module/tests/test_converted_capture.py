import copy
import hashlib
import json

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import converted_capture as C


SOURCE={'paper':'2410.12345','notebook_sha256':'a'*64,'ws_sha256':'b'*64,
        'converter_revision':'fixture/1','kernel_revision':{'version':'fixture'},'source_file':'fixture.ws'}


def read(text):
    b=C.Boundary(minimum_leaves=1);r=C.StaticReader(b,copy.deepcopy(SOURCE));r.read(text);return b,r


def test_capture_is_before_preprocessing_and_has_written_guards():
    b,r=read('a = x / (x + y) + y / (x + y)\nfactor(a)')
    assert len(b.records)==1
    row=b.records[0]
    assert row['training_admitted'] is False and row['unseen_holdout'] is False
    assert row['conditions'] and row['leaves']>1
    assert row['checks']['independent_defined_points']==8
    assert row['provenance']['locator']['line']==2
    assert r.barrier


@pytest.mark.parametrize('prefix',['a = unknown(x)\n','a := x + y\n','import os\n','a = [x,y]\n'])
def test_unknown_statement_is_a_permanent_dependency_barrier(prefix):
    b,r=read(prefix+'factor(a + x/y)\nfactor(x+y)')
    assert not b.records and r.barrier


def test_forward_or_failed_assignment_cannot_become_a_symbol():
    b,r=read('factor(a + x)\na = unknown(y)')
    assert not b.records and 'unresolved dependency' in r.diagnostics[0]['reason']


def test_loss_markers_and_transcendentals_never_pass_scalar_capture():
    assert not read('factor(x+y)\n# not converted: a lost definition')[0].records
    assert not read('factor(sin(x) + y)')[0].records
    assert not read('factor(x^(-y))')[0].records


def test_operation_result_is_not_faked_for_later_assignments():
    b,r=read('a = factor(x*x + x*y)\nfactor(a+y)')
    assert len(b.records)==1 and 'a' not in r.env


def test_written_guard_identity_and_ambiguous_operators_are_rejected():
    b,r=read('factor(x/y + y)');row=b.records[0];bad=copy.deepcopy(row['conditions']);bad[0]['digest']='0'*64
    with pytest.raises(C.Ineligible,match='guard metadata'):
        C.Boundary(minimum_leaves=1).record(kernel.decode(row['expression_cbor']),conditions=bad,provenance=row['provenance'])
    assert not read('factor(x**2+y)')[0].records
    assert read('factor(x^2+y)')[0].records


def test_converter_handoff_requires_explicit_clean_evidence():
    b,r=read('factor(x+y)');row=b.records[0];p=row['provenance']
    for key,value in [('conversion_status','lossy'),('dependency_status','failed'),
                      ('execution_status','notebook_wide'),('guards_status','recovered_after_normalization')]:
        bad={**p,key:value}
        with pytest.raises(C.Ineligible):C.Boundary(minimum_leaves=1).record(kernel.decode(row['expression_cbor']),conditions=[],provenance=bad)


def test_converter_handoff_retains_original_names_and_goal():
    from wolfsymb_neural.contracts import Goal
    b,r=read('factor(x+y)');row=b.records[0];provenance={**row['provenance'],'symbol_map':{'rho[1]':'x','rho[2]':'y'}}
    result=C.Boundary(minimum_leaves=1).record(kernel.decode(row['expression_cbor']),conditions=[],provenance=provenance,
        goal=Goal(required_form='common_denominator_factored'))
    assert result['symbol_map']=={'rho[1]':'x','rho[2]':'y'}
    assert result['goal']['required_form']=='common_denominator_factored'
    provenance['symbol_map']={'rho[1]':'x'}
    assert result['provenance']['symbol_map']=={'rho[1]':'x','rho[2]':'y'}
    with pytest.raises(C.Ineligible,match='symbol map'):
        C.Boundary(minimum_leaves=1).record(kernel.decode(row['expression_cbor']),conditions=[],provenance=provenance)
    with pytest.raises(C.Ineligible,match='validated Goal'):
        C.Boundary(minimum_leaves=1).record(kernel.decode(row['expression_cbor']),conditions=[],provenance=row['provenance'],goal={})


def test_inventory_snapshots_hashes_and_reports_shortages_without_execution(tmp_path):
    ws=tmp_path/'ws';ws.mkdir();archive=tmp_path/'archive';paper=archive/'2410.12345';paper.mkdir(parents=True)
    (paper/'fixture.nb').write_text('untrusted notebook data')
    path=ws/'2410.12345__fixture.ws';path.write_text('factor(x/(x+y)+y/(x+y))\n')
    out=tmp_path/'out'
    report=C.inventory(ws,out,archive=archive,converter_revision='fixture/1',minimum_leaves=1)
    assert report['selected']==1 and report['shortage']==99 and report['scripts_executed'] is False
    assert (out/'ws'/path.name).read_bytes()==path.read_bytes()
    row=json.loads((out/'records.json').read_text())[0]
    assert row['provenance']['ws_sha256']==hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(FileExistsError):C.inventory(ws,out,archive=archive,converter_revision='fixture/1')
