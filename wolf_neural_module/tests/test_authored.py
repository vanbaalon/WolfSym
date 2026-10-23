import copy
from collections import Counter
import json

import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import authored
from wolfsymb_neural.data.authored_seeds import SEEDS


def test_authored_seed_matrix_records_fifty_literals_and_fifty_proposed_constructions():
    assert len(SEEDS)==len({s[0] for s in SEEDS})==50
    assert Counter(s[1] for s in SEEDS)==dict(cancellation=8,denominators=8,components=7,
                                           collection=6,partial_fractions=6,intermediates=6,tradeoffs=5,controls=4)
    assert len(authored.CONTEXTS)==10


@pytest.mark.parametrize('seed',SEEDS,ids=lambda s:s[0])
def test_authored_literal_reference_and_independent_original_domain(seed):
    row=authored.check_case(seed[0],0)
    assert row['checks']['kernel']['accepted']
    assert row['checks']['independent_endpoint']['points']==8
    assert row['training_admitted'] is False and row['split']=='unassigned'
    assert row['provenance']['origin']=='assistant_authored_literal'


@pytest.mark.parametrize('text',('f(x)','x.__class__','x[0]','1.5*x','True','x**y','x**257','x//y','[x,y]'))
def test_authored_data_grammar_rejects_non_rational_or_executable_syntax(text):
    with pytest.raises(ValueError): authored.parse_literal(text)


def test_domain_survives_construction_normalization_and_identity_checks_are_independent():
    row=authored.check_case('k04',0)
    assert kernel.decode(row['expression_cbor'])==kernel.ws.number(0)
    assert len(row['conditions'])==1
    assert kernel.decode(row['conditions'][0]['expression_cbor'])==kernel.parse('y-1')
    assert row['checks']['kernel']['independent']=='identity'
    assert row['checks']['independent_endpoint']['status']=='passed'
    assert row['checks']['independent_endpoint']['points']==8


@pytest.mark.parametrize('variant',range(1,10))
def test_structural_contexts_are_disclosed_checked_augmentations(variant):
    row=authored.check_case('c07',variant)
    assert row['provenance']['origin']=='scripted_context_variant'
    assert row['provenance']['ancestry']=='polynomial_products'
    original_guards=authored.parse_literal(next(s[3] for s in SEEDS if s[0]=='c07'))[1]
    assert set(original_guards)<=set(c['digest'] for c in row['conditions'])
    assert row['checks']['independent_endpoint']['points']==8
    if variant>=2:
        lower,upper=row['provenance']['target_leaf_band']
        assert lower<=row['size']['input_leaves']<=upper
        source=kernel.decode(row['provenance']['source_cbor'])
        for variable in row['provenance']['derivative_variables']:
            source=kernel.differentiate(source,kernel.ws.symbol(variable))
        assert source==kernel.decode(row['expression_cbor'])


def test_resumed_staging_detects_corruption_relabeling_and_changed_configuration(monkeypatch,tmp_path):
    monkeypatch.setattr(authored,'SEEDS',SEEDS[:1])
    assert not authored.build(tmp_path,seconds=1e-9)['complete']
    first=authored.build(tmp_path,seconds=30)
    assert first['complete'] and first['training_admitted']==0
    record=tmp_path/'c01-0.json'; before=record.read_bytes()
    assert authored.build(tmp_path,seconds=30)==first
    assert record.read_bytes()==before
    with pytest.raises(ValueError,match='source/kernel/config'): authored.build(tmp_path,variants=10)
    row=json.loads(before)
    forged=copy.deepcopy(row); forged['training_admitted']=True
    from wolfsymb_neural.serialization import digest_json
    forged.pop('id'); forged['id']=digest_json(forged)
    with pytest.raises(ValueError,match='relabeling'): authored.validate_row(forged,'c01',0)
    row['size']['input_leaves']+=1; record.write_text(json.dumps(row))
    with pytest.raises(ValueError,match='checksum'): authored.build(tmp_path,seconds=30)


def test_reference_failure_quarantines_family_and_blocks_resume(monkeypatch,tmp_path):
    from types import SimpleNamespace
    from wolfsymb_neural.errors import VerificationError
    monkeypatch.setattr(authored,'SEEDS',SEEDS[:1])
    monkeypatch.setattr(authored.subprocess,'run',lambda *a,**kw:SimpleNamespace(
        returncode=0,stdout=json.dumps({'quarantine':True,'error':'injected disagreement'})))
    with pytest.raises(VerificationError,match='quarantined'): authored.build(tmp_path,seconds=30)
    assert (tmp_path/'quarantine.json').exists()
    with pytest.raises(VerificationError,match='blocks'): authored.build(tmp_path,seconds=30)


def test_cli_surfaces_authored_quarantine_without_masking_it(monkeypatch,tmp_path,capsys):
    from wolfsymb_neural.cli import main
    from wolfsymb_neural.errors import VerificationError
    def blocked(*a,**kw): raise VerificationError('quarantine blocks authored resume')
    monkeypatch.setattr(authored,'build',blocked)
    assert main(['authored','build',str(tmp_path)])==2
    assert 'quarantine blocks authored resume' in capsys.readouterr().err


def test_inconclusive_checks_are_pending_instead_of_quarantined(monkeypatch):
    from wolfsymb_neural.contracts import Check
    from wolfsymb_neural.errors import ResourceLimit,VerificationError
    monkeypatch.setattr(authored,'verify',lambda *a,**kw:Check(False,'unknown','none','not_run',0,'inconclusive'))
    with pytest.raises(ResourceLimit,match='inconclusive'): authored.check_case('c01',0)
    monkeypatch.setattr(authored,'verify',lambda *a,**kw:Check(False,'true','exact','failed',0,'disagrees'))
    with pytest.raises(VerificationError,match='rejected'): authored.check_case('c01',0)
