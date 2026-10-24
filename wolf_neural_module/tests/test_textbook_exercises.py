"""Book arithmetic, provenance, external-content boundaries and offline resume."""
import copy
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import pytest

from wolfsymb_neural import kernel
from wolfsymb_neural.data import textbook_exercises as T
from wolfsymb_neural.data.textbook_math import parse


@pytest.mark.parametrize('tex,expected',[
    (r'\frac{x^2-1}{x-1}','(x^2-1)/(x-1)'),
    (r'\frac{\frac{1}{2}}{\frac{1}{3}+\frac{1}{4}}','6/7'),
    (r'-x^2+2xy','-(x^2)+2*x*y'),
    (r'x^{-2}','1/x^2'),
    (r'\left(x+1\right)\cdot(x-1)','(x+1)*(x-1)'),
    (r'\frac{1/4}{x-3}','1/(4*(x-3))')])
def test_supported_arithmetic_preserves_semantics(tex,expected):
    value,_,_=parse(tex)
    assert kernel.equivalent(value,kernel.parse(expected))['value'] is True


@pytest.mark.parametrize('tex',[r'\sqrt{x}',r'\input{secret}',r'\href{x}{y}',r'\sin(x)',
                                  'x=1','f(x)','2f(x)','cos(x)','1/2x','x^y','x^12','x^-2','x^{257}',
                                  'x_1',r'2\frac{1}{3}',r'\frac{x}{}','x++y'])
def test_unsupported_or_ambiguous_notation_is_rejected(tex):
    with pytest.raises((ValueError,TypeError)):parse(tex)


def test_denominators_survive_cancellation():
    value,dom,_=parse(r'\frac{x-1}{x-1}')
    assert value==kernel.parse('1') and list(dom.guards.values())==[kernel.parse('x-1')]


def test_answers_and_executable_references_are_not_inputs():
    raw=b'''<section><example xml:id="ex"><statement><p>Simplify <m>\\frac{x^2-1}{x-1}</m>.</p></statement>
    <solution><p><m>999</m></p><example><statement><p>Simplify <m>777</m>.</p></statement></example></solution></example>
    <exercise><webwork source="code.pg"/></exercise>
    <exercise><webwork><setup>die()</setup><statement><p>Simplify <m>123</m>.</p></statement></webwork></exercise></section>'''
    rows,skip=T.candidates(raw)
    assert len(rows)==1 and rows[0]['xml_id']=='ex' and '999' not in rows[0]['statement_xml']
    assert {r['reason'] for r in skip}=={'external_webwork_not_executed','dynamic_problem_not_executed'}


def test_xml_entities_and_unresolved_includes_are_rejected():
    with pytest.raises(ValueError):T.candidates(b'<!DOCTYPE x [<!ENTITY e SYSTEM "file:///secret">]><section/>')
    rows,skip=T.candidates(b'<section xmlns:xi="http://www.w3.org/2001/XInclude"><exercise><statement><p>Simplify <m>x</m></p><xi:include href="secret"/></statement></exercise></section>')
    assert not rows and skip[0]['reason']=='included_content_not_resolved'


def test_integrands_are_explicit_derived_subtasks_and_given_identity_is_checked():
    st=ET.fromstring(r'<statement><p>Evaluate <m>\int \frac{1}{x^2-1} \, dx</m>, given <m>\frac{1}{x^2-1}=\frac{1/2}{x-1}-\frac{1/2}{x+1}</m>.</p></statement>')
    item=T.statement_inputs(st)[0]
    assert item['role']=='derived_rational_integrand' and item['source_task']=='integrate' and item['integration_variable']=='x'
    item.update(locator='/exercise[1]',xml_id='one',label=None,unit_kind='task',part=0,statement_xml=ET.tostring(st,encoding='unicode'))
    receipt={'book':'active_calculus','path':'source/one.xml','revision':'1','sha256':'1'}
    record=T.make_record(item,'active_calculus',receipt)
    assert record['checks']['given_identity']['accepted']
    assert record['checks']['given_identity_independent']['points']==8
    assert record['provenance']['modified'] and not record['training_admitted']
    item['reference']='999'
    with pytest.raises(T.VerificationError):T.make_record(item,'active_calculus',receipt)


def fixture_source(monkeypatch,raw):
    blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    info={**T.SOURCES['orcca'],'files':{'chapter.ptx':blob}}
    monkeypatch.setattr(T,'SOURCES',{'orcca':info})
    return raw


def test_collection_roundtrip_offline_resume_and_practice(tmp_path,monkeypatch):
    raw=fixture_source(monkeypatch,b'<section><exercise xml:id="e"><statement><p>Simplify <m>\\frac{x^2-1}{x-1}</m>.</p></statement></exercise></section>')
    requests=[]
    def fetch(url):requests.append(url);return raw
    first=T.collect(tmp_path,books=['orcca'],fetch=fetch);snapshot=(tmp_path/'export/practice.jsonl.gz').read_bytes()
    assert T.collect(tmp_path,books=['orcca'],fetch=lambda u:pytest.fail('redownload'))==first
    assert (tmp_path/'export/practice.jsonl.gz').read_bytes()==snapshot and len(requests)==1
    rows,m=T.load(tmp_path)
    assert len(rows)==1 and rows[0]['provenance']['xml_id']=='e'
    assert not m['training_admitted'] and not m['evaluation_admitted']
    results=T.practice(tmp_path,limit=1,seconds_per_case=.2)
    assert results['results'][0]['checks']['accepted'] and results['results'][0]['guarded_endpoint']['points']==8
    with monkeypatch.context() as context:
        context.setattr(T,'simplify',lambda *a,**k:pytest.fail('completed case rerun'))
        assert T.practice(tmp_path,limit=1,seconds_per_case=.2)['results']==results['results']
    with pytest.raises(ValueError,match='resume identity'):T.practice(tmp_path,limit=1,seconds_per_case=.3)
    (tmp_path/'raw/orcca/chapter.ptx').write_bytes(b'changed')
    with pytest.raises(ValueError,match='checksum'):T.load(tmp_path)


def test_empty_static_collection_remains_verifiable(tmp_path,monkeypatch):
    raw=fixture_source(monkeypatch,b'<section><exercise><webwork source="external.pg"/></exercise></section>')
    assert T.collect(tmp_path,books=['orcca'],fetch=lambda u:raw)['records']==0
    assert T.load(tmp_path)[0]==[]


def test_blob_mismatch_and_unknown_path_are_blocked(tmp_path,monkeypatch):
    fixture_source(monkeypatch,b'<section/>')
    with pytest.raises(ValueError,match='Git blob'):T.source_bytes('orcca','chapter.ptx',tmp_path,lambda u:b'different')
    with pytest.raises(ValueError,match='allowlist'):T.source_bytes('orcca','../outside',tmp_path,lambda u:pytest.fail('fetch'))
    assert not (tmp_path/'raw/orcca/chapter.ptx').exists()


def test_rehashed_record_cannot_lose_domain_conditions(tmp_path,monkeypatch):
    raw=fixture_source(monkeypatch,b'<section><exercise><statement><p>Simplify <m>\\frac{x}{x}</m>.</p></statement></exercise></section>')
    T.collect(tmp_path,books=['orcca'],fetch=lambda u:raw)
    rows,m=T.load(tmp_path);row=rows[0];row['conditions']=[];row.pop('id');row['id']=T.digest_json(row)
    raw=(json.dumps(row)+'\n').encode();path=tmp_path/'export/practice.jsonl.gz';path.write_bytes(gzip.compress(raw,mtime=0))
    m['export'].update(sha256=T.sha(path.read_bytes()),jsonl_sha256=T.sha(raw));m.pop('id');m['id']=T.digest_json(m)
    (tmp_path/'manifest.json').write_text(json.dumps(m))
    with pytest.raises(ValueError,match='guard lost'):T.load(tmp_path)
