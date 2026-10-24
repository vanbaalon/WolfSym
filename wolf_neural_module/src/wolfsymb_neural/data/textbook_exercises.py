"""Acquire static open-book practice inputs; external content stays out of training.

Run ``python -m wolfsymb_neural.data.textbook_exercises --help``. Sources are
revision/blob-pinned. No TeX, WeBWorK, included XML or notebook code is executed.
"""
import argparse
from collections import Counter
from dataclasses import asdict
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET

from .. import kernel,simplify,Budget,Goal
from ..check import replay,verify
from ..errors import ResourceLimit,VerificationError
from ..measures import leaf_count
from ..serialization import digest_json
from .authored_extra import independent_check
from .textbook_math import parse
from .textbook_sources import SOURCES,VERSION as SOURCES_VERSION

VERSION='textbook-practice/1'
LIMITS=Budget(catalogue='v2',max_nodes=10000,max_terms=20000,max_coefficient_bits=16384)
MAX_FILE=8<<20
MAX_JOB=64<<20
XML_ID='{http://www.w3.org/XML/1998/namespace}id'


def atomic(path,raw):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_name(path.name+'.part');temp.write_bytes(raw);temp.replace(path)


def sha(raw):return hashlib.sha256(raw).hexdigest()


def source_hashes():
    """Pin ingestion helpers as well as the entry point for reproducible resume."""
    base=Path(__file__).parent
    paths=[base/name for name in ('textbook_exercises.py','textbook_math.py','textbook_sources.py',
                                  'authored_extra.py','authored_extra_families.py')]
    paths += [base.parent/name for name in ('kernel.py','check.py','contracts.py','measures.py','serialization.py')]
    return {str(p.relative_to(base.parent)):sha(p.read_bytes()) for p in paths}


def source_bytes(book,path,output,fetch=None):
    """One fixed raw-GitHub artifact, checked against its pinned Git blob."""
    info=SOURCES[book];target=Path(output)/'raw'/book/path
    if path not in info['files'] or Path(path).is_absolute() or '..' in Path(path).parts:
        raise ValueError('source path outside allowlist')
    url=f'https://raw.githubusercontent.com/{info["repository"]}/{info["revision"]}/{path}'
    if target.exists():
        if target.is_symlink() or target.stat().st_size>MAX_FILE:raise ValueError('invalid cached artifact path/size')
        raw=target.read_bytes()
    else:
        if fetch is None:
            request=urllib.request.Request(url,headers={'User-Agent':'WolfSymb-textbook-practice/1'})
            with urllib.request.urlopen(request,timeout=30) as stream:
                if not stream.geturl().startswith('https://raw.githubusercontent.com/'):raise ValueError('unexpected source redirect')
                raw=stream.read(MAX_FILE+1)
        else:raw=fetch(url)
    if len(raw)>MAX_FILE:raise ValueError('source file exceeds byte limit')
    blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    if blob!=info['files'][path]:raise ValueError('source artifact differs from pinned Git blob')
    if not target.exists():atomic(target,raw)
    return raw,{'book':book,'path':path,'url':url,'revision':info['revision'],
                'git_blob':blob,'sha256':sha(raw),'bytes':len(raw)}


def _plain(element):
    pieces=[]
    def visit(node):
        if node.tag in {'m','md','me','men'}:return
        if node.text:pieces.append(node.text)
        for child in node:
            visit(child)
            if child.tail:pieces.append(child.tail)
    visit(element);return ' '.join(' '.join(pieces).split())


def _math(statement):
    result=[]
    for node in statement.iter():
        if node.tag not in {'m','md','me','men'}:continue
        if len(node):
            if len(node)==1 and node[0].tag=='mrow' and not len(node[0]):value=node[0].text or ''
            else:raise ValueError('dynamic or multirow math')
        else:value=node.text or ''
        if value.strip():result.append(value.strip())
    return result


def _integrand(tex):
    value=tex.replace(r'\displaystyle','').strip()
    match=re.fullmatch(r'\\int\s+(.+?)\s*(?:\\,|\\;)?\s*d\s*([a-z])',value,re.S)
    if not match or r'\int' in match[1]:raise ValueError('unsupported integral notation')
    return match[1].strip(),match[2]


def statement_inputs(statement,context=''):
    """Extract complete arithmetic questions, definitions or rational integrands."""
    prompt=(_plain(statement)+' '+context).strip();items=_math(statement)
    if not items:raise ValueError('no static arithmetic')
    if any(r'\int' in item for item in items):
        integrals=[item for item in items if r'\int' in item]
        if len(integrals)!=1:raise ValueError('ambiguous integral question')
        value,variable=_integrand(integrals[0]);reference=None
        for item in items:
            if item.count('=')==1 and r'\int' not in item:
                lhs,rhs=item.replace(r'\displaystyle','').split('=')
                # Only a literal copy of the integrand binds this given identity.
                if re.sub(r'\s+','',lhs)==re.sub(r'\s+','',value):reference=rhs.strip()
        return [{'latex':value,'reference':reference,'role':'derived_rational_integrand',
                 'source_task':'integrate','integration_variable':variable,'prompt':prompt}]
    if not re.search(r'\b(simplif\w*|factor\w*|multiply|divide|add|subtract|combine|perform)\b',prompt,re.I):
        raise ValueError('task outside arithmetic practice scope')
    if re.search(r'\b(solve|differentiat\w*|prove|verify)\b',prompt,re.I):raise ValueError('task outside arithmetic practice scope')
    definitions=[]
    for item in items:
        match=re.fullmatch(r'([A-Za-z])\(([a-z])\)\s*=\s*(.+)',item,re.S)
        if match:definitions.append((match,item))
    if definitions:
        if len(definitions)!=1:raise ValueError('ambiguous function definitions')
        match,original=definitions[0];name=match[1]
        if any(item!=original and item not in {name,name+'('+match[2]+')'} for item in items):
            raise ValueError('coupled question math')
        return [{'latex':match[3],'reference':None,'role':'rational_function_formula',
                 'source_task':'simplify','defined_function':name,'prompt':prompt}]
    if len(items)!=1:raise ValueError('coupled or multipart math')
    return [{'latex':items[0],'reference':None,'role':'arithmetic_question',
             'source_task':'factor' if re.search(r'\bfactor\w*\b',prompt,re.I) else 'simplify','prompt':prompt}]


def candidates(raw):
    if len(raw)>MAX_FILE or re.search(br'<!\s*(DOCTYPE|ENTITY)',raw,re.I):raise ValueError('unsafe XML declaration/size')
    root=ET.fromstring(raw);parents={child:node for node in root.iter() for child in node}
    skipped=[];result=[]
    def ancestors(node):
        while node in parents:node=parents[node];yield node
    def locator(node):
        parts=[]
        while True:
            tag=node.tag.split('}')[-1];parent=parents.get(node)
            index=1 if parent is None else [c for c in parent if c.tag==node.tag].index(node)+1
            parts.append(f'{tag}[{index}]')
            if parent is None:break
            node=parent
        return '/'+('/'.join(reversed(parts)))
    for node in root.iter():
        if node.tag not in {'example','exercise','task'}:continue
        if any(a.tag in {'solution','answer','hint','feedback'} for a in ancestors(node)):continue
        where={'locator':locator(node),'xml_id':node.get(XML_ID),'label':node.get('label'),'unit_kind':node.tag}
        if any(e.tag.split('}')[-1]=='include' for e in node.iter()):
            skipped.append({**where,'reason':'included_content_not_resolved'});continue
        if any(e.tag=='webwork' and e.get('source') for e in node.iter()):
            skipped.append({**where,'reason':'external_webwork_not_executed'});continue
        if any(e.tag in {'setup','pg-code','var'} for e in node.iter()):
            skipped.append({**where,'reason':'dynamic_problem_not_executed'});continue
        statements=[e for e in node if e.tag=='statement']
        if not statements:
            statements=[s for w in node if w.tag=='webwork' for s in w if s.tag=='statement']
        if not statements:
            skipped.append({**where,'reason':'no_self_contained_statement'});continue
        context=' '.join(_plain(e) for a in ancestors(node) if a.tag in {'activity','exercisegroup'} for e in a if e.tag in {'introduction','title'})
        for st in statements:
            leaves=[e for e in st.iter('li') if not list(e.iter('li'))[1:]]
            parts=leaves or [st]
            for part,scope in enumerate(parts):
                try:
                    for item in statement_inputs(scope,_plain(st)+' '+context if leaves else context):
                        result.append({**where,**item,'part':part,'statement_xml':ET.tostring(st,encoding='unicode')})
                except ValueError as error:skipped.append({**where,'part':part,'reason':str(error)})
    return result,skipped


def make_record(item,book,receipt):
    value,domain,written=parse(item['latex']);kernel.validate(value,LIMITS)
    guards=dict(domain.guards);reference=None;checks={'cbor_roundtrip':kernel.decode(kernel.encode(value))==value}
    if not checks['cbor_roundtrip']:raise ValueError('CBOR roundtrip failed')
    if item.get('reference'):
        reference,other,_=parse(item['reference']);guards.update(other.guards)
        check=verify(value,reference,budget=LIMITS)
        if not check.accepted:
            if check.kernel_verdict=='false' or check.independent=='failed':raise VerificationError('book given identity disagrees')
            raise ResourceLimit('book given identity inconclusive')
        checks['given_identity']=asdict(check)
        checks['given_identity_independent']=independent_check(value,reference,list(guards.values()),lambda:None)
    conditions=[{'kind':'nonzero','digest':key,'expression_cbor':kernel.encode(g),'expression':kernel.text(g)} for key,g in sorted(guards.items())]
    info=SOURCES[book];nodes=kernel.validate(value,LIMITS);leaves=leaf_count(value,LIMITS)
    provenance={**receipt,**{k:info[k] for k in ('title','author','license','homepage','attribution','edition')},
                **{k:item[k] for k in ('locator','xml_id','label','unit_kind','part')},
                'role':item['role'],'source_task':item['source_task'],'modified':item['role']=='derived_rational_integrand',
                'modification':'rational integrand extracted; integral/answers not imported' if item['role']=='derived_rational_integrand' else 'restricted arithmetic syntax conversion'}
    row={'schema':VERSION,'purpose':'external_textbook_practice','split':'evaluation_only',
         'training_admitted':False,'evaluation_admitted':False,'provenance':provenance,
         'source_math':item['latex'],'source_statement_xml':item['statement_xml'],'written_arithmetic':written,
         'expression_cbor':kernel.encode(value),'digest':kernel.digest(value),'conditions':conditions,
         'family':book+':'+receipt['path'],'ancestry':{'book':book,'file':receipt['path'],'locator':item['locator']},
         'practice_goal':{'measure':'leaf_count','required_form':'common_denominator_factored' if item['source_task']=='factor' else None},
         'size':{'leaf_count':leaves,'unique_nodes':len(nodes),'symbols':len(kernel.symbols(value)),
                 'stratum':'small_control' if leaves<100 else '100-299' if leaves<300 else '300-999' if leaves<1000 else '1000+'},
         'checks':checks,'overlap_status':'not_cross_registry_audited','book_answer_imported':False}
    if reference is not None:row['given_reference_cbor']=kernel.encode(reference)
    if item.get('integration_variable'):row['integration_variable']=item['integration_variable']
    row['state_id']=digest_json([row['digest'],[c['digest'] for c in conditions]])
    row['id']=digest_json(row)
    return row


def collect(output,*,books=None,seconds=3500,fetch=None):
    if not 0<seconds<=3600:raise ValueError('job must be bounded by one hour')
    books=sorted(books or SOURCES)
    if any(b not in SOURCES for b in books):raise ValueError('unknown book')
    output=Path(output);started=time.monotonic();kernel.ws.set_threads(1)
    identity={'schema':VERSION,'source_registry_version':SOURCES_VERSION,'books':{b:SOURCES[b] for b in books},'kernel':kernel.provenance(),
              'python':sys.version,'sources':source_hashes()}
    path=output/'identity.json'
    if path.exists() and json.loads(path.read_text())!=identity:raise ValueError('collection resume identity differs; use fresh output')
    atomic(path,(json.dumps(identity,indent=2)+'\n').encode())
    if (output/'quarantine.json').exists():raise VerificationError('quarantine blocks textbook collection')
    rows=[];skipped=[];receipts=[];seen={};aliases=[];total=0
    for book in books:
        for path_ in SOURCES[book]['files']:
            if time.monotonic()-started>=seconds:return {'status':'checkpointed','files':len(receipts)}
            raw,receipt=source_bytes(book,path_,output,fetch);total+=len(raw)
            if total>MAX_JOB:raise ValueError('collection byte limit')
            receipts.append(receipt)
            if not path_.endswith(('.xml','.ptx')) or 'frontmatter' in path_ or 'colophon' in path_:continue
            items,rejections=candidates(raw);skipped.extend({**s,'book':book,'path':path_} for s in rejections)
            for item in items:
                try:
                    with kernel.ws.time_limit(3):row=make_record(item,book,receipt)
                except VerificationError as error:
                    atomic(output/'quarantine.json',json.dumps({'book':book,'path':path_,'locator':item['locator'],'error':str(error)}).encode());raise
                except (ValueError,ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
                    skipped.append({'book':book,'path':path_,'locator':item['locator'],'reason':str(error) or type(error).__name__});continue
                if row['state_id'] in seen:aliases.append({'id':row['id'],'same_state_as':seen[row['state_id']],'provenance':row['provenance']});continue
                seen[row['state_id']]=row['id'];rows.append(row)
            atomic(output/'checkpoint.json',json.dumps({'files':len(receipts),'records':len(rows),'last':receipt}).encode())
    rows.sort(key=lambda r:r['id']);raw=('\n'.join(json.dumps(r,sort_keys=True,separators=(',',':')) for r in rows)+('\n' if rows else '')).encode()
    export=output/'export/practice.jsonl.gz';atomic(export,gzip.compress(raw,mtime=0))
    manifest={'schema':VERSION+'/manifest','identity':identity,'sources':receipts,'records':len(rows),
              'export':{'path':'export/practice.jsonl.gz','sha256':sha(export.read_bytes()),'jsonl_sha256':sha(raw)},
              'by_book':dict(Counter(r['provenance']['book'] for r in rows)),
              'by_role':dict(Counter(r['provenance']['role'] for r in rows)),
              'by_unit_kind':dict(Counter(r['provenance']['unit_kind'] for r in rows)),
              'by_size':dict(Counter(r['size']['stratum'] for r in rows)),
              'skipped':skipped,'aliases':aliases,'bytes_downloaded_or_verified':total,
              'training_admitted':False,'evaluation_admitted':False,'book_answers_imported':False,
              'limitations':['static subset only; external/dynamic WeBWorK not executed','worked examples, exercises and derived integrands retain distinct roles',
                             'small controls do not fill large research strata','cross-registry ancestry/equivalence admission pending',
                             'Active Calculus source notice does not specify the CC-BY-SA version; retained for review']}
    manifest['id']=digest_json(manifest);atomic(output/'manifest.json',(json.dumps(manifest,indent=2)+'\n').encode())
    return {'status':'complete','manifest_id':manifest['id'],'records':len(rows),'by_book':manifest['by_book']}


def load(output):
    output=Path(output);m=json.loads((output/'manifest.json').read_text());body=dict(m);ident=body.pop('id')
    if digest_json(body)!=ident or m['schema']!=VERSION+'/manifest' or m['training_admitted'] or m['evaluation_admitted']:
        raise ValueError('textbook manifest identity/boundary mismatch')
    if m['export']['path']!='export/practice.jsonl.gz':raise ValueError('invalid export path')
    path=output/m['export']['path']
    if path.is_symlink() or path.stat().st_size>MAX_JOB or sha(path.read_bytes())!=m['export']['sha256']:raise ValueError('textbook export checksum/size mismatch')
    with gzip.open(path,'rb') as stream:raw=stream.read(MAX_JOB+1)
    if len(raw)>MAX_JOB or sha(raw)!=m['export']['jsonl_sha256']:raise ValueError('textbook decompressed checksum/size mismatch')
    rows=[json.loads(line) for line in raw.splitlines()]
    if len(rows)!=m['records']:raise ValueError('textbook record count mismatch')
    source_items={}
    raw_root=(output/'raw').resolve()
    for receipt in m['sources']:
        if Path(receipt['path']).is_absolute() or '..' in Path(receipt['path']).parts or not re.fullmatch(r'[a-z_]+',receipt['book']):
            raise ValueError('invalid cached source path')
        path=output/'raw'/receipt['book']/receipt['path']
        if not path.resolve().is_relative_to(raw_root) or path.is_symlink() or path.stat().st_size>MAX_FILE or sha(path.read_bytes())!=receipt['sha256']:
            raise ValueError('cached source checksum/path differs')
        if path.suffix in {'.xml','.ptx'} and 'frontmatter' not in path.name and 'colophon' not in path.name:
            items,_=candidates(path.read_bytes())
            source_items[receipt['book'],receipt['path']]={(i['locator'],i['part'],i['latex'],i['role']):i for i in items}
    for r in rows:
        body=dict(r);ident=body.pop('id')
        if digest_json(body)!=ident or r['training_admitted'] or r['evaluation_admitted'] or r['purpose']!='external_textbook_practice':
            raise ValueError('textbook record identity/boundary mismatch')
        value,dom,written=parse(r['source_math'])
        if kernel.encode(value)!=r['expression_cbor'] or kernel.digest(value)!=r['digest'] or written!=r['written_arithmetic']:
            raise ValueError('textbook translation/roundtrip differs')
        if not set(dom.guards)<={c['digest'] for c in r['conditions']}:raise ValueError('textbook domain guard lost')
        p=r['provenance'];key=(p['locator'],p['part'],r['source_math'],p['role'])
        item=source_items.get((p['book'],p['path']),{}).get(key)
        if item is None or item['statement_xml']!=r['source_statement_xml']:raise ValueError('record no longer corresponds to source statement')
        if bool(item.get('reference'))!=('given_reference_cbor' in r):raise ValueError('given reference differs from source')
        if item.get('reference') and kernel.encode(parse(item['reference'])[0])!=r['given_reference_cbor']:
            raise ValueError('given reference differs from source')
    return rows,m


def practice(output,*,limit=24,seconds_per_case=1):
    if not 1<=limit<=200 or not 0<seconds_per_case<=10 or limit*seconds_per_case>1800:raise ValueError('invalid practice budget')
    output=Path(output);rows,m=load(output);started=time.monotonic();results=[]
    budget=Budget(seconds=seconds_per_case,catalogue='v2',max_depth=12,max_actions=4096,max_states=128,max_candidates=32,max_subsets=16)
    identity={'manifest_id':m['id'],'limit':limit,'budget':asdict(budget),
              'kernel':kernel.provenance(),'sources':source_hashes()}
    checkpoint=output/'practice_checkpoint.json'
    if checkpoint.exists():
        previous=json.loads(checkpoint.read_text())
        if previous['identity']!=identity:raise ValueError('practice resume identity differs; use fresh output')
        results=previous['results']
        if [r['id'] for r in results]!=[r['id'] for r in rows[:min(limit,len(results))]]:
            raise ValueError('practice checkpoint input order differs')
        for r in results:
            if not r['checks']['accepted'] or kernel.encode(replay(r['trace']))!=r['trace']['output_cbor']:
                raise VerificationError('practice checkpoint path failed')
    for row in rows[len(results):limit]:
        value=kernel.decode(row['expression_cbor']);goal=Goal(**row['practice_goal'])
        result=simplify(value,goal=goal,budget=budget,backend='auto')
        if not result.check.accepted or replay(result.to_dict())!=result.value:raise VerificationError('practice selected path failed')
        guards=[kernel.decode(c['expression_cbor']) for c in row['conditions']]
        independent=independent_check(value,result.value,guards,lambda:None)
        results.append({'id':row['id'],'book':row['provenance']['book'],'source_role':row['provenance']['role'],
                        'before':result.complexity_before,'after':result.complexity_after,'goal_satisfied':result.goal_satisfied,
                        'trace_depth':len(result.trace),'checks':asdict(result.check),'guarded_endpoint':independent,
                        'trace':result.to_dict(),'printed_answer_used':False})
        atomic(checkpoint,json.dumps({'identity':identity,'results':results}).encode())
    report={'schema':VERSION+'/practice','manifest_id':m['id'],'seconds_per_case':seconds_per_case,'kernel':kernel.provenance(),
            'identity':identity,'results':results,'job_seconds':time.monotonic()-started,'training_admitted':False,
            'usage':'external_practice_diagnostic_not_frozen_benchmark','printed_answers_used':False}
    atomic(Path(output)/'practice.json',(json.dumps(report,indent=2)+'\n').encode());return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('collect');p.add_argument('output',type=Path);p.add_argument('--books',nargs='+',choices=sorted(SOURCES));p.add_argument('--seconds',type=float,default=3500)
    p=sub.add_parser('verify');p.add_argument('output',type=Path)
    p=sub.add_parser('practice');p.add_argument('output',type=Path);p.add_argument('--limit',type=int,default=24);p.add_argument('--seconds-per-case',type=float,default=1)
    args=vars(parser.parse_args());command=args.pop('command')
    if command=='collect':result=collect(**args)
    elif command=='verify':rows,m=load(**args);result={'verified':len(rows),'manifest_id':m['id']}
    else:
        result=practice(**args);result={'checked':len(result['results']),'manifest_id':result['manifest_id']}
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
