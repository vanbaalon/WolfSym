"""Bounded, resumable staging for authored problems, never a training loader."""
import ast
from collections import Counter,defaultdict
from dataclasses import asdict
from fractions import Fraction
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import subprocess
import sys
import time

from .. import kernel
from ..check import evaluate_fraction,verify
from ..contracts import Budget
from ..errors import ResourceLimit,VerificationError
from ..measures import leaf_count
from ..serialization import canonical_json,digest_json
from .authored_seeds import SEEDS
from .benchmark_v1 import renaming_fingerprint
from .benchmark_corpus_v2 import _exclusive

VERSION='authored-staging/4'
LIMITS=Budget()
CONTEXTS=(
    ('literal','{e}'),
    ('weighted_sum','(x+2*y)*({e})+(y-z)/(x+z+3)'),
    ('product_quotient_dx_small',None),
    ('product_quotient_dy_small',None),
    ('product_quotient_dz_small',None),
    ('product_quotient_dx_medium',None),
    ('product_quotient_dxx_medium',None),
    ('product_quotient_dxy_medium',None),
    ('product_quotient_dxx_large',None),
    ('product_quotient_dxy_large',None),
)


def parse_literal(text):
    """Parse arithmetic as data; retain divisors BEFORE L0 can erase them."""
    if not isinstance(text,str) or len(text.encode())>65536:
        raise ValueError('authored arithmetic exceeds 64 KiB')
    tree=ast.parse(text.replace('^','**'),mode='eval')
    pending=[(tree.body,0)]; count=0
    while pending:
        node,depth=pending.pop(); count+=1
        if count>10000 or depth>128: raise ValueError('authored AST exceeds bounds')
        pending.extend((child,depth+1) for child in ast.iter_child_nodes(node))
    conditions={}
    def condition(value):
        if value.kind=='number':
            if kernel.rational_value(value)==0: raise ValueError('identically zero divisor')
            return
        conditions[kernel.digest(value)]={'kind':'nonzero','expression':kernel.text(value),
                                         'expression_cbor':kernel.encode(value),'digest':kernel.digest(value)}
    def exponent(node):
        sign=1
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.UAdd,ast.USub)):
            sign=-1 if isinstance(node.op,ast.USub) else 1; node=node.operand
        if not isinstance(node,ast.Constant) or type(node.value) is not int or abs(node.value)>256:
            raise ValueError('only bounded literal integer powers are allowed')
        return sign*node.value
    def convert(node):
        if isinstance(node,ast.Constant) and type(node.value) is int and node.value.bit_length()<=16384:
            return kernel.ws.number(node.value)
        if isinstance(node,ast.Name) and node.id in ('x','y','z','t'):
            return kernel.ws.symbol(node.id)
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.UAdd,ast.USub)):
            value=convert(node.operand)
            return -value if isinstance(node.op,ast.USub) else value
        if isinstance(node,ast.BinOp):
            left=convert(node.left)
            if isinstance(node.op,ast.Pow):
                power=exponent(node.right)
                if power<0: condition(left)
                return left**power
            right=convert(node.right)
            if isinstance(node.op,ast.Add): return left+right
            if isinstance(node.op,ast.Sub): return left-right
            if isinstance(node.op,ast.Mult): return left*right
            if isinstance(node.op,ast.Div): condition(right); return left/right
        raise ValueError('unsupported authored arithmetic syntax')
    value=convert(tree.body)
    kernel.validate(value,LIMITS)
    return value,conditions


def construct(seed,variant):
    if type(variant) is not int or not 0<=variant<len(CONTEXTS): raise ValueError('unknown authored variant')
    ident,category,ancestry,left,right,note=seed
    operation,pattern=CONTEXTS[variant]
    construction={}
    if variant<2:
        raw_left,raw_right=pattern.format(e=left),pattern.format(e=right)
        before,left_domain=parse_literal(raw_left); after,right_domain=parse_literal(raw_right)
    else:
        # Grow the actual product before differentiation. Width counts real
        # factors in the source calculation, never zero padding/substitution.
        lower,upper=(100,299) if variant<5 else (300,999) if variant<8 else (1000,10000)
        variables=(['x'] if '_dx_' in operation else ['y'] if '_dy_' in operation else
                   ['z'] if '_dz_' in operation else ['x','x'] if '_dxx_' in operation else ['x','y'])
        for width in range(1,17):
            # Distinguish x and z derivatives even when the seed normalizes
            # to zero; symmetry would otherwise duplicate a control input.
            product='*'.join(f'(x+{i+1}*y+{i+2 if variables==["z"] else 1}*z+{i+1})' for i in range(width))
            pattern='(({e})+y+1)*('+product+')/(x+y+z+2)'
            raw_left,raw_right=pattern.format(e=left),pattern.format(e=right)
            source,left_domain=parse_literal(raw_left)
            before=source
            for variable in variables: before=kernel.differentiate(before,kernel.ws.symbol(variable))
            size=leaf_count(before)
            if size>upper: raise ValueError('authored source cannot reach the target band without overshooting')
            if size>=lower:
                reference_source,right_domain=parse_literal(raw_right)
                after=reference_source
                for variable in variables: after=kernel.differentiate(after,kernel.ws.symbol(variable))
                construction={'source_width':width,'derivative_variables':variables,
                              'source_cbor':kernel.encode(source),'reference_source_cbor':kernel.encode(reference_source),
                              'target_leaf_band':[lower,upper]}
                break
        else: raise ValueError('authored source did not reach the target band')
    conditions={**left_domain,**right_domain}
    return before,after,tuple(conditions[k] for k in sorted(conditions)),{
        'seed_id':ident,'category':category,'ancestry':ancestry,'note':note,'variant':variant,
        'operator':operation,'raw_source_input':raw_left,'raw_source_reference':raw_right,
        'author':'assistant','origin':'assistant_authored_literal' if variant==0 else 'scripted_context_variant',
        'reference_claim':'construction_derived_equivalent_representation_not_global_optimum',**construction}


def independent_check(before,after,conditions,deadline):
    """Evaluate even identity controls independently, on their original domain."""
    guards=[kernel.decode(c['expression_cbor']) for c in conditions]
    variables=sorted(set(s for e in (before,after,*guards) for s in kernel.symbols(e)),key=lambda s:s.name)
    nodes={e:kernel.validate(e,LIMITS,deadline) for e in (before,after,*guards)}
    rng=random.Random(int(kernel.digest(before),16)); checked=0
    for _ in range(128):
        deadline()
        point={s:Fraction(rng.randint(-127,127),rng.randint(1,7)) for s in variables}
        try:
            if any(evaluate_fraction(g,point,nodes=nodes[g],deadline=deadline)==0 for g in guards): continue
            left=evaluate_fraction(before,point,nodes=nodes[before],deadline=deadline)
            right=evaluate_fraction(after,point,nodes=nodes[after],deadline=deadline)
        except ZeroDivisionError: continue
        if left!=right: raise VerificationError('independent authored endpoint disagrees')
        checked+=1
        if checked==8: return {'checker':'authored-domain-fraction/1','status':'passed','points':checked}
    raise ResourceLimit('insufficient defined authored endpoint samples; retry without admission')


def check_case(seed_id,variant,seconds=10):
    started=time.monotonic()
    def deadline():
        if time.monotonic()-started>=seconds: raise TimeoutError('authored case deadline')
    seed=next(s for s in SEEDS if s[0]==seed_id)
    kernel.ws.set_threads(1)
    with kernel.ws.time_limit(seconds):
        before,after,conditions,provenance=construct(seed,variant)
        check=verify(before,after,deadline=deadline)
        if not check.accepted:
            if check.kernel_verdict=='unknown' or check.independent=='inconclusive':
                raise ResourceLimit(f'authored reference inconclusive: {check.reason}')
            raise VerificationError(f'authored reference rejected: {check.reason}')
        independent=independent_check(before,after,conditions,deadline)
        fingerprint=renaming_fingerprint(before,seconds=max(1e-9,seconds-(time.monotonic()-started)))
        deadline()
        before_size,after_size=leaf_count(before),leaf_count(after)
        row={'schema':VERSION,'purpose':'authored_engineering_only','split':'unassigned',
             'training_admitted':False,'provenance':provenance,'conditions':list(conditions),
             'expression_cbor':kernel.encode(before),'reference_cbor':kernel.encode(after),
             'digest':kernel.digest(before),'reference_digest':kernel.digest(after),'family_key':fingerprint,
             'size':{'input_leaves':before_size,'reference_leaves':after_size,
                     'stratum':'control_under_100' if before_size<100 else '100_299' if before_size<300 else '300_999' if before_size<1000 else '1000_10000' if before_size<=10000 else 'stress_over_10000'},
             'checks':{'kernel':asdict(check),'independent_endpoint':independent},
             'review':{'normalized_identity':before==after,'reference_smaller':after_size<before_size,
                       'mechanism_review':'assistant_authored_note_with_automated_structure_checks',
                       'human_review':'pending','global_optimality':'not_claimed'}}
    row['id']=digest_json(row)
    return row


def _atomic(path,document):
    temporary=path.with_suffix('.tmp')
    temporary.write_text(canonical_json(document)+'\n'); temporary.replace(path)


def _identity(variants):
    root=Path(__file__).parents[1]
    names=('data/authored.py','data/authored_seeds.py','data/benchmark_v1.py','data/templates.py',
           'data/benchmark_corpus_v2.py','data/benchmark_v2.py','kernel.py','check.py','contracts.py','measures.py','serialization.py')
    return {'schema':VERSION,'variants':variants,'kernel':kernel.provenance(),'python':platform.python_version(),
            'sources':{name:hashlib.sha256((root/name).read_bytes()).hexdigest() for name in names}}


def validate_row(row,seed_id,variant):
    document=dict(row); ident=document.pop('id')
    if digest_json(document)!=ident: raise ValueError('authored record checksum mismatch')
    if row['schema']!=VERSION: raise ValueError('unsupported authored record version')
    if row['provenance']['seed_id']!=seed_id or row['provenance']['variant']!=variant:
        raise ValueError('authored slot mismatch')
    if row['training_admitted'] or row['split']!='unassigned' or row['purpose']!='authored_engineering_only':
        raise ValueError('staged authored records cannot be promoted by relabeling')
    return row


def build(directory,*,variants=1,seconds=300):
    if type(variants) is not int or variants not in (1,10): raise ValueError('choose one or ten variants per seed')
    if isinstance(seconds,bool) or not math.isfinite(seconds) or not 0<seconds<=3600:
        raise ValueError('authored job must last at most one hour')
    directory=Path(directory)
    with _exclusive(directory):
        identity=_identity(variants); path=directory/'identity.json'
        if path.exists() and json.loads(path.read_text())!=identity:
            raise ValueError('authored source/kernel/config changed; choose a new directory')
        _atomic(path,identity)
        if (directory/'quarantine.json').exists(): raise VerificationError('quarantine blocks authored resume')
        started=time.monotonic(); failures=[]
        for seed in SEEDS:
            for variant in range(variants):
                path=directory/f'{seed[0]}-{variant}.json'
                if path.exists(): validate_row(json.loads(path.read_text()),seed[0],variant); continue
                remaining=seconds-(time.monotonic()-started)
                if remaining<=0: break
                request={'seed_id':seed[0],'variant':variant,'seconds':min(10.,remaining)}
                attempt_started=time.monotonic()
                detail={}
                try:
                    run=subprocess.run([sys.executable,'-m','wolfsymb_neural.data.authored'],
                                       input=json.dumps(request),capture_output=True,text=True,timeout=min(12.,remaining))
                    if run.returncode: raise ValueError(f'authored worker exited {run.returncode}: {run.stderr[-500:]}')
                    result=json.loads(run.stdout)
                    detail={k:v for k,v in result.items() if k!='row'}
                    if result.get('quarantine'):
                        _atomic(directory/'quarantine.json',{'request':request,'detail':result})
                        raise VerificationError('authored disagreement quarantined; shard cannot be released')
                    if 'error' in result: failures.append({'request':request,'detail':result}); continue
                    row=validate_row(result['row'],seed[0],variant); _atomic(path,row)
                    detail={'output_size':row['size']}
                except subprocess.TimeoutExpired:
                    detail={'error':'worker_timeout_retry_same_slot'}
                    failures.append({'request':request,'error':'worker_timeout_retry_same_slot'})
                finally:
                    receipt={'request':request,'seconds':time.monotonic()-attempt_started,
                             'status':'checked' if path.exists() else 'quarantined' if (directory/'quarantine.json').exists() else 'unresolved',
                             'detail':detail}
                    with (directory/'attempts.jsonl').open('a') as stream:
                        stream.write(canonical_json(receipt)+'\n'); stream.flush(); os.fsync(stream.fileno())
        _atomic(directory/'attempts.json',{'failures':failures})
        report=summarize(directory,variants)
        _atomic(directory/'summary.json',report)
        return report


def summarize(directory,variants):
    directory=Path(directory); rows=[]
    for seed in SEEDS:
        for variant in range(variants):
            path=directory/f'{seed[0]}-{variant}.json'
            if path.exists(): rows.append(validate_row(json.loads(path.read_text()),seed[0],variant))
    digests=Counter(r['digest'] for r in rows)
    categories=Counter(r['provenance']['category'] for r in rows)
    families=defaultdict(list)
    for row in rows: families[row['family_key']].append(row['provenance']['seed_id'])
    strata=Counter(r['size']['stratum'] for r in rows)
    return {'schema':'authored-summary/2','target':len(SEEDS)*variants,'checked_records':len(rows),
            'complete':len(rows)==len(SEEDS)*variants,'individually_authored_literals':sum(r['provenance']['variant']==0 for r in rows),
            'scripted_context_variants':sum(r['provenance']['variant']!=0 for r in rows),
            'proposed_constructions':len({r['provenance']['seed_id'] for r in rows}),
            'distinct_input_structures':len(digests),'duplicate_structures':sum(c-1 for c in digests.values()),
            'equivalence_renaming_keys':len(families),'normalization_identity_controls':sum(r['review']['normalized_identity'] for r in rows),
            'reference_smaller':sum(r['review']['reference_smaller'] for r in rows),'categories':dict(categories),
            'size_strata':dict(strata),
            'within_collection_family_links':sorted({tuple(sorted(set(v))) for v in families.values() if len(set(v))>1}),
            'status':'checked_engineering_staging_only','human_review':'pending','training_admitted':0,
            'partition_isolation':'pending_ancestry_and_cross_collection_audit',
            'primary_size_quotas_met':dict(strata)=={'control_under_100':100,'100_299':150,'300_999':150,'1000_10000':100},
            'source_identity_sha256':digest_json(json.loads((directory/'identity.json').read_text()))}


def audit_overlap(directory,corpora):
    """Read immutable key indexes; never simplify frozen evaluation inputs."""
    directory=Path(directory); identity=json.loads((directory/'identity.json').read_text())
    if identity!=_identity(identity['variants']): raise ValueError('authored environment differs from recorded identity')
    if (directory/'quarantine.json').exists(): raise VerificationError('quarantine blocks authored audit')
    rows=[]
    for seed in SEEDS:
        for variant in range(identity['variants']):
            path=directory/f'{seed[0]}-{variant}.json'
            if path.exists(): rows.append(validate_row(json.loads(path.read_text()),seed[0],variant))
    keys=defaultdict(list); corpora_receipts=[]
    for corpus in map(Path,corpora):
        manifest=json.loads((corpus/'manifest.json').read_text())
        if manifest['schema'] not in ('benchmark-input-freeze/1','benchmark-input-freeze/2'):
            raise ValueError('unsupported frozen corpus index')
        for split,shard in manifest['shards'].items():
            path=corpus/shard['path']
            if not path.resolve().is_relative_to(corpus.resolve()) or path.is_symlink(): raise ValueError('shard path escaped corpus')
            if hashlib.sha256(path.read_bytes()).hexdigest()!=shard['sha256']: raise ValueError('frozen shard checksum mismatch')
            with gzip.open(path,'rt') as stream:
                for line in stream:
                    row=json.loads(line)
                    if row['split']!=split: raise ValueError('frozen row split mismatch')
                    keys[row['family_id']].append({'corpus_id':manifest['corpus_id'],'split':split,'template':row['template']})
        corpora_receipts.append({'corpus_id':manifest['corpus_id'],'manifest_sha256':hashlib.sha256((corpus/'manifest.json').read_bytes()).hexdigest()})
    overlap=[{'seed_id':r['provenance']['seed_id'],'variant':r['provenance']['variant'],
              'matches':keys[r['family_key']]} for r in rows if r['family_key'] in keys]
    return {'schema':'authored-overlap/1','checked_records':len(rows),'corpora':corpora_receipts,
            'overlapping_records':len(overlap),'overlap':overlap,'solver_called_on_frozen_inputs':False,
            'ancestry_audit':'pending_even_if_no_exact_key_overlap','garden_overlap_audit':'pending',
            'training_admitted':0,'release_gate':'not_passed'}


if __name__=='__main__':
    import resource
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    request=json.load(sys.stdin)
    try:
        resource.setrlimit(resource.RLIMIT_CPU,(12,12))
        row=check_case(**request)
        print(canonical_json({'row':row}))
    except VerificationError as error:
        print(canonical_json({'error':str(error),'quarantine':True}))
    except Exception as error:
        print(canonical_json({'error':f'{type(error).__name__}: {error}','retry_same_slot':True}))
