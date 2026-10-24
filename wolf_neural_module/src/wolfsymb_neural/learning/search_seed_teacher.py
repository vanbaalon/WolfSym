"""Derive engineering supervision from owned search seeds and checked teachers.

Source exports remain unassigned. Partition every seed before inspecting teacher
success; related mechanisms and exact/renaming equivalences stay together. Only
executed actions receive labels, and unresolved searches never become stop labels.
"""
import argparse
from collections import defaultdict
from dataclasses import asdict
import gzip
import json
import multiprocessing
from pathlib import Path
import time

from .. import kernel
from ..actions import Action, StateCache, execute
from ..errors import ResourceLimit, VerificationError
from ..garden.checking import check_modular
from ..serialization import digest_json
from . import multistep
from .checkpoint import atomic, sha, write_tensors
from .features import Shape

VERSION='search-seed-teacher/1'
ROOT=Path(__file__).resolve().parents[1]


def read_export(directory,teacher_directory=None):
    """Require a pinned owned constructor, not an arbitrary external CBOR input."""
    directory=Path(directory)
    manifest=json.loads((directory/'export/manifest.json').read_text())
    if manifest['schema']!='search-seed-manifest/1':raise ValueError('owned search-seed export required')
    identity=json.loads((directory/'identity.json').read_text())
    if identity!=manifest['identity'] or digest_json(identity)!=manifest['resume_identity']:
        raise ValueError('source identity differs')
    # Kernel upgrades are permitted only through exact CBOR regeneration and
    # independent trace replay below, not by trusting historical check strings.
    for name,expected in identity['sources'].items():
        if not (ROOT/name).resolve().is_relative_to(ROOT) or sha(ROOT/name)!=expected:
            raise ValueError('pinned source code differs')
    def unpack(name):
        path=directory/'export'/name
        if path.is_symlink() or path.stat().st_size>128<<20 or sha(path)!=manifest['files'][name]['sha256']:
            raise ValueError('source export checksum/size differs')
        with gzip.open(path,'rb') as stream:raw=stream.read((128<<20)+1)
        if len(raw)>128<<20:raise ValueError('decompressed source size limit')
        return [json.loads(line) for line in raw.splitlines()]
    rows=unpack('seeds.jsonl.gz');diagnostics=unpack('diagnostics.jsonl.gz')
    if len(rows)!=manifest['records'] or len({r['seed_id'] for r in rows})!=len(rows):raise ValueError('seed count/identity differs')
    for row in rows:
        body=dict(row);ident=body.pop('id')
        if digest_json(body)!=ident:raise ValueError('seed checksum differs')
        if (row['schema']!='search-seed/1' or row['purpose']!='search_seed_engineering_only'
            or row['training_admitted'] or row['split']!='unassigned' or row['category']!='construction'
            or row['constructor']['module']!='wolfsymb_neural.data.search_seed_families'):
            raise ValueError('owned original construction required')
    if len({d['seed_id'] for d in diagnostics})!=len(diagnostics):raise ValueError('duplicate teacher observations')
    receipt={'manifest_sha256':sha(directory/'export/manifest.json'),
        'files':manifest['files'],'resume_identity':manifest['resume_identity'],'source_identity':identity}
    if teacher_directory is not None:
        teacher_directory=Path(teacher_directory)
        teacher_manifest=json.loads((teacher_directory/'manifest.json').read_text())
        body=dict(teacher_manifest);ident=body.pop('id')
        if digest_json(body)!=ident or teacher_manifest['identity']['source']!=receipt:
            raise ValueError('current teacher identity/source differs')
        if teacher_manifest['identity']['kernel']!=kernel.provenance():raise ValueError('use the teacher-pinned kernel environment')
        diagnostics=[]
        for item in teacher_manifest['files']:
            if item['seed_id'] not in {r['seed_id'] for r in rows}:raise ValueError('unknown teacher input')
            path=teacher_directory/'cases'/f'{item["seed_id"]}.json'
            if sha(path)!=item['sha256']:raise ValueError('teacher checksum differs')
            diagnostics.append(json.loads(path.read_text()))
        receipt={**receipt,'current_teacher_manifest_sha256':sha(teacher_directory/'manifest.json'),
                 'teacher_identity':teacher_manifest['identity']}
    return rows,{d['seed_id']:d for d in diagnostics},receipt


def partition(rows):
    """Reserve whole ancestry/equivalence components before using any outcomes."""
    parent={r['family']:r['family'] for r in rows};owners={}
    def find(x):
        while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
        return x
    for row in sorted(rows,key=lambda r:r['seed_id']):
        keys=[('component',row['ancestry']['component'])]
        keys += [('mechanism',x) for x in row['ancestry']['shared_mechanisms']]
        keys += [(k,row['keys'][k]) for k in ('canonical_key','renaming_key') if row['keys'].get(k)]
        # Actual declared relations to another new family bind its component;
        # merely sharing a broad subject is not a formula ancestry claim.
        for name,source,relation in row['ancestry']['related_existing_lineages']:
            if source=='search_seeds' and relation!='shared_theme' and name in parent:
                a,b=find(row['family']),find(name);parent[max(a,b)]=min(a,b)
        for key in keys:
            a,b=find(row['family']),find(owners.setdefault(key,row['family']));parent[max(a,b)]=min(a,b)
    groups=defaultdict(list)
    for row in rows:groups[find(row['family'])].append(row)
    protected=set();reserved=set()
    for component,group in groups.items():
        relations=[v for r in group for v in r['ancestry']['related_existing_lineages']]
        if any(source=='test' for _,source,_ in relations):protected.add(component)
        elif any(source=='validation' for _,source,_ in relations):reserved.add(component)
        if any(v.get('frozen_validation_or_test') or v.get('structural') is True for r in group for v in r['overlap'].values()):
            protected.add(component)
    usable=sorted(set(groups)-protected)
    if len(usable)<2:raise ValueError('not enough unprotected ancestry components')
    # Entire components are chosen in a stable outcome-independent order.
    target=max(1,round(.2*sum(len(groups[g]) for g in usable)))
    validation=set(reserved)-protected
    minimum_components=min(3,len(usable)-1)
    for component in sorted(usable,key=lambda c:digest_json([VERSION,c])):
        if sum(len(groups[g]) for g in validation)>=target and len(validation)>=minimum_components:break
        if len(validation)<len(usable)-1:validation.add(component)
    if not validation or not (set(usable)-validation):raise ValueError('partition has no train or validation component')
    records=[{'id':r['id'],'seed_id':r['seed_id'],'family':r['family'],'component':component,
              'split':'excluded' if component in protected else 'validation' if component in validation else 'train'}
             for component,group in sorted(groups.items()) for r in sorted(group,key=lambda x:x['seed_id'])]
    return {'version':VERSION+'/partition','records':records,'protected_test_components':sorted(protected),
            'prior_validation_components':sorted(reserved),'outcome_independent':True,
            'policy':'whole declared ancestry/shared mechanisms/canonical and renaming equivalences; test relations excluded'}


def trajectory(row,diagnostic):
    if diagnostic.get('quarantine'):raise VerificationError('source diagnostic disagreement')
    if (diagnostic.get('seed_id')!=row['seed_id'] or diagnostic.get('family')!=row['family']
        or diagnostic.get('initial_leaves')!=row['size']['leaves']):raise VerificationError('teacher source mismatch')
    if not diagnostic.get('steps'):raise ResourceLimit('no executed teacher continuation; stop is unknown')
    checks=diagnostic.get('checks',{})
    if not checks.get('exact_kernel',{}).get('accepted') or checks.get('trace_replay')!='passed':
        raise ResourceLimit('teacher exact endpoint unresolved')
    return {'id':row['id'],'slot':row['seed_id'],'family':row['family'],
            'expression_cbor':row['expression_cbor'],'reference_cbor':diagnostic['best_found_cbor'],
            'reference_digest':diagnostic['best_found_digest'],
            'conditions':{'construction':row['domain']['construction_divisors'],
                          'action_conditions':row['domain']['kernel_conditions']},'trace':diagnostic['steps']}


def supervise(arguments):
    row,diagnostic,shape,negatives=arguments;kernel.ws.set_threads(1)
    try:
        from ..data.search_seed_families import candidate
        with kernel.ws.time_limit(120):
            source,_=candidate(row['family'],row['constructor']['key'])['build']()
            if kernel.digest(source)!=row['digest'] or kernel.encode(source)!=row['expression_cbor']:
                raise VerificationError('seed does not regenerate from owned construction')
            arrays,metadata=multistep.supervise(trajectory(row,diagnostic),shape=Shape(**shape),negatives=negatives)
            # Check the deterministic 5% modular edge sample in addition to the
            # exact replay and guarded endpoints already checked by supervise.
            state=source;states=[state];actions=[]
            for raw in diagnostic['steps']:
                action=Action.from_dict(raw['action']);state=execute(state,action,budget=multistep.LIMITS,
                    conditions=row['domain']['kernel_conditions']);states.append(state);actions.append(action)
            states,_,_=multistep.erase_cycles(states,actions);memo=StateCache(multistep.LIMITS)
            modular=[]
            for observation in metadata['observations']:
                value=states[observation['index']]
                for attempt in observation['attempts']:
                    if attempt['status']!='checked':continue
                    edge=digest_json([row['id'],observation['source'],attempt['action']['id'],attempt['output_digest']])
                    if int(edge[:16],16)%20:continue
                    child=execute(value,Action.from_dict(attempt['action']),budget=multistep.LIMITS,
                        memo=memo,conditions=row['domain']['kernel_conditions'])
                    modular.append({'edge':edge,**check_modular(value,child,edge,multistep.LIMITS)})
            # The last teacher state is best known under bounds, not a proved
            # stopping point. Keep only actual decision states in this pilot.
            keep=[i for i,o in enumerate(metadata['observations']) if o['expert'] is not None]
            if not keep:raise ResourceLimit('no encodable executed decision state')
            arrays={k:v[keep] for k,v in arrays.items()}
            metadata.update(modular_sample=modular,terminal_frames_excluded=True,
                labels='best-known checked trajectory continuations plus executed counterfactuals; unexecuted masked',
                graph_complete=False,teacher_timing_dependent=diagnostic.get('timed_out',False),
                source_stratum=row['size']['stratum'])
        return {'id':row['id'],'arrays':arrays,'metadata':metadata}
    except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded) as error:return {'id':row['id'],'unresolved':str(error)}
    except Exception as error:return {'id':row['id'],'quarantine':f'{type(error).__name__}: {error}'}


def prepare(directory,output,*,workers=8,seconds=3500,negatives=4,teachers=None):
    if not 1<=workers<=8 or not 0<seconds<=3600 or not 1<=negatives<=15:raise ValueError('invalid bounded preparation job')
    started=time.monotonic();rows,diagnostics,receipt=read_export(directory,teachers);roles=partition(rows)
    role_by_id={r['id']:r for r in roles['records']};shape=Shape(nodes=512,actions=32)
    dependencies=['learning/search_seed_teacher.py','learning/multistep.py','learning/features.py','learning/checkpoint.py',
                  'actions/__init__.py','garden/checking.py','kernel.py','check.py','contracts.py','measures.py','serialization.py']
    identity={'source':receipt,'partition':roles,'shape':asdict(shape),'catalogue':'v2','budget':asdict(multistep.LIMITS),
              'negatives':negatives,'kernel':kernel.provenance(),'sources':{name:sha(ROOT/name) for name in dependencies}}
    output=Path(output);output.mkdir(parents=True,exist_ok=True);pin=output/'identity.json'
    if pin.exists() and json.loads(pin.read_text())!=identity:raise ValueError('preparation resume identity differs')
    atomic(pin,(json.dumps(identity,indent=2)+'\n').encode())
    if (output/'quarantine.json').exists():raise VerificationError('quarantine blocks training data')
    completed=output/'dataset.json'
    if completed.exists():
        manifest=json.loads(completed.read_text());body=dict(manifest);ident=body.pop('id')
        if digest_json(body)!=ident or manifest['identity']!=identity:raise ValueError('completed dataset identity differs')
        for c in manifest['cases']:
            if c['id'] not in role_by_id or c['split']!=role_by_id[c['id']]['split'] or sha(output/'cases'/f'{c["id"]}.safetensors')!=c['tensor_sha256']:
                raise ValueError('completed case identity/split/tensor differs')
        return summary(manifest)
    eligible=[r for r in rows if role_by_id[r['id']]['split']!='excluded' and r['seed_id'] in diagnostics]
    pending=[r for r in eligible if not (output/'cases'/f'{r["id"]}.json').exists() and not (output/'unresolved'/f'{r["id"]}.json').exists()]
    with multiprocessing.get_context('spawn').Pool(workers) as pool:
        results=pool.imap(supervise,[(r,diagnostics[r['seed_id']],asdict(shape),negatives) for r in pending])
        for _ in pending:
            try:result=results.next(timeout=max(0,seconds-(time.monotonic()-started)))
            except multiprocessing.TimeoutError:break
            if 'quarantine' in result:
                atomic(output/'quarantine.json',json.dumps(result).encode());raise VerificationError(result['quarantine'])
            if 'unresolved' in result:
                atomic(output/'unresolved'/f'{result["id"]}.json',json.dumps(result).encode());continue
            key=result['id'];arrays=result['arrays'];path=output/'cases'/f'{key}.safetensors';write_tensors(path,arrays)
            case={'id':key,'split':role_by_id[key]['split'],'component':role_by_id[key]['component'],
                  'tensor_sha256':sha(path),'shapes':{k:list(v.shape) for k,v in arrays.items()},'metadata':result['metadata']}
            atomic(output/'cases'/f'{key}.json',(json.dumps(case)+'\n').encode())
            print(json.dumps({'prepared':case['metadata']['slot'],'queries':len(arrays['root'])}),flush=True)
    missing=[r['seed_id'] for r in eligible if not (output/'cases'/f'{r["id"]}.json').exists() and not (output/'unresolved'/f'{r["id"]}.json').exists()]
    if missing:return {'status':'checkpointed','missing':missing}
    cases=[json.loads(p.read_text()) for p in sorted((output/'cases').glob('*.json'))]
    for c in cases:
        if c['id'] not in role_by_id or c['split']!=role_by_id[c['id']]['split'] or sha(output/'cases'/f'{c["id"]}.safetensors')!=c['tensor_sha256']:
            raise ValueError('case identity/split/tensor differs')
    if {c['split'] for c in cases}!={'train','validation'}:raise ValueError('checked training/validation shortage')
    manifest={'schema':'neural-multistep/1','identity':identity,'cases':cases,
        'dataset_sha256':digest_json([(c['id'],c['tensor_sha256']) for c in cases]),
        'records':{s:[c['metadata'] for c in cases if c['split']==s] for s in ('train','validation')},
        'usage':'owned_search_seed_engineering_training','test_shard_opened':False,
        'source_seed_count':len(rows),'diagnostic_count':len(diagnostics),'original_admission_flags_modified':False,
        'unresolved':[json.loads(p.read_text()) for p in sorted((output/'unresolved').glob('*.json'))],
        'promotion_blockers':['engineering_only; full garden factory/scale gates open',
            'bounded teacher trajectories are not complete graphs or globally shortest paths',
            'historical lineage review and cross-registry equivalence audit incomplete',
            'independent equal-time neural benefit and inverse-scramble comparison pending'],
        'seconds':time.monotonic()-started}
    manifest['id']=digest_json(manifest);target=output/'dataset.json'
    if target.exists():
        previous=json.loads(target.read_text())
        if previous['identity']!=identity or previous['cases']!=cases:raise ValueError('completed dataset differs')
        manifest=previous
    else:atomic(target,(json.dumps(manifest,indent=2)+'\n').encode())
    return summary(manifest)


def summary(manifest):
    return {'status':'complete','id':manifest['id'],'seeds':len(manifest['cases']),
            'queries':{s:sum(c['shapes']['root'][0] for c in manifest['cases'] if c['split']==s) for s in ('train','validation')}}


def _teach_case(arguments):
    row,limits=arguments;kernel.ws.set_threads(1)
    try:
        from ..data.search_seed_families import candidate
        from ..search.native import search
        from ..contracts import Budget
        from ..check import replay
        with kernel.ws.time_limit(120):
            source,dom=candidate(row['family'],row['constructor']['key'])['build']()
            if kernel.digest(source)!=row['digest'] or kernel.encode(source)!=row['expression_cbor']:
                raise VerificationError('current kernel changed owned seed representation')
            if set(dom.guards)!={g['digest'] for g in row['domain']['construction_divisors']}:
                raise VerificationError('current construction domain differs')
            budget=Budget(**limits);result=search(source,budget=budget,strategy='b2')
            if not result.check.accepted or replay(result.to_dict())!=result.value:raise VerificationError('teacher replay failed')
            guards=[kernel.decode(g['expression_cbor']) for g in row['domain']['construction_divisors']]
            multistep.GuardedChecker(source,guards,budget).check(result.value)
            state=source;steps=[]
            for step in result.trace:
                before=kernel.ws.leaf_count(state)
                state=execute(state,step.action,budget=budget,conditions=row['domain']['kernel_conditions'])
                steps.append({'action':step.action.to_dict(),'after':kernel.digest(state),
                    'leaves_before':before,'leaves_after':kernel.ws.leaf_count(state)})
            return {'schema':VERSION+'/teacher','seed_id':row['seed_id'],'family':row['family'],
                'initial_leaves':row['size']['leaves'],'steps':steps,
                'best_found_cbor':kernel.encode(result.value),'best_found_digest':kernel.digest(result.value),
                'checks':{'exact_kernel':{'accepted':True},'trace_replay':'passed','guarded_endpoint_points':8},
                'limits':limits,'stats':asdict(result.stats),'stop_reason':result.stop_reason,
                'timed_out':result.stats.budget_limit=='wall_time','optimality':'not_claimed'}
    except (ResourceLimit,kernel.ws.errors.TimeBudgetExceeded,*kernel.operation_error_types()) as error:
        return {'seed_id':row['seed_id'],'family':row['family'],'initial_leaves':row['size']['leaves'],
                'steps':[],'unresolved':f'{type(error).__name__}: {error}'}
    except Exception as error:return {'seed_id':row['seed_id'],'quarantine':f'{type(error).__name__}: {error}'}


def teach(directory,output,*,workers=8,seconds=3500):
    from ..contracts import Budget
    if not 1<=workers<=8 or not 0<seconds<=3600:raise ValueError('invalid teacher job envelope')
    version=kernel.ws._core.neural.version()
    if tuple(map(int,version.split('.'))) < (0,1,6):raise ValueError('current teachers require native runtime >=0.1.6')
    started=time.monotonic();rows,_,receipt=read_export(directory);roles=partition(rows)
    eligible={r['seed_id'] for r in roles['records'] if r['split']!='excluded'}
    rows=[r for r in rows if r['seed_id'] in eligible];output=Path(output);output.mkdir(parents=True,exist_ok=True)
    budget=asdict(Budget(seconds=10,catalogue='v2',max_states=200,max_actions=20000,max_depth=16,
        max_candidates=128,max_subsets=32,max_nodes=400000,max_terms=400000,max_coefficient_bits=131072,max_power=256))
    identity={'schema':VERSION+'/teachers','source':receipt,'partition':roles,'kernel':kernel.provenance(),
        'runtime':version,'budget':budget,'sources':{name:sha(ROOT/name) for name in
            ['learning/search_seed_teacher.py','learning/multistep.py','search/native.py','actions/__init__.py','kernel.py','check.py']}}
    pin=output/'identity.json'
    if pin.exists() and json.loads(pin.read_text())!=identity:raise ValueError('teacher resume identity differs')
    atomic(pin,(json.dumps(identity,indent=2)+'\n').encode())
    if (output/'quarantine.json').exists():raise VerificationError('teacher disagreement quarantined')
    pending=[r for r in rows if not (output/'cases'/f'{r["seed_id"]}.json').exists()]
    with multiprocessing.get_context('spawn').Pool(workers) as pool:
        results=pool.imap(_teach_case,[(r,budget) for r in pending])
        for _ in pending:
            try:result=results.next(timeout=max(0,seconds-(time.monotonic()-started)))
            except multiprocessing.TimeoutError:break
            if 'quarantine' in result:
                atomic(output/'quarantine.json',json.dumps(result).encode());raise VerificationError(result['quarantine'])
            atomic(output/'cases'/f'{result["seed_id"]}.json',(json.dumps(result)+'\n').encode())
            print(json.dumps({'teacher':result['seed_id'],'steps':len(result.get('steps',[]))}),flush=True)
    missing=[r['seed_id'] for r in rows if not (output/'cases'/f'{r["seed_id"]}.json').exists()]
    if missing:return {'status':'checkpointed','missing':missing}
    manifest={'identity':identity,'files':[{'seed_id':r['seed_id'],
        'sha256':sha(output/'cases'/f'{r["seed_id"]}.json')} for r in rows]}
    manifest['id']=digest_json(manifest);atomic(output/'manifest.json',(json.dumps(manifest,indent=2)+'\n').encode())
    return {'status':'complete','teachers':len(rows),'id':manifest['id']}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--workers',type=int,default=8);parser.add_argument('--seconds',type=int,default=3500)
    parser.add_argument('--negatives',type=int,default=4)
    parser.add_argument('--teach',action='store_true');parser.add_argument('--teachers',type=Path)
    args=vars(parser.parse_args());generate=args.pop('teach')
    if generate:
        args.pop('negatives');args.pop('teachers');result=teach(**args)
    else:result=prepare(**args)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
