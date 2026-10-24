"""Audit the teacher extension and publish its data/training/comparison gate."""
import argparse
import json
from pathlib import Path
import re
import time

import numpy as np
from wolfsymb_neural import kernel
from wolfsymb_neural.garden.store import GardenStore
from wolfsymb_neural.learning import controller_data as D, controller as M
from wolfsymb_neural.learning.checkpoint import atomic, sha, read_tensors
from wolfsymb_neural.learning.controller_training import metrics
from wolfsymb_neural.serialization import load_json

ROOT = Path(__file__).resolve().parents[1]
LOCAL = ROOT / 'local'


def run(args):
    started = time.monotonic()
    kernel.ws.set_threads(1)
    data, manifest = D.load(args.dataset)
    if kernel.provenance()!=manifest['identity']['kernel']:
        raise ValueError('loaded kernel differs from teacher dataset')
    _, base = D.load(args.base)
    inherited = set(manifest['base_case_ids'])
    additional = [r for r in manifest['cases'] if r['id'] not in inherited]
    held = lambda m: [{k: r[k] for k in ('id', 'root', 'family', 'tensors')} for r in m['cases'] if r['split']=='validation' and 'tensors' in r]
    if held(manifest) != held(base) or any(r['split']!='train' for r in additional):
        raise ValueError('held data changed or teacher crossed partition')
    audit_path = args.dataset / 'verification.json'
    if args.reuse_audit:
        audit = load_json(audit_path)
        if audit['dataset_id'] != manifest['id'] or audit['loader_source_sha256'] != sha(Path(D.__file__)):
            raise ValueError('audit provenance changed')
    else:
        families = sorted({r['family'] for r in additional if 'tensors' in r})
        audited = []
        replayed = 0
        with GardenStore(manifest['garden_directory']) as store:
            for family in families:
                provenance = json.loads(store.db.execute('SELECT provenance FROM families WHERE id=?',(family,)).fetchone()[0])
                replayed += D.audit_family(store, family, provenance)
                audited.append(family)
                print(json.dumps({'families_audited':len(audited),'total':len(families)}),flush=True)
            garden = store.summary()
        audit = {'schema':'strong-teacher-data-audit/1','dataset_id':manifest['id'],
            'loader_source_sha256':sha(Path(D.__file__)), 'families':audited, 'garden':garden,
            'affected_family_edges_replayed':replayed,
            'semantics':D.audit_semantics(args.dataset),'validation_unchanged':True,
            'additional_train_queries':sum('tensors' in r for r in additional),
            'unresolved':sum('tensors' not in r for r in additional), 'seconds':time.monotonic()-started}
        atomic(audit_path,(json.dumps(audit,indent=2)+'\n').encode())
    models = []
    for seed in (0,1,2):
        path = args.models / f'seed-{seed}'
        if not (path/'report.json').exists():
            continue
        policy = M.ControllerPolicy(path/'best')
        validation = metrics(policy.parameters,data['validation'])
        parity = []
        for case in manifest['cases']:
            if case['split']!='validation' or 'tensors' not in case:
                continue
            tensor = Path(case.get('artifact_directory',args.dataset))/'cases'/f'{case["id"]}.safetensors'
            arrays = read_tensors(tensor,case['tensors']['shapes'])
            p = policy.parameters
            native = kernel.ws._core.neural.controller_predict(policy.manifest['width'],p['input.w'].ravel().tolist(),p['input.b'].tolist(),
                p['output.w'].ravel().tolist(),p['output.b'].tolist(),arrays['x'].tolist())
            reference = M.forward(p,arrays['x'])
            if not np.allclose(reference,native,atol=1e-5,rtol=1e-4):
                raise ValueError('teacher controller native parity failed')
            def order(scores):
                return sorted(range(len(case['actions'])),key=lambda i:(-round(float(scores[i][0])/.001),case['actions'][i]['id']))
            parity.append(order(reference)==order(native))
        if not all(parity):
            raise ValueError('teacher controller golden rankings differ')
        models.append({'seed':seed,'checkpoint':policy.manifest['id'],'validation':validation,
            'ranked_panels':len(parity),'numpy_native_parity':True,'training_report_sha256':sha(path/'report.json')})
    comparison = load_json(args.comparison) if args.comparison.exists() else None
    if comparison and comparison['dataset_id']!=manifest['id']:
        raise ValueError('comparison dataset differs')
    tests = {}
    for label, path in (('on',args.module_on_log),('off',args.module_off_log)):
        if path:
            match = re.search(r'(\d+) passed(?:, (\d+) skipped)? in ',path.read_text())
            if not match or 'FAILED ' in path.read_text():
                raise ValueError('module test summary failed or missing')
            tests[label] = {'passed':int(match[1]),'skipped':int(match[2] or 0),'log_sha256':sha(path)}
    receipt = {'schema':'strong-teacher-checkpoint/1','dataset_id':manifest['id'],'base_dataset_id':base['id'],
        'kernel':kernel.provenance(),'audit':audit,'models':models,
        'training_counts':{k:len(v['x']) for k,v in data.items()},
        'module_tests':tests,'receipt_source_sha256':sha(Path(__file__)),
        'comparison_sha256':sha(args.comparison) if comparison else None,
        'comparison':{k:comparison[k] for k in ('wins','ties','losses','components','component_interval')} if comparison else None,
        'production_promoted':False,'neural_benefit_claimed':False,'frozen_test_opened':False,
        'limitations':['training queries selected by checked TRAIN headroom; validation data retained unchanged',
            'three held ancestry components are an engineering pilot, not broad generalization evidence',
            'offline discovery effort is not included in known-path replay timing',
            'the partial graph carries best-known feasible labels, not global optima']}
    atomic(args.output,(json.dumps(receipt,indent=2)+'\n').encode())
    return {k:receipt[k] for k in ('training_counts','comparison','production_promoted')}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dataset',type=Path,default=LOCAL/'controller-strong-teacher-v8')
    p.add_argument('--base',type=Path,default=LOCAL/'controller-features-v5')
    p.add_argument('--models',type=Path,default=LOCAL/'controller-strong-models-v8')
    p.add_argument('--comparison',type=Path,default=ROOT/'reports/controller_strong_teacher.json')
    p.add_argument('--output',type=Path,default=ROOT/'reports/strong_teacher_checkpoint.json')
    p.add_argument('--reuse-audit',action='store_true')
    p.add_argument('--module-on-log',type=Path)
    p.add_argument('--module-off-log',type=Path)
    print(json.dumps(run(p.parse_args()),indent=2))
