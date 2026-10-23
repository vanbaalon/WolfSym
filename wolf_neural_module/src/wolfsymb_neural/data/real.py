"""Local, evaluation-only discovery. Text is parsed as data, never evaluated.

Notebook entries are inventoried but remain pending the Wolfbook held-output
adapter. They are never opened by this module.
"""
import hashlib
import base64
import json
import os
import stat
import subprocess
import sys
import time
from collections import Counter,defaultdict,deque
from pathlib import Path

from .. import kernel
from ..contracts import Budget
from ..measures import leaf_count
from ..serialization import canonical_json,digest_json

AUTHORIZED_ROOT=Path('/Users/k0959535/Dropbox/IntegrabilityProjects')
TEXT_SUFFIXES={'.m','.wl','.txt','.expr','.wexpr'}
NOTEBOOK_SUFFIXES={'.nb','.wb','.evsnb','.vsnb'}
OFFLINE_FLAGS=getattr(stat,'SF_DATALESS',0)|getattr(stat,'UF_OFFLINE',0)
LIMITS=Budget(max_nodes=10000,max_power=256,max_coefficient_bits=16384)


def _offline(info):
    return bool(getattr(info,'st_flags',0)&OFFLINE_FLAGS or
                getattr(info,'st_file_attributes',0)&getattr(stat,'FILE_ATTRIBUTE_OFFLINE',0))


def _inventory(root):
    """Internal walker also exercised against isolated fixtures in tests."""
    root=Path(root)
    if root.is_symlink() or not root.is_dir(): raise ValueError('inventory root must be a local directory, not a symlink')
    records=[]; skipped=Counter(); pending=[root]
    while pending:
        directory=pending.pop()
        try:
            if _offline(directory.stat(follow_symlinks=False)):
                skipped['online_only_directory']+=1; continue
            entries=sorted(os.scandir(directory),key=lambda e:e.name)
        except OSError:
            skipped['unreadable_directory']+=1; continue
        for entry in entries:
            if entry.is_symlink(): skipped['symlink']+=1; continue
            try:
                info=entry.stat(follow_symlinks=False)
            except OSError: skipped['unreadable_metadata']+=1; continue
            if _offline(info): skipped['online_only']+=1; continue
            if stat.S_ISDIR(info.st_mode): pending.append(Path(entry.path)); continue
            if not stat.S_ISREG(info.st_mode): continue
            suffix=Path(entry.name).suffix.lower()
            if suffix=='.mx': skipped['mx']+=1; continue
            if suffix not in TEXT_SUFFIXES|NOTEBOOK_SUFFIXES: continue
            relative=Path(entry.path).relative_to(root)
            records.append({'path':relative.as_posix(),'project':relative.parts[0] if len(relative.parts)>1 else '__root__',
                            'suffix':suffix,'bytes':info.st_size,'mtime_ns':info.st_mtime_ns,
                            'phase':'pure_expression_text' if suffix in TEXT_SUFFIXES else 'wolfbook_stored_output_pending'})
    return {'schema':'real-inventory/1','purpose':'evaluation_only','root':str(root),
            'files':sorted(records,key=lambda r:r['path']),'skipped':dict(skipped),
            'suffix_counts':dict(Counter(r['suffix'] for r in records))}


def inventory():
    return _inventory(AUTHORIZED_ROOT)


def _read_local(root,record):
    path=root/record['path']
    if path.is_symlink() or not path.resolve().is_relative_to(root.resolve()): raise ValueError('path escaped authorized root')
    if record['bytes']>8<<20: raise ValueError('text exceeds 8 MiB limit')
    fd=os.open(path,os.O_RDONLY|getattr(os,'O_NOFOLLOW',0))
    try:
        before=os.fstat(fd)
        if _offline(before): raise ValueError('online-only file')
        if not stat.S_ISREG(before.st_mode): raise ValueError('not a regular file')
        with os.fdopen(fd,'rb',closefd=False) as stream: raw=stream.read((8<<20)+1)
        after=os.fstat(fd)
        if len(raw)>8<<20 or (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):
            raise ValueError('oversize or changing text file')
        return raw
    finally: os.close(fd)


def _candidate(raw,record):
    text=raw.decode('utf-8-sig').strip()
    expr=kernel.parse(text,'mathematica')
    kernel.validate(expr,LIMITS)
    size=leaf_count(expr,LIMITS)
    if not 100<=size<=10000: raise ValueError('outside frozen 100–10000-leaf eligibility')
    canonical=kernel.digest(kernel.canonical_rational(expr))
    symbols=kernel.symbols(expr)
    return {'schema':'real-task/1','purpose':'evaluation_only','split':'D1-real',
            'provenance':{**record,'sha256':hashlib.sha256(raw).hexdigest(),'cell':None,
                          'classification':'unknown_original_pure_expression','conversion':'static_exact_parser/1'},
            'symbol_mapping':{s.name:s.name for s in symbols},'digest':kernel.digest(expr),'canonical_digest':canonical,
            'expression_cbor':kernel.encode(expr),'leaf_count':size,'conditions':kernel.conditions(expr,LIMITS)}


def _isolated_candidate(raw,record,timeout):
    request=canonical_json({'raw':base64.b64encode(raw).decode(),'record':record})
    completed=subprocess.run([sys.executable,'-m','wolfsymb_neural.data.real_worker'],
                             input=request,capture_output=True,text=True,timeout=timeout)
    if completed.returncode!=0: raise ValueError(f'parser_process_exit_{completed.returncode}')
    response=json.loads(completed.stdout)
    if 'error' in response: raise ValueError(response['error'])
    return response['row']


def extract_text(output,*,seconds=3600):
    """Freeze up to 200 eligible expressions, round-robin across projects.

    Reports shortages and pending notebook adapters without relaxing eligibility.
    No extracted content is accepted by synthetic/garden loaders.
    """
    if not 0<seconds<=3600: raise ValueError('extraction jobs must be at most one hour')
    output=Path(output)
    if output.exists(): raise FileExistsError(output)
    started=time.monotonic(); inv=inventory(); root=AUTHORIZED_ROOT
    groups=defaultdict(deque)
    for record in inv['files']:
        if record['suffix'] in TEXT_SUFFIXES: groups[record['project']].append(record)
    projects=sorted(groups); accepted=[]; rejected=Counter(); seen_files=set(); seen_expr=set(); per_file=Counter()
    examined=0; exhausted=False; outcomes=[]
    while projects and len(accepted)<200 and time.monotonic()-started<seconds:
        for project in tuple(projects):
            if len(accepted)>=200 or time.monotonic()-started>=seconds: break
            if not groups[project]: projects.remove(project); continue
            record=groups[project].popleft(); examined+=1
            filehash=None
            try:
                raw=_read_local(root,record); filehash=hashlib.sha256(raw).hexdigest()
                if filehash in seen_files: rejected['duplicate_file']+=1; continue
                seen_files.add(filehash)
                row=_isolated_candidate(raw,record,max(.01,min(5,seconds-(time.monotonic()-started))))
                if row['canonical_digest'] in seen_expr: rejected['duplicate_expression']+=1; continue
                if per_file[record['path']]>=20: rejected['per_notebook_cap']+=1; continue
                row['id']=digest_json(row); accepted.append(row); seen_expr.add(row['canonical_digest']); per_file[record['path']]+=1
            except Exception as error:
                kind='parser_timeout' if isinstance(error,subprocess.TimeoutExpired) else str(error) if str(error).startswith('parser_process_exit_') else type(error).__name__
                rejected[kind]+=1
                outcomes.append({**record,'sha256':filehash,'status':kind,'purpose':'evaluation_only'})
    exhausted=not projects or all(not group for group in groups.values())
    output.mkdir(parents=True)
    task_bytes=''.join(canonical_json(row)+'\n' for row in accepted).encode()
    (output/'tasks.jsonl').write_bytes(task_bytes)
    (output/'inventory.json').write_text(json.dumps(inv,indent=2)+'\n')
    (output/'rejections.jsonl').write_text(''.join(canonical_json(row)+'\n' for row in outcomes))
    manifest={'schema':'real-extraction/1','purpose':'evaluation_only','split':'D1-real','root':str(root),
              'target':200,'accepted':len(accepted),'shortage':200-len(accepted),'files_examined':examined,
              'rejected':dict(rejected),'projects':dict(Counter(r['provenance']['project'] for r in accepted)),
              'eligibility':{'min_leaves':100,'max_leaves':10000,'per_notebook':20,'domain':'scalar rational functions over Q'},
              'elapsed_seconds':time.monotonic()-started,'stop_reason':'target_reached' if len(accepted)==200 else 'text_exhausted' if exhausted else 'job_time_limit',
              'notebook_adapters':'pending; notebook content was not read',
              'frozen_text_selection':len(accepted)==200 or exhausted,
              'complete_D1_real_gate':False,'tasks_sha256':hashlib.sha256(task_bytes).hexdigest(),
              'kernel':kernel.provenance(),'provenance':[r['provenance'] for r in accepted]}
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return {k:v for k,v in manifest.items() if k!='provenance'}
