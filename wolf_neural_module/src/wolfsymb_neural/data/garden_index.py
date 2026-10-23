"""Read-only garden leakage indexing. This is not edge replay or data admission."""
import base64
from collections import OrderedDict,defaultdict
from contextlib import contextmanager
import fcntl
import gzip
import hashlib
import json
import math
import multiprocessing
import os
from pathlib import Path
import shutil
import sqlite3
import tempfile
import time

from .. import kernel
from ..contracts import Budget
from ..errors import ResourceLimit
from ..serialization import canonical_json,digest_json
from .benchmark_v1 import renaming_fingerprint

VERSION='garden-overlap-index/1'
_canonical_keys=OrderedDict()


class CorruptGarden(ValueError):
    pass


def _sha(path):
    result=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1<<20),b''): result.update(block)
    return result.hexdigest()


def _atomic(path,value):
    temporary=path.with_suffix('.tmp')
    temporary.write_text(canonical_json(value)+'\n'); temporary.replace(path)


@contextmanager
def _writer(directory):
    directory=Path(directory); directory.mkdir(parents=True,exist_ok=True)
    with (directory/'.writer.lock').open('a') as stream:
        try: fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError as error: raise ValueError('overlap index already has a writer') from error
        yield directory


def _source_files(garden):
    result={}
    for name in ('garden.sqlite','garden.sqlite-wal'):
        path=garden/name
        if path.is_symlink(): raise CorruptGarden('garden database cannot be a symlink')
        if path.exists():
            stat=path.stat()
            if not path.is_file(): raise CorruptGarden('garden database is not a regular file')
            result[name]=(stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)
    if 'garden.sqlite' not in result: raise FileNotFoundError(garden/'garden.sqlite')
    if sum(v[1] for v in result.values())>2<<30: raise ValueError('garden snapshot exceeds 2 GiB bound')
    return result


def prepare_snapshot(garden,directory):
    """Copy stable DB/WAL bytes before opening SQLite, so inputs get no sidecars.

    The temporary copy may replay its WAL. Only the metadata needed for overlap
    survives in a compact immutable snapshot; the 700 MB source is never edited.
    A changing source is rejected rather than mixing database/WAL generations.
    """
    garden=Path(garden)
    if garden.is_symlink() or not garden.is_dir(): raise ValueError('garden must be a real directory')
    garden=garden.resolve(); directory=Path(directory)
    before=_source_files(garden)
    with tempfile.TemporaryDirectory(prefix='garden-snapshot-',dir=directory) as temporary:
        temporary=Path(temporary); receipts=[]
        for name in sorted(before):
            target=temporary/name; shutil.copyfile(garden/name,target)
            receipts.append({'name':name,'sha256':_sha(target),'bytes':target.stat().st_size})
        if before!=_source_files(garden): raise ValueError('garden changed during snapshot; retry the same source')
        receipt={'garden':str(garden),'files':receipts}
        existing=directory/'snapshot.json'
        if existing.exists():
            old=json.loads(existing.read_text())
            if old['source']!=receipt: raise ValueError('garden source changed; choose a new index directory')
            if _sha(directory/'snapshot.sqlite')!=old['snapshot_sha256']: raise CorruptGarden('corrupt overlap snapshot')
            return old
        source=sqlite3.connect((temporary/'garden.sqlite').as_uri()+'?mode=ro',uri=True)
        source.execute('PRAGMA query_only=ON')
        try:
            source.execute('BEGIN')
            meta=dict(source.execute('SELECT key,value FROM meta'))
            if meta.get('schema')!='proofgarden-scalar/1': raise ValueError('unsupported garden schema')
            families=source.execute('SELECT id,template,split,status,canonical,provenance FROM families ORDER BY id').fetchall()
            nodes=source.execute('SELECT id,blob,domain,check_json FROM nodes ORDER BY id').fetchall()
            roots=source.execute('SELECT family,root FROM seeds ORDER BY family').fetchall()
            members=source.execute('SELECT family,root FROM seeds UNION SELECT family,source FROM edges UNION SELECT family,target FROM edges ORDER BY 1,2').fetchall()
            flags={'quarantined_jobs':source.execute("SELECT count(*) FROM jobs WHERE status='quarantined'").fetchone()[0],
                   'unchecked_edges':source.execute('SELECT count(*) FROM edges WHERE exact!=1').fetchone()[0],
                   'nonadmitted_families':sum(f[3]!='admitted' for f in families)}
        finally: source.close()
        if len(nodes)>1000000 or len(families)>100000: raise ValueError('garden metadata exceeds overlap bounds')
        node_ids={n[0] for n in nodes}; family_ids={f[0] for f in families}
        if {f for f,_ in roots}!=family_ids or any(f not in family_ids or n not in node_ids for f,n in members):
            raise CorruptGarden('garden has missing roots or dangling state membership')
        flags['unowned_nodes']=len(node_ids-{n for _,n in members})
        target=directory/'snapshot.tmp.sqlite'
        if target.exists(): target.unlink()  # only our incomplete local snapshot
        with sqlite3.connect(target) as db:
            db.executescript('CREATE TABLE meta(key PRIMARY KEY,value); CREATE TABLE families(id PRIMARY KEY,template,split,status,canonical,provenance); CREATE TABLE nodes(id PRIMARY KEY,blob,domain,check_json); CREATE TABLE roots(family PRIMARY KEY,node); CREATE TABLE members(family,node,PRIMARY KEY(family,node));')
            db.executemany('INSERT INTO meta VALUES(?,?)',sorted(meta.items()))
            db.executemany('INSERT INTO families VALUES(?,?,?,?,?,?)',families)
            db.executemany('INSERT INTO nodes VALUES(?,?,?,?)',nodes)
            db.executemany('INSERT INTO roots VALUES(?,?)',roots)
            db.executemany('INSERT INTO members VALUES(?,?)',members)
        target.replace(directory/'snapshot.sqlite')
        result={'schema':'garden-overlap-snapshot/1','source':receipt,'snapshot_sha256':_sha(directory/'snapshot.sqlite'),
                'nodes':len(nodes),'families':len(families),'flags':flags,
                'writer_kernel':json.loads(meta.get('builder_config','{}')).get('kernel')}
        _atomic(existing,result)
        return result


def _read_blob(garden,key):
    if not isinstance(key,str) or len(key)!=64 or any(c not in '0123456789abcdef' for c in key):
        raise CorruptGarden('invalid garden blob key')
    blobs=Path(garden)/'blobs'; path=blobs/f'{key}.cbor.gz'
    if blobs.is_symlink() or path.is_symlink(): raise CorruptGarden('garden blob cannot be a symlink')
    try:
        with gzip.open(path,'rb') as stream: raw=stream.read((4<<20)+1)
    except (OSError,EOFError) as error: raise CorruptGarden('unreadable garden blob') from error
    if len(raw)>4<<20 or hashlib.sha256(raw).hexdigest()!=key: raise CorruptGarden('garden blob hash mismatch')
    return raw


def _initialize():
    kernel.ws.set_threads(1); _canonical_keys.clear()


def _index_node(task):
    garden,node,blob,domain,check_json,seconds=task
    started=time.monotonic()
    def deadline():
        if time.monotonic()-started>=seconds: raise TimeoutError('overlap node budget')
    try:
        raw=_read_blob(garden,blob)
        conditions=json.loads(domain)
        expected=digest_json({'expression':blob,'conditions':conditions,'schema':'garden-state/1'})
        if expected!=node: raise CorruptGarden('garden state/domain identity mismatch')
        check=json.loads(check_json)
        if check.get('status')!='passed' or check.get('points',0)<8:
            raise CorruptGarden('garden endpoint has no declared independent check')
        with kernel.ws.time_limit(max(1e-9,seconds-(time.monotonic()-started))):
            expression=kernel.decode(base64.b64encode(raw).decode())
            kernel.validate(expression,Budget(),deadline)
            if kernel.digest(expression)!=blob: raise CorruptGarden('garden expression round-trip identity changed')
            for guard in conditions:
                if guard.get('kind')!='nonzero': raise CorruptGarden('unsupported garden condition metadata')
                value=kernel.decode(guard['expression_cbor'])
                kernel.validate(value,Budget(),deadline)
                if kernel.digest(value)!=guard['digest']: raise CorruptGarden('garden condition digest mismatch')
            canonical=kernel.canonical_rational(expression); canonical_digest=kernel.digest(canonical)
            if canonical_digest in _canonical_keys:
                _,key=_canonical_keys[canonical_digest]
            else:
                deadline()
                key=renaming_fingerprint(canonical,seconds=max(1e-9,seconds-(time.monotonic()-started)))
                if len(_canonical_keys)>=1024: _canonical_keys.popitem(last=False)
                _canonical_keys[canonical_digest]=(canonical,key)  # owning handles, no pointer identities
            deadline()
        return {'node':node,'blob':blob,'canonical_digest':canonical_digest,'family_key':key,
                'seconds':time.monotonic()-started,'status':'indexed'}
    except CorruptGarden as error:
        return {'node':node,'status':'corrupt','error':str(error),'seconds':time.monotonic()-started}
    except Exception as error:
        return {'node':node,'status':'unresolved','error':f'{type(error).__name__}: {error}',
                'seconds':time.monotonic()-started}


def _identity(snapshot,node_seconds):
    root=Path(__file__).parents[1]
    paths=[Path(__file__),Path(renaming_fingerprint.__code__.co_filename),
           *(root/name for name in ('kernel.py','contracts.py','serialization.py','data/templates.py'))]
    return {'schema':VERSION,'snapshot':snapshot,'kernel':kernel.provenance(),'node_seconds':node_seconds,
            'sources':{str(p.relative_to(root)):_sha(p) for p in paths},
            'fingerprint_schema':'rational-renaming/1','domain_policy':'ignore exclusions only for conservative leakage detection'}


def build_index(garden,directory,*,workers=8,seconds=300,node_seconds=10):
    if type(workers) is not int or not 1<=workers<=8: raise ValueError('workers must be from 1 to 8')
    if isinstance(seconds,bool) or not math.isfinite(seconds) or not 0<seconds<=3600: raise ValueError('job must last at most one hour')
    if isinstance(node_seconds,bool) or not math.isfinite(node_seconds) or not 0<node_seconds<=30: raise ValueError('node budget must be at most 30 seconds')
    started=time.monotonic()
    with _writer(directory) as directory:
        snapshot=prepare_snapshot(garden,directory); identity=_identity(snapshot,node_seconds)
        source=sqlite3.connect((directory/'snapshot.sqlite').resolve().as_uri()+'?immutable=1',uri=True)
        cache=sqlite3.connect(directory/'index.sqlite')
        try:
            cache.executescript('CREATE TABLE IF NOT EXISTS meta(key PRIMARY KEY,value); CREATE TABLE IF NOT EXISTS results(node PRIMARY KEY,blob,canonical_digest,family_key); CREATE TABLE IF NOT EXISTS attempts(node,status,seconds,error);')
            old=cache.execute("SELECT value FROM meta WHERE key='identity'").fetchone()
            if old and old[0]!=canonical_json(identity): raise ValueError('overlap index environment changed; choose a new directory')
            cache.execute("INSERT OR IGNORE INTO meta VALUES('identity',?)",(canonical_json(identity),)); cache.commit()
            if cache.execute("SELECT count(*) FROM attempts WHERE status='corrupt'").fetchone()[0]:
                raise CorruptGarden('quarantined overlap index cannot resume')
            rows=source.execute('SELECT id,blob,domain,check_json FROM nodes ORDER BY id').fetchall()
            done=dict(cache.execute('SELECT node,blob FROM results'))
            # Successful cached work never hides corruption of its source blob.
            for node,blob,_,_ in rows:
                if node in done: _read_blob(garden,blob)
            pending=[(str(Path(garden).resolve()),*row,node_seconds) for row in rows if row[0] not in done]
            pool=None
            try:
                if pending and time.monotonic()-started<seconds:
                    pool=multiprocessing.get_context('spawn').Pool(workers,initializer=_initialize)
                    results=pool.imap(_index_node,pending,chunksize=1)
                    for task in pending:
                        left=seconds-(time.monotonic()-started)
                        if left<=0: break
                        try: result=results.next(timeout=left)
                        except multiprocessing.TimeoutError: break
                        cache.execute('INSERT INTO attempts VALUES(?,?,?,?)',(result['node'],result['status'],result['seconds'],result.get('error')))
                        if result['status']=='indexed':
                            cache.execute('INSERT INTO results VALUES(?,?,?,?)',tuple(result[k] for k in ('node','blob','canonical_digest','family_key')))
                        cache.commit()
                        if result['status']=='corrupt': break
            finally:
                if pool is not None: pool.terminate(); pool.join()
            report=_report(source,cache,identity)
            _atomic(directory/'index.json',report)
            return report
        finally: source.close(); cache.close()


def _report(source,cache,identity):
    indexed={node:{'node':node,'blob':blob,'canonical_digest':canonical,'family_key':key}
             for node,blob,canonical,key in cache.execute('SELECT node,blob,canonical_digest,family_key FROM results ORDER BY node')}
    families={f:{'id':f,'template':t,'split':s,'status':status,'state_keys':set()}
              for f,t,s,status in source.execute('SELECT id,template,split,status FROM families ORDER BY id')}
    for family,node in source.execute('SELECT family,node FROM members ORDER BY family,node'):
        if node in indexed: families[family]['state_keys'].add(indexed[node]['family_key'])
    for family,node in source.execute('SELECT family,node FROM roots ORDER BY family'):
        families[family]['root']=node
        families[family]['root_key']=indexed[node]['family_key'] if node in indexed else None
    for family in families.values(): family['state_keys']=sorted(family['state_keys'])
    corrupt=cache.execute("SELECT count(*) FROM attempts WHERE status='corrupt'").fetchone()[0]
    total=source.execute('SELECT count(*) FROM nodes').fetchone()[0]
    flags=identity['snapshot']['flags']
    inconsistent=[f['id'] for f in families.values() if len(f['state_keys'])>1]
    complete=len(indexed)==total and not corrupt and not any(flags.values()) and not inconsistent
    report={'schema':VERSION,'identity':identity,'indexed_nodes':len(indexed),'total_nodes':total,'complete':complete,
            'corrupt_attempts':corrupt,'unresolved_nodes':total-len(indexed),
            'inconsistent_family_keys':inconsistent,
            'kernel_matches_writer':identity['snapshot']['writer_kernel']==identity['kernel'],
            'families':list(families.values()),'nodes':list(indexed.values()),
            'exact_key_count':len({n['family_key'] for n in indexed.values()}),
            'edge_replay_performed':False,'garden_release_certified':False,
            'source_flags':flags,'scope':'all stored states; current-kernel rational keys, not fresh graph admission'}
    report['id']=digest_json(report)
    return report


def load_index(directory):
    directory=Path(directory); report=json.loads((directory/'index.json').read_text())
    body=dict(report); ident=body.pop('id')
    if ident!=digest_json(body): raise CorruptGarden('overlap report checksum mismatch')
    identity=report['identity']
    if identity!=_identity(identity['snapshot'],identity['node_seconds']):
        raise ValueError('overlap index environment differs from its recorded identity')
    if _sha(directory/'snapshot.sqlite')!=identity['snapshot']['snapshot_sha256']:
        raise CorruptGarden('overlap snapshot checksum mismatch')
    with sqlite3.connect((directory/'snapshot.sqlite').resolve().as_uri()+'?immutable=1',uri=True) as source:
        with sqlite3.connect((directory/'index.sqlite').resolve().as_uri()+'?immutable=1',uri=True) as cache:
            if _report(source,cache,identity)!=report: raise CorruptGarden('overlap index records differ from report')
    # Revalidate the immutable blob content even when using a cached index.
    garden=identity['snapshot']['source']['garden']
    before=_source_files(Path(garden))
    files=[{'name':name,'sha256':_sha(Path(garden)/name),'bytes':before[name][1]} for name in sorted(before)]
    if before!=_source_files(Path(garden)) or files!=identity['snapshot']['source']['files']:
        raise ValueError('garden source changed since indexing; create a fresh index')
    for node in report['nodes']: _read_blob(garden,node['blob'])
    return report
