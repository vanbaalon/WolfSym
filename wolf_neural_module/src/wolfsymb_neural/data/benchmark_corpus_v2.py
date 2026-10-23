"""Coverage-v2 corpus. Versioned fork leaves the frozen v1 implementation intact."""
import gzip
import fcntl
import hashlib
import json
import math
import multiprocessing
import platform
import sqlite3
import time
from collections import Counter
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from pathlib import Path

from .. import kernel
from ..serialization import canonical_json, digest_json
from .benchmark_v2 import REGISTRY, STRATA, VERSION, registry_manifest, renaming_fingerprint, sized_construction
from ..check import verify
from ..errors import ResourceLimit, VerificationError


@dataclass(frozen=True)
class CorpusConfig:
    train: int = 1500
    validation: int = 500
    test: int = 500
    seed: int = 20261023
    verification_seconds: int = 30

    def __post_init__(self):
        for name, value in asdict(self).items():
            if type(value) is not int or value < (0 if name == 'seed' else 1):
                raise ValueError('corpus counts must be positive integers; seed nonnegative')
        if self.train+self.validation+self.test > 100000:
            raise ValueError('corpus exceeds 100000-task research limit')
        if self.verification_seconds>300:
            raise ValueError('per-task verification limit exceeds 300 seconds')


def _sources():
    directory = Path(__file__).parent
    return {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
            for name in ('benchmark_v2.py', 'benchmark_corpus_v2.py', 'benchmark_v1.py', 'templates.py', '../check.py',
                         '../kernel.py', '../contracts.py', '../measures.py', '../serialization.py')}


def descriptor(config, slot, attempt=0):
    if type(slot) is not int or not 0 <= slot < config.train+config.validation+config.test:
        raise ValueError('invalid corpus slot')
    if type(attempt) is not int or not 0 <= attempt < 16:
        raise ValueError('attempt must be from 0 to 15')
    index = slot
    for split in ('train', 'validation', 'test'):
        if index < getattr(config, split):
            break
        index -= getattr(config, split)
    names = [name for name, info in REGISTRY.items() if info['split'] == split]
    template = names[index % len(names)]
    payload = {'version': VERSION, 'master_seed': config.seed, 'slot': slot, 'attempt': attempt,
               'template': template, 'split': split, 'stratum': (index//len(names)) % 3}
    payload['seed'] = int(digest_json(payload)[:16], 16)
    return payload


def _construct(item):
    desc,task_seconds = item if isinstance(item,tuple) else (item,30)
    kernel.ws.set_threads(1)
    started = time.monotonic()
    def deadline():
        if time.monotonic()-started>=task_seconds:
            raise TimeoutError('task verification time limit')
    try:
        with kernel.ws.time_limit(task_seconds):
            expr, size = sized_construction(desc['template'], desc['seed'], desc['stratum'])
            fingerprint = renaming_fingerprint(expr, seconds=task_seconds)
            reference_check = None
            if 'reference_cbor' in size:
                reference_check = verify(expr,kernel.decode(size['reference_cbor']),deadline=deadline)
                if not reference_check.accepted:
                    raise VerificationError('constructed reference did not pass exact and independent checks')
        row = {'schema': 'benchmark-candidate-task/2',
               'purpose': 'evaluation_only' if desc['split'] == 'test' else 'synthetic_research',
               'descriptor': desc, 'split': desc['split'], 'template': desc['template'],
               'relationship_group': REGISTRY[desc['template']]['relationship_group'],
               'family_id': fingerprint, 'digest': kernel.digest(expr),
               'expression_cbor': kernel.encode(expr), 'size': size,
               'reference_check':asdict(reference_check) if reference_check is not None else None}
        row['id'] = digest_json(row)
        return {'row': row, 'seconds': time.monotonic()-started}
    except VerificationError as error:
        return {'error':type(error).__name__, 'quarantine':True, 'reason':str(error),
                'seconds':time.monotonic()-started, 'descriptor':desc}
    except (ValueError, TimeoutError, ResourceLimit, kernel.ws.errors.TimeBudgetExceeded) as error:
        return {'error': type(error).__name__, 'reason':str(error), 'seconds': time.monotonic()-started, 'descriptor': desc,
                'retry_same': isinstance(error, (TimeoutError, ResourceLimit, kernel.ws.errors.TimeBudgetExceeded))}


def _open(directory, config):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(directory/'corpus.sqlite')
    db.execute('PRAGMA journal_mode=WAL')
    db.executescript('''
        CREATE TABLE IF NOT EXISTS metadata(key TEXT PRIMARY KEY,value TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS tasks(slot INTEGER PRIMARY KEY,id TEXT UNIQUE NOT NULL,
          digest TEXT UNIQUE NOT NULL,fingerprint TEXT NOT NULL,split TEXT NOT NULL,row TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS attempts(id INTEGER PRIMARY KEY,slot INTEGER,attempt INTEGER,status TEXT NOT NULL,
          seconds REAL NOT NULL,detail TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS violations(slot INTEGER PRIMARY KEY,detail TEXT NOT NULL);
    ''')
    identity = {'schema': 'benchmark-corpus/2', 'config': asdict(config), 'source_sha256': _sources(),
                'registry': registry_manifest(), 'kernel': kernel.provenance(), 'python_version': platform.python_version()}
    encoded = canonical_json(identity)
    old = db.execute("SELECT value FROM metadata WHERE key='identity'").fetchone()
    if old and old[0] != encoded:
        db.close()
        raise ValueError('corpus source/config/kernel changed; use a new directory')
    db.execute("INSERT OR IGNORE INTO metadata VALUES('identity',?)", (encoded,))
    db.commit()
    return db, identity


def _validate_job(workers, seconds):
    if type(workers) is not int or not 1 <= workers <= 8:
        raise ValueError('workers must be from 1 to 8')
    if isinstance(seconds, bool) or not math.isfinite(seconds) or not 0 < seconds <= 3600:
        raise ValueError('job time must be positive and at most one hour')


@contextmanager
def _exclusive(directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    with (directory/'.writer.lock').open('a') as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError('corpus already has an active writer') from error
        yield


def build_corpus(directory, config=None, *, workers=8, seconds=3600):
    with _exclusive(directory):
        return _build_corpus(directory, config, workers=workers, seconds=seconds)


def _build_corpus(directory, config=None, *, workers=8, seconds=3600):
    config = config or CorpusConfig()
    _validate_job(workers, seconds)
    db, identity = _open(directory, config)
    if (Path(directory)/'manifest.json').exists():
        db.close()
        raise ValueError('corpus already exported; frozen inputs cannot be extended')
    started = time.monotonic()
    total = config.train+config.validation+config.test
    pool = multiprocessing.get_context('spawn').Pool(workers)
    stopped = False
    try:
        while time.monotonic()-started < seconds:
            done = {r[0] for r in db.execute('SELECT slot FROM tasks')}
            # Timing-dependent failures remain unresolved. Resume retries the
            # identical seed, so worker load cannot alter the chosen inputs.
            trials = dict(db.execute("SELECT slot,MAX(attempt)+1 FROM attempts WHERE status IN ('ValueError','duplicate_representation') GROUP BY slot"))
            pending = [descriptor(config, slot, trials.get(slot, 0)) for slot in range(total)
                       if slot not in done and trials.get(slot, 0) < 16]
            if not pending or db.execute('SELECT COUNT(*) FROM violations').fetchone()[0]:
                break
            results = pool.imap(_construct, [(d,config.verification_seconds) for d in pending], chunksize=1)
            inconclusive = False
            for desc in pending:
                left = seconds-(time.monotonic()-started)
                if left <= 0:
                    stopped = True
                    break
                try:
                    result = results.next(timeout=left)
                except multiprocessing.TimeoutError:
                    stopped = True
                    break
                status = result.get('error', 'accepted')
                inconclusive |= result.get('retry_same', False)
                if result.get('quarantine'):
                    db.execute('INSERT OR REPLACE INTO violations VALUES(?,?)',(desc['slot'],canonical_json(result)))
                    stopped=True
                if 'row' in result:
                    row = result['row']
                    owner = db.execute('SELECT split FROM tasks WHERE fingerprint=? LIMIT 1', (row['family_id'],)).fetchone()
                    duplicate = db.execute('SELECT slot FROM tasks WHERE digest=?', (row['digest'],)).fetchone()
                    if owner and owner[0] != row['split']:
                        status = 'cross_partition_equivalence'
                        db.execute('INSERT OR REPLACE INTO violations VALUES(?,?)', (desc['slot'], canonical_json(row)))
                    elif duplicate:
                        status = 'duplicate_representation'
                    else:
                        db.execute('INSERT INTO tasks VALUES(?,?,?,?,?,?)',
                                   (desc['slot'], row['id'], row['digest'], row['family_id'], row['split'], canonical_json(row)))
                db.execute('INSERT INTO attempts(slot,attempt,status,seconds,detail) VALUES(?,?,?,?,?)',
                           (desc['slot'], desc['attempt'], status, result['seconds'], canonical_json(desc)))
                # One durable single-writer transaction per task. Even a killed
                # worker loses at most its pending task, never admitted records.
                db.commit()
                if status == 'cross_partition_equivalence':
                    stopped = True
                    break
            if stopped or inconclusive:
                break
    finally:
        pool.terminate()
        pool.join()
        db.execute('PRAGMA wal_checkpoint(TRUNCATE)')
        admitted = db.execute('SELECT COUNT(*) FROM tasks').fetchone()[0]
        violations = db.execute('SELECT COUNT(*) FROM violations').fetchone()[0]
        attempts = db.execute('SELECT status,COUNT(*) FROM attempts GROUP BY status').fetchall()
        db.close()
    return {'schema': 'benchmark-build/2', 'admitted': admitted, 'requested': total,
            'complete': admitted == total and not violations, 'violations': violations,
            'attempt_statuses': dict(attempts), 'elapsed_seconds': time.monotonic()-started,
            'workers': workers, 'identity_digest': digest_json(identity), 'benchmark_gate_met': False}


def audit_corpus(directory, *, workers=8, seconds=3600):
    """Regenerate each task, including its exact renaming-equivalence key."""
    _validate_job(workers, seconds)
    directory = Path(directory)
    with sqlite3.connect(directory/'corpus.sqlite') as db:
        identity = json.loads(db.execute("SELECT value FROM metadata WHERE key='identity'").fetchone()[0])
        config = CorpusConfig(**identity['config'])
        if (identity['source_sha256'] != _sources() or identity['kernel'] != kernel.provenance()
                or identity['python_version'] != platform.python_version()):
            raise ValueError('audit requires the pinned corpus source and kernel')
        if db.execute('SELECT COUNT(*) FROM violations').fetchone()[0]:
            raise ValueError('cross-partition violations block release')
        stored = list(db.execute('SELECT slot,row FROM tasks ORDER BY slot'))
    started = time.monotonic()
    checked, owners, representations, splits, strata, templates = 0, {}, set(), Counter(), Counter(), Counter()
    descriptors = []
    for slot, text in stored:
        row = json.loads(text)
        desc = row['descriptor']
        if desc != descriptor(config, slot, desc['attempt']):
            raise ValueError('task descriptor does not match its predetermined partition')
        descriptors.append(desc)
    with multiprocessing.get_context('spawn').Pool(workers) as pool:
        regenerated = pool.imap(_construct, [(d,config.verification_seconds) for d in descriptors], chunksize=1)
        for (_, text), desc in zip(stored, descriptors):
            left = seconds-(time.monotonic()-started)
            if left <= 0:
                raise TimeoutError('corpus audit incomplete; release blocked')
            try:
                result = regenerated.next(timeout=left)
            except multiprocessing.TimeoutError as error:
                raise TimeoutError('corpus audit incomplete; release blocked') from error
            if 'row' not in result or canonical_json(result['row']) != text:
                raise ValueError('task regeneration or equivalence audit failed')
            row = result['row']
            if row['digest'] in representations:
                raise ValueError('duplicate representation')
            representations.add(row['digest'])
            if owners.setdefault(row['family_id'], row['split']) != row['split']:
                raise ValueError('equivalence family crosses partitions')
            checked += 1
            splits[row['split']] += 1
            strata[str(desc['stratum'])] += 1
            templates[desc['template']] += 1
    complete = checked == config.train+config.validation+config.test
    return {'schema': 'benchmark-corpus-audit/2', 'passed': complete, 'tasks': checked,
            'families': len(owners), 'split_counts': dict(splits), 'stratum_counts': dict(strata),
            'template_counts': dict(templates), 'cross_partition_overlap': 0,
            'category_coverage':identity['registry']['category_counts'],
            'identity_digest': digest_json(identity), 'elapsed_seconds': time.monotonic()-started,
            'scope': 'all stored inputs regenerated; exact Q-rational equivalence and all symbol renamings',
            'benchmark_gate_met': False}


def freeze_corpus(directory, *, workers=8, seconds=3600):
    with _exclusive(directory):
        return _freeze_corpus(directory, workers=workers, seconds=seconds)


def _freeze_corpus(directory, *, workers=8, seconds=3600):
    directory = Path(directory)
    if (directory/'manifest.json').exists():
        raise FileExistsError('frozen corpus manifest already exists')
    audit = audit_corpus(directory, workers=workers, seconds=seconds)
    if not audit['passed']:
        raise ValueError('short corpus cannot be frozen')
    with sqlite3.connect(directory/'corpus.sqlite') as db:
        identity = json.loads(db.execute("SELECT value FROM metadata WHERE key='identity'").fetchone()[0])
        rows = [json.loads(text) for (text,) in db.execute('SELECT row FROM tasks ORDER BY slot')]
    shards = {}
    for split in ('train', 'validation', 'test'):
        raw = ''.join(canonical_json(row)+'\n' for row in rows if row['split'] == split).encode()
        payload = gzip.compress(raw, mtime=0)
        name = f'{split}-{hashlib.sha256(payload).hexdigest()}.jsonl.gz'
        destination = directory/name
        if destination.exists() and destination.read_bytes() != payload:
            raise ValueError('immutable shard collision')
        destination.write_bytes(payload)
        shards[split] = {'path': name, 'sha256': hashlib.sha256(payload).hexdigest(), 'rows': audit['split_counts'][split]}
    manifest = {'schema': 'benchmark-input-freeze/2', 'status': 'inputs_frozen_coverage_v2_candidate',
                'identity': identity, 'shards': shards, 'audit': audit,
                'performance_claims': False, 'benchmark_gate_met': False}
    manifest['corpus_id'] = digest_json({'identity': identity, 'shards': shards})
    # Exclusive creation prevents replacing the chosen test inputs on rerun.
    with (directory/'manifest.json').open('x') as stream:
        stream.write(json.dumps(manifest, indent=2)+'\n')
    return manifest


def verify_frozen(directory):
    """Check immutable shard bytes and predetermined identities before use."""
    directory = Path(directory)
    manifest = json.loads((directory/'manifest.json').read_text())
    if manifest['schema'] != 'benchmark-input-freeze/2':
        raise ValueError('unknown frozen corpus schema')
    identity, shards = manifest['identity'], manifest['shards']
    if manifest['corpus_id'] != digest_json({'identity': identity, 'shards': shards}):
        raise ValueError('frozen corpus identity mismatch')
    config = CorpusConfig(**identity['config'])
    owners, ids, slots = {}, set(), set()
    for split in ('train', 'validation', 'test'):
        shard = shards[split]
        expected_name = f"{split}-{shard['sha256']}.jsonl.gz"
        if shard['path'] != expected_name:
            raise ValueError('invalid frozen shard path')
        path = directory/expected_name
        if path.is_symlink() or path.stat().st_size > 256 << 20:
            raise ValueError('invalid frozen shard size or symlink')
        if hashlib.sha256(path.read_bytes()).hexdigest() != shard['sha256']:
            raise ValueError('frozen shard checksum mismatch')
        count = 0
        with gzip.open(path, 'rb') as stream:
            while line := stream.readline((1 << 20)+1):
                if len(line) > 1 << 20:
                    raise ValueError('frozen corpus row exceeds 1 MiB')
                row = json.loads(line)
                if line != (canonical_json(row)+'\n').encode():
                    raise ValueError('noncanonical frozen row')
                desc = row['descriptor']
                if (row['split'] != split or desc != descriptor(config, desc['slot'], desc['attempt'])
                        or row['id'] != digest_json({k: v for k, v in row.items() if k != 'id'})
                        or row['id'] in ids or desc['slot'] in slots):
                    raise ValueError('frozen task identity or partition mismatch')
                if owners.setdefault(row['family_id'], split) != split:
                    raise ValueError('frozen equivalence family crosses partitions')
                ids.add(row['id']); slots.add(desc['slot']); count += 1
        if count != shard['rows'] or count != getattr(config, split):
            raise ValueError('frozen shard count mismatch')
    return {'corpus_id': manifest['corpus_id'], 'passed': True, 'tasks': len(ids),
            'scope': 'shard integrity and recorded identities; mathematical regeneration is in audit_corpus'}
