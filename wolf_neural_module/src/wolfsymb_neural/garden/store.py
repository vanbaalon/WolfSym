"""Single-writer SQLite metadata and immutable, compressed CBOR blobs."""
import gzip
import hashlib
import json
import os
import sqlite3
import tempfile
from pathlib import Path

from ..serialization import canonical_json, digest_json

DDL = """
CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS families(id TEXT PRIMARY KEY,template TEXT NOT NULL,split TEXT NOT NULL,canonical TEXT UNIQUE NOT NULL,provenance TEXT NOT NULL,status TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS nodes(id TEXT PRIMARY KEY,blob TEXT NOT NULL,domain TEXT NOT NULL,cost INTEGER NOT NULL,form INTEGER NOT NULL,check_json TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS seeds(family TEXT PRIMARY KEY REFERENCES families(id),root TEXT NOT NULL REFERENCES nodes(id),complete INTEGER NOT NULL);
CREATE TABLE IF NOT EXISTS edges(id TEXT PRIMARY KEY,family TEXT NOT NULL REFERENCES families(id),source TEXT NOT NULL REFERENCES nodes(id),target TEXT NOT NULL REFERENCES nodes(id),action TEXT NOT NULL,exact INTEGER NOT NULL,modular TEXT NOT NULL,seconds REAL NOT NULL,output_nodes INTEGER NOT NULL);
CREATE INDEX IF NOT EXISTS edges_family ON edges(family);
CREATE TABLE IF NOT EXISTS goals(id TEXT PRIMARY KEY,config TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS queries(id TEXT PRIMARY KEY,family TEXT NOT NULL REFERENCES families(id),source TEXT NOT NULL REFERENCES nodes(id),goal TEXT NOT NULL REFERENCES goals(id));
CREATE TABLE IF NOT EXISTS labels(query TEXT NOT NULL REFERENCES queries(id),action TEXT NOT NULL,q REAL,probability REAL,coverage TEXT NOT NULL,PRIMARY KEY(query,action));
CREATE TABLE IF NOT EXISTS attempts(family TEXT NOT NULL,ordinal INTEGER NOT NULL,source TEXT NOT NULL,action TEXT NOT NULL,seconds REAL NOT NULL,status TEXT NOT NULL,output_nodes INTEGER NOT NULL DEFAULT -1,timeout INTEGER NOT NULL DEFAULT 0,PRIMARY KEY(family,ordinal));
CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY,config TEXT NOT NULL,status TEXT NOT NULL,error TEXT);
CREATE TABLE IF NOT EXISTS checks(subject TEXT NOT NULL,kind TEXT NOT NULL,status TEXT NOT NULL,details TEXT NOT NULL,PRIMARY KEY(subject,kind));
CREATE TABLE IF NOT EXISTS teachers(id TEXT PRIMARY KEY,family TEXT NOT NULL REFERENCES families(id),strategy TEXT NOT NULL,timing_dependent INTEGER NOT NULL,document TEXT NOT NULL);
"""


class GardenStore:
    def __init__(self, directory):
        self.directory=Path(directory); self.directory.mkdir(parents=True,exist_ok=True)
        self.blobs=self.directory/"blobs"; self.blobs.mkdir(exist_ok=True)
        self.db=sqlite3.connect(self.directory/"garden.sqlite")
        self.db.execute("PRAGMA foreign_keys=ON")
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.executescript(DDL)
        columns={row[1] for row in self.db.execute("PRAGMA table_info(attempts)")}
        if 'output_nodes' not in columns: self.db.execute("ALTER TABLE attempts ADD COLUMN output_nodes INTEGER NOT NULL DEFAULT -1")
        if 'timeout' not in columns: self.db.execute("ALTER TABLE attempts ADD COLUMN timeout INTEGER NOT NULL DEFAULT 0")
        version=self.db.execute("SELECT value FROM meta WHERE key='schema'").fetchone()
        if version and version[0]!="proofgarden-scalar/1": raise ValueError("incompatible garden schema")
        self.db.execute("INSERT OR IGNORE INTO meta VALUES('schema','proofgarden-scalar/1')")
        self.db.commit()

    def close(self): self.db.close()
    def __enter__(self): return self
    def __exit__(self,*_): self.close()

    def blob(self, data):
        key=hashlib.sha256(data).hexdigest(); destination=self.blobs/f"{key}.cbor.gz"
        if destination.exists():
            if self.read_blob(key)!=data: raise ValueError("content-addressed blob collision")
            return key
        fd,temporary=tempfile.mkstemp(prefix="blob-",dir=self.blobs)
        try:
            with os.fdopen(fd,"wb") as stream: stream.write(gzip.compress(data,mtime=0))
            os.replace(temporary,destination)
        finally:
            if os.path.exists(temporary): os.unlink(temporary)
        return key

    def read_blob(self,key):
        if len(key)!=64 or any(c not in "0123456789abcdef" for c in key): raise ValueError("invalid blob key")
        with gzip.open(self.blobs/f"{key}.cbor.gz","rb") as stream: data=stream.read((4<<20)+1)
        if len(data)>4<<20 or hashlib.sha256(data).hexdigest()!=key: raise ValueError("corrupt garden blob")
        return data

    def admit(self, record):
        family=record["family"]
        with self.db:
            existing=self.db.execute("SELECT status FROM families WHERE id=?",(family["id"],)).fetchone()
            if existing: return False
            overlap=self.db.execute("SELECT id FROM families WHERE canonical=?",(family["canonical"],)).fetchone()
            if overlap: return False
            self.db.execute("INSERT INTO families VALUES(?,?,?,?,?,?)",(family["id"],family["template"],family["split"],family["canonical"],canonical_json(family["provenance"]),"admitted"))
            for node in record["nodes"]:
                import base64
                if node["check"].get("status")!="passed" or node["check"].get("points",0)<8:
                    raise ValueError("unchecked garden endpoint")
                blob=self.blob(base64.b64decode(node["cbor"],validate=True))
                self.db.execute("INSERT OR IGNORE INTO nodes VALUES(?,?,?,?,?,?)",(node["id"],blob,canonical_json(node["conditions"]),node["cost"],node["form"],canonical_json(node["check"])))
                self.db.execute("INSERT OR IGNORE INTO checks VALUES(?,?,?,?)",(node['id'],"independent_endpoint","passed",canonical_json(node['check'])))
            self.db.execute("INSERT INTO seeds VALUES(?,?,?)",(family["id"],record["root"],int(record["complete"])))
            for edge in record["edges"]:
                if edge["exact"] is not True or edge["modular"]["status"] not in {"passed","not_sampled"}: raise ValueError("unchecked edge")
                self.db.execute("INSERT INTO edges VALUES(?,?,?,?,?,?,?,?,?)",(edge["id"],family["id"],edge["source"],edge["target"],canonical_json(edge["action"]),1,canonical_json(edge["modular"]),edge["seconds"],edge["output_nodes"]))
                self.db.execute("INSERT INTO checks VALUES(?,?,?,?)",(edge['id'],"exact_kernel","passed",canonical_json({"accepted":True})))
                self.db.execute("INSERT INTO checks VALUES(?,?,?,?)",(edge['id'],"independent_modular",edge['modular']['status'],canonical_json(edge['modular'])))
            for i,attempt in enumerate(record["attempts"]):
                timeout=attempt["status"] in {"E_BUDGET_TIME","wall_time_overrun"}
                self.db.execute("INSERT INTO attempts VALUES(?,?,?,?,?,?,?,?)",(family["id"],i,attempt["source"],canonical_json(attempt["action"]),attempt["seconds"],attempt["status"],attempt.get("output_nodes",-1),int(timeout)))
            self.db.execute("UPDATE jobs SET status='complete',error=NULL WHERE id=?",(family["id"],))
            for teacher in record.get('teachers',()):
                if not teacher.get('replayed'): raise ValueError('unchecked teacher trace')
                self.db.execute('INSERT INTO teachers VALUES(?,?,?,?,?)',
                                (digest_json(teacher),family['id'],teacher['strategy'],int(teacher['timing_dependent']),canonical_json(teacher['document'])))
        return True

    def quarantine(self,family_id,config,error):
        with self.db:
            self.db.execute("INSERT OR REPLACE INTO jobs VALUES(?,?,?,?)",(family_id,canonical_json(config),"quarantined",str(error)))

    def summary(self):
        counts={name:self.db.execute(f"SELECT count(*) FROM {name}").fetchone()[0] for name in ("families","nodes","edges","queries","labels","attempts")}
        counts["splits"]=dict(self.db.execute("SELECT split,count(*) FROM families GROUP BY split"))
        counts["quarantined"]=self.db.execute("SELECT count(*) FROM jobs WHERE status='quarantined'").fetchone()[0]
        counts["unchecked_edges"]=self.db.execute("SELECT count(*) FROM edges WHERE exact!=1").fetchone()[0]
        return counts

    def export(self,path,split="train"):
        if split not in {"train","validation"}: raise ValueError("only synthetic train/validation exports are allowed")
        from .audit import audit
        audit(self)
        path=Path(path)
        if path.exists(): raise FileExistsError(path)
        hasher=hashlib.sha256(); rows=0
        with path.open("wb") as raw:
            with gzip.GzipFile(fileobj=raw,mode="wb",mtime=0,filename="") as stream:
                for family,source,goal,action,q,probability,coverage in self.db.execute(
                    "SELECT q.family,q.source,g.config,l.action,l.q,l.probability,l.coverage FROM labels l JOIN queries q ON q.id=l.query JOIN goals g ON g.id=q.goal JOIN families f ON f.id=q.family WHERE f.split=? ORDER BY q.id,l.action",(split,)):
                    row={"schema":"garden-label/1","purpose":"synthetic_training" if split=="train" else "synthetic_validation","family":family,"state":source,"goal":json.loads(goal),"action":json.loads(action),"q":q,"probability":probability,"coverage":coverage}
                    data=(canonical_json(row)+"\n").encode(); hasher.update(data); stream.write(data); rows+=1
        return {"schema":"garden-export/1","rows":rows,"split":split,"content_sha256":hasher.hexdigest()}
