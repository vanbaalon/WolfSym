"""Evaluation-only arithmetic capture; never executes a converted script.

The converter may call Boundary.record before preprocessing, with explicit
dependency/translation/guard evidence. The static reader implements only exact
integer arithmetic, free scalar symbols and straight-line assignments. Unknown
statements form a permanent scope barrier. This deliberately reports shortages.
"""
import argparse
import ast
from collections import Counter
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import re

from .. import kernel
from ..contracts import Budget,Goal
from ..learning.multistep import GuardedChecker
from ..serialization import digest_json
from .authored_extra import _atomic
from .authored_extra_families import Dom,E
from .benchmark_v1 import renaming_fingerprint
from .search_seeds import supported

VERSION='converted-boundary/1'
OPERATIONS={'simplify','full_simplify','cancel','together','factor','collect','expand','factor_content'}
LIMITS=Budget(max_nodes=20000,max_terms=20000,max_coefficient_bits=16384,max_power=128)
PAPER=re.compile(r'^(\d{4}\.\d{4,5})(?:v\d+)?__')
RESERVED={'I','E','Pi','pi','e','i','inf','oo','nan','zoo','True','False','None','previousResult'}


class Ineligible(ValueError):pass


class Boundary:
    def __init__(self,*,minimum_leaves=100):
        self.minimum=minimum_leaves;self.records=[]

    def record(self,expr,*,conditions,provenance,goal=None):
        required={'paper','notebook_sha256','ws_sha256','locator','converter_revision','kernel_revision',
                  'dependency_status','conversion_status','execution_status','guards_status','operation'}
        if not required<=provenance.keys():raise Ineligible('missing converter provenance')
        if provenance['dependency_status']!='resolved' or provenance['conversion_status']!='exact':raise Ineligible('tainted or lossy conversion')
        if provenance['execution_status'] not in ('static_arithmetic','bounded_allowlisted'):raise Ineligible('unqualified execution status')
        if provenance['guards_status']!='captured_before_normalization':raise Ineligible('written domain guards unavailable')
        if provenance['operation'] not in OPERATIONS:raise Ineligible('unsupported capture operation')
        if any(not provenance[k] for k in required):raise Ineligible('empty converter provenance')
        if supported(expr):raise Ineligible('not scalar rational over Q')
        leaves=kernel.ws.leaf_count(expr)
        if not self.minimum<=leaves<=10000:raise Ineligible('size outside evaluation bounds')
        variables=kernel.symbols(expr)
        if not variables or len(variables)>4:raise Ineligible('scalar symbol/isolation bound')
        symbol_map=provenance.get('symbol_map',{v.name:v.name for v in variables})
        if (not isinstance(symbol_map,dict) or not all(isinstance(k,str) and k and isinstance(v,str) for k,v in symbol_map.items())
                or len(set(symbol_map.values()))!=len(symbol_map) or set(symbol_map.values())!={v.name for v in variables}):
            raise Ineligible('incomplete or ambiguous original symbol map')
        goal=Goal() if goal is None else goal
        if not isinstance(goal,Goal):raise Ineligible('capture goal must be a validated Goal')
        guards=[]
        for c in conditions:
            guard=kernel.decode(c['expression_cbor'])
            if (c.get('kind')!='nonzero' or c.get('digest')!=kernel.digest(guard) or guard.context!=expr.context
                    or c.get('expression')!=kernel.text(guard)):raise Ineligible('invalid written guard metadata')
            guards.append(guard)
        checker=GuardedChecker(expr,guards,LIMITS,point_count=8);checker.check(expr)
        with kernel.ws.time_limit(2):key=renaming_fingerprint(expr,seconds=2)
        try:metadata=json.loads(json.dumps({'conditions':conditions,'provenance':provenance},allow_nan=False))
        except (TypeError,ValueError) as error:raise Ineligible('capture metadata must be finite JSON') from error
        row={'schema':VERSION,'purpose':'external_development_evaluation_only','training_admitted':False,
            'unseen_holdout':False,'expression_cbor':kernel.encode(expr),'conditions':metadata['conditions'],'leaves':leaves,
            'symbol_map':dict(symbol_map),'renaming_key':key,'provenance':metadata['provenance'],
            'checks':{'scalar_rational':'passed','independent_defined_points':8,'translation':'allowlisted_or_converter_asserted'},
            'goal':asdict(goal)}
        row['id']=digest_json(row);self.records.append(row);return row


class StaticReader:
    def __init__(self,boundary,source):
        self.boundary=boundary;self.source=source;self.env={};self.dom=Dom();self.barrier=False;self.diagnostics=[]

    def value(self,node):
        if isinstance(node,ast.Constant) and type(node.value) is int:
            if node.value.bit_length()>128:raise Ineligible('integer input bound')
            return E(node.value)
        if isinstance(node,ast.Name):
            if node.id in self.env:return self.env[node.id]
            if node.id in self.assigned or node.id in RESERVED or node.id.startswith('_'):raise Ineligible('unresolved dependency or reserved name')
            return kernel.ws.symbol(node.id)
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.USub,ast.UAdd)):
            val=self.value(node.operand);return -val if isinstance(node.op,ast.USub) else val
        if isinstance(node,ast.BinOp):
            a=self.value(node.left);b=self.value(node.right)
            if isinstance(node.op,ast.Add):return a+b
            if isinstance(node.op,ast.Sub):return a-b
            if isinstance(node.op,ast.Mult):return a*b
            if isinstance(node.op,ast.Div):return self.dom.div(a,b)
            if isinstance(node.op,ast.Pow):
                if b.kind!='number' or kernel.rational_value(b).denominator!=1:raise Ineligible('noninteger power')
                power=int(kernel.rational_value(b))
                if abs(power)>128:raise Ineligible('power bound')
                if power<0:self.dom.guard(a)
                return a**power
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and node.func.id in OPERATIONS and not node.keywords:
            if not node.args or len(node.args)>2 or len(node.args)==2 and node.func.id!='collect':raise Ineligible('capture call arity')
            expr=self.value(node.args[0]);variable=self.value(node.args[1]) if len(node.args)==2 else None
            if variable is not None and variable.kind!='symbol':raise Ineligible('collect variable is not a symbol')
            conditions=[{'kind':'nonzero','digest':k,'expression_cbor':kernel.encode(v),'expression':kernel.text(v)} for k,v in sorted(self.dom.guards.items())]
            provenance={**self.source,'locator':{'line':self.line,'column':node.col_offset},'operation':node.func.id,
                'designated_variable':variable.name if variable is not None else None,'dependency_status':'resolved',
                'conversion_status':'exact','execution_status':'static_arithmetic','guards_status':'captured_before_normalization'}
            self.boundary.record(expr,conditions=conditions,provenance=provenance)
            # Do not pretend preprocessing happened or use its missing result.
            raise Ineligible('input captured; operation result deliberately unresolved')
        raise Ineligible('outside pure arithmetic subset')

    def read(self,text):
        lines=text.splitlines()
        # Forward references to any assigned identifier cannot become free symbols.
        self.assigned=set()
        for line in lines:
            match=re.match(r'^\s*([A-Za-z_]\w*)\s*(?::=|=(?!=)|\[.*\]\s*=|\([^)]*\)\s*:=)',line)
            if match:self.assigned.add(match[1])
            try:
                tree=ast.parse(line.replace('^','**'))
                for node in ast.walk(tree):
                    if isinstance(node,ast.Name) and isinstance(node.ctx,ast.Store):self.assigned.add(node.id)
            except (SyntaxError,ValueError):pass
        if any('# not converted' in line.lower() for line in lines):
            self.barrier=True;self.diagnostics.append({'line':0,'reason':'file has translation loss markers'})
        for self.line,line in enumerate(lines,1):
            if len(line)>100000:
                self.barrier=True;self.diagnostics.append({'line':self.line,'reason':'statement byte bound'});continue
            if not line.strip() or line.lstrip().startswith('#'):continue
            try:
                tree=ast.parse(line.replace('^','**'))
                if len(tree.body)!=1:raise Ineligible('multiple statements')
                stmt=tree.body[0]
                if isinstance(stmt,ast.Expr) and isinstance(stmt.value,ast.Constant) and isinstance(stmt.value.value,str):continue
                if self.barrier:continue
                if '**' in line:raise Ineligible('ambiguous source double-star operator')
                if isinstance(stmt,ast.Assign) and len(stmt.targets)==1 and isinstance(stmt.targets[0],ast.Name):
                    self.env[stmt.targets[0].id]=self.value(stmt.value)
                elif isinstance(stmt,ast.Expr):self.value(stmt.value)
                else:raise Ineligible('unsupported statement')
            except (SyntaxError,ValueError,TypeError,RecursionError,ArithmeticError) as error:
                self.barrier=True;self.diagnostics.append({'line':self.line,'reason':str(error)[:200]})
        return self.diagnostics


def inventory(directory,output,*,archive,converter_revision,target=100,minimum_leaves=100):
    """Read a named converter directory; snapshot bytes and never follow links."""
    directory=Path(directory).resolve();output=Path(output);archive=Path(archive).resolve()
    if output.exists():raise FileExistsError('capture snapshots are immutable; use a fresh output')
    output.mkdir(parents=True);boundary=Boundary(minimum_leaves=minimum_leaves);files=[]
    (output/'capture_source.py').write_bytes(Path(__file__).read_bytes())
    for path in sorted(directory.glob('*.ws')):
        if path.is_symlink() or not path.is_file():continue
        match=PAPER.match(path.name)
        if not match:continue
        paper=match[1];before=path.stat()
        if before.st_size>1<<20:files.append({'file':path.name,'status':'oversize'});continue
        raw=path.read_bytes();after=path.stat()
        if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):
            files.append({'file':path.name,'status':'changing_source'});continue
        sha=hashlib.sha256(raw).hexdigest();snapshot=output/'ws'/path.name;snapshot.parent.mkdir(exist_ok=True);snapshot.write_bytes(raw)
        notebook_name=path.name.split('__',1)[1][:-3]+'.nb';notebook=archive/paper/notebook_name
        if not notebook.is_file() or notebook.is_symlink() or not notebook.resolve().is_relative_to(archive):
            files.append({'file':path.name,'status':'missing_notebook_provenance','ws_sha256':sha});continue
        provenance={'paper':paper,'notebook_sha256':hashlib.sha256(notebook.read_bytes()).hexdigest(),
            'ws_sha256':sha,'converter_revision':converter_revision,'kernel_revision':kernel.provenance(),
            'source_file':path.name,'producing_operation':'converted pure arithmetic'}
        reader=StaticReader(boundary,provenance)
        try:diagnostics=reader.read(raw.decode('utf8'))
        except Exception as error:diagnostics=[{'reason':type(error).__name__+': '+str(error)[:200]}]
        files.append({'file':path.name,'paper':paper,'ws_sha256':sha,'status':'inspected','diagnostics':diagnostics,
                      'static_capture_calls':len(re.findall(r'\b(?:simplify|full_simplify|cancel|together|factor|collect)\s*\(',raw.decode('utf8',errors='replace')))})
    selected=[];papers=Counter();seen=set()
    for row in sorted(boundary.records,key=lambda r:(r['provenance']['paper'],r['provenance']['source_file'],r['provenance']['locator']['line'])):
        paper=row['provenance']['paper']
        if len(selected)>=target or papers[paper]>=5 or row['renaming_key'] in seen:continue
        selected.append(row);papers[paper]+=1;seen.add(row['renaming_key'])
    _atomic(output/'records.json',selected)
    report={'schema':VERSION,'source_directory':str(directory),'files':files,'eligible_before_dedup':len(boundary.records),
        'selected':len(selected),'target':target,'shortage':max(0,target-len(selected)),'paper_groups':len(papers),
        'target_paper_groups':20,'group_shortage':max(0,20-len(papers)),'max_per_paper':5,'training_admitted':False,
        'unseen_holdout':False,'scripts_executed':False,'kernel':kernel.provenance(),
        'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'limitations':['static reader stops after unknown statements or any translation loss marker',
                      'dynamic inputs require converter Boundary.record with resolved dependencies and written guards',
                      'discovery workflows may have prior motif exposure; not unseen-paper evaluation']}
    _atomic(output/'report.json',report);return report


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory');parser.add_argument('output')
    parser.add_argument('--archive',required=True);parser.add_argument('--converter-revision',required=True);args=parser.parse_args()
    result=inventory(args.directory,args.output,archive=args.archive,converter_revision=args.converter_revision)
    print(json.dumps({k:v for k,v in result.items() if k!='files'},indent=2))

if __name__=='__main__':main()
