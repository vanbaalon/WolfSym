"""Native graph generation, independent admission, resumable ordered commits."""
import multiprocessing
import hashlib
import time
from dataclasses import asdict,replace
from pathlib import Path

from .. import kernel
from ..actions import domain_digest
from ..check import domain_conditions
from ..contracts import Budget,Goal
from ..data.templates import expression,template_seed
from ..errors import VerificationError
from ..measures import leaf_count
from ..search.native import available,from_raw_action,native_limits
from ..serialization import canonical_json,digest_json
from .checking import EndpointChecker,check_modular
from .store import GardenStore


def _initialize(): kernel.ws.set_threads(1)


def build_family(arguments):
    descriptor,budget_data,maximum,*optional=arguments
    options=optional[0] if optional else {}
    budget=Budget(**budget_data)
    try:
        if not available(): raise RuntimeError('compatible native runtime required')
        if descriptor.get('version')=='owned-coverage-garden/1':
            from .seeds import expression as sized_seed
            source=sized_seed(descriptor)
        else:
            source=expression(descriptor["template"],descriptor["seed"])
        kernel.validate(source,budget)
        initial_conditions=kernel.conditions(source,budget)
        session=kernel.ws._core.neural.Session()
        if options.get('policy','bfs')=='bfs':
            graph=session.graph(source,native_limits(budget),maximum)
        else:
            graph=session.graph(source,native_limits(budget),maximum,options['policy'])
        if graph["timing_dependent"]:
            return {"timing_observation":True,"descriptor":descriptor,"stop_reason":graph["stop_reason"],
                    "nodes":len(graph["nodes"]),"attempts":len(graph["attempts"])}
        checker=EndpointChecker(source,budget)
        nodes=[]
        for expr in graph["nodes"]:
            conditions=domain_conditions(source,expr,budget)
            identity=digest_json({"expression":kernel.digest(expr),"conditions":conditions,"schema":"garden-state/1"})
            nodes.append({"id":identity,"cbor":kernel.encode(expr),"conditions":conditions,
                          "cost":leaf_count(expr,budget),"form":int(kernel.form_satisfied(expr,Goal(required_form="common_denominator_factored"))),
                          "check":checker.check(expr)})
        edges={}
        for raw in graph["edges"]:
            action=from_raw_action(raw,budget,initial_conditions)
            source_id,target_id=nodes[raw["source_index"]]["id"],nodes[raw["target_index"]]["id"]
            edge_id=digest_json({"family":descriptor["id"],"source":source_id,"action":action.id,"target":target_id})
            modular=check_modular(graph["nodes"][raw["source_index"]],graph["nodes"][raw["target_index"]],edge_id,budget)
            edges.setdefault(edge_id,{"id":edge_id,"source":source_id,"target":target_id,"action":action.to_dict(),
                          "exact":True,"modular":modular,"seconds":raw["seconds"],"output_nodes":raw["output_nodes"]})
        attempts=[{"source":nodes[raw["source_index"]]["id"],"action":from_raw_action(raw,budget,initial_conditions).to_dict(),
                   "seconds":raw["seconds"],"status":raw["status"],"output_nodes":raw["output_nodes"]} for raw in graph["attempts"]]
        family={"id":descriptor["id"],"template":descriptor["template"],"split":descriptor["split"],
                "canonical":kernel.digest(kernel.canonical_rational(source)),"provenance":descriptor}
        teachers=[]
        if options.get('teachers'):
            from ..search.native import search
            from ..check import replay
            teacher_budget=replace(budget,max_actions=options.get('teacher_actions',512))
            for strategy in options['teachers']:
                result=search(source,budget=teacher_budget,strategy=strategy,session=session)
                document=result.to_dict()
                if replay(document)!=result.value:
                    raise VerificationError('teacher path did not replay')
                teachers.append({'strategy':strategy,'document':document,'replayed':True,
                                 'timing_dependent':result.stats.budget_limit=='wall_time' or result.stop_reason.startswith('verification_')})
        return {"family":family,"nodes":nodes,"edges":list(edges.values()),"attempts":attempts,"root":nodes[0]["id"],
                "complete":graph["complete"],"teachers":teachers}
    except Exception as error:
        return {"error":f"{type(error).__name__}: {error}","descriptor":descriptor}


def generate_garden(directory,*,families=5000,workers=8,maximum=64,seconds=3600,seed=20261023,progress=None,
                    seed_mode='legacy',policy='bfs',max_depth=8,max_actions=2048,max_candidates=16,max_subsets=64,
                    teachers=(),teacher_actions=512,excluded=()):
    if not 1<=workers<=8 or not 30<=maximum<=200 or families<1 or not 0<seconds<=3600:
        raise ValueError("invalid garden resource envelope")
    if not available(): raise RuntimeError("garden generation requires a compatible native runtime")
    if policy=='best_first':
        try: version=tuple(map(int,kernel.ws._core.neural.version().split('.')))
        except (AttributeError,ValueError): version=()
        if version<(0,1,5):raise RuntimeError('best-first gardens require native runtime 0.1.5 or newer')
    if seed_mode not in {'legacy','coverage_v2'} or policy not in {'bfs','best_first'} or any(s not in {'b2','b3','b4'} for s in teachers):
        raise ValueError('invalid garden seed/search policy')
    if type(teacher_actions) is not int or teacher_actions<1: raise ValueError('invalid teacher action budget')
    started=time.monotonic()
    budget=Budget(catalogue="v2",seconds=60,max_states=maximum,max_actions=max_actions,max_depth=max_depth,
                  max_candidates=max_candidates,max_subsets=max_subsets)
    options={'policy':policy,'teachers':tuple(teachers),'teacher_actions':teacher_actions}
    with GardenStore(directory) as store, multiprocessing.get_context("spawn").Pool(workers,initializer=_initialize) as pool:
        source_root=Path(__file__).resolve().parents[1]
        source_hashes={str(path.relative_to(source_root)):hashlib.sha256(path.read_bytes()).hexdigest()
                       for path in sorted(source_root.rglob('*.py'))}
        config=canonical_json({"schema":"garden-builder/1","seed":seed,"budget":asdict(budget),"maximum":maximum,
                               "kernel":kernel.provenance(),"source_sha256":source_hashes,
                               "seed_mode":seed_mode,"options":options,"excluded":sorted(excluded)})
        previous=store.db.execute("SELECT value FROM meta WHERE key='builder_config'").fetchone()
        if previous and previous[0]!=config: raise ValueError("resume configuration differs from the stored graph configuration")
        with store.db: store.db.execute("INSERT OR IGNORE INTO meta VALUES('builder_config',?)",(config,))
        initial=store.summary()
        if initial['quarantined']: raise VerificationError("quarantined families require investigation before resuming")
        # Existing jobs are immutable; resume recomputes only interrupted jobs.
        completed=store.summary()["families"]
        index=0
        while completed<families and time.monotonic()-started<seconds:
            descriptors=[]
            while len(descriptors)<workers*2:
                split="validation" if index%5==4 else "train"
                if seed_mode=='coverage_v2':
                    from .seeds import descriptor as sized_descriptor
                    # Separate counters cycle through every eligible template
                    # in each partition before revisiting a larger stratum.
                    slot=index//5 if split=='validation' else index-index//5
                    descriptor=sized_descriptor(slot,seed,split,excluded)
                else:
                    descriptor=template_seed(index,seed,split)
                index+=1
                if index>families*100: raise ValueError("garden admission attempt limit reached")
                if store.db.execute("SELECT 1 FROM jobs WHERE id=? AND status IN ('complete','rejected','quarantined','timing_observation')",(descriptor["id"],)).fetchone(): continue
                descriptors.append(descriptor)
                with store.db:
                    store.db.execute("INSERT OR REPLACE INTO jobs VALUES(?,?,?,NULL)",(descriptor["id"],canonical_json(descriptor),"running"))
            arguments=[(descriptor,asdict(budget),maximum,options) for descriptor in descriptors]
            try:
                results=pool.imap(build_family,arguments)
                for _ in arguments:
                    result=results.next(timeout=max(0,seconds-(time.monotonic()-started)))
                    if result.get("timing_observation"):
                        with store.db:
                            store.db.execute("UPDATE jobs SET status='timing_observation',error=? WHERE id=?",(canonical_json(result),result["descriptor"]["id"]))
                        continue
                    if "error" in result:
                        d=result["descriptor"]; store.quarantine(d["id"],d,result["error"])
                        raise VerificationError(f"family quarantined: {d['id']}: {result['error']}")
                    admitted=store.admit(result)
                    if not admitted:
                        with store.db:
                            store.db.execute("UPDATE jobs SET status='rejected' WHERE id=?",(result["family"]["id"],))
                    completed+=int(admitted)
                    if progress and (completed%10==0 or completed==families): progress(store.summary())
                    if completed>=families: break
            except multiprocessing.TimeoutError:
                pool.terminate()
                break
            store.db.execute("PRAGMA wal_checkpoint(PASSIVE)")
        # Prefetched work may remain when the requested family count or job
        # allowance is reached. Workers never write SQLite; these jobs can be
        # retried, and must not masquerade as an active writer after return.
        with store.db:
            store.db.execute("UPDATE jobs SET status='interrupted' WHERE status='running'")
        summary=store.summary()
        summary.update(schema="garden-generation/1",elapsed_seconds=time.monotonic()-started,
                       target_families=families,stop_reason="target_reached" if completed>=families else "job_time_limit",
                       graph_budget=asdict(budget),max_states_per_seed=maximum,worker_count=workers,
                       new_nodes=summary["nodes"]-initial["nodes"],
                       states_per_second=(summary["nodes"]-initial["nodes"])/max(1e-9,time.monotonic()-started))
        return summary
