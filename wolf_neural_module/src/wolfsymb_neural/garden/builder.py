"""Native graph generation, independent admission, resumable ordered commits."""
import multiprocessing
import hashlib
import time
from dataclasses import asdict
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
    descriptor,budget_data,maximum=arguments
    budget=Budget(**budget_data)
    try:
        if not available(): raise RuntimeError('compatible native runtime required')
        source=expression(descriptor["template"],descriptor["seed"])
        kernel.validate(source,budget)
        initial_conditions=kernel.conditions(source,budget)
        session=kernel.ws._core.neural.Session()
        graph=session.graph(source,native_limits(budget),maximum)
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
        edges=[]
        for raw in graph["edges"]:
            action=from_raw_action(raw,budget,initial_conditions)
            source_id,target_id=nodes[raw["source_index"]]["id"],nodes[raw["target_index"]]["id"]
            edge_id=digest_json({"family":descriptor["id"],"source":source_id,"action":action.id,"target":target_id})
            modular=check_modular(graph["nodes"][raw["source_index"]],graph["nodes"][raw["target_index"]],edge_id,budget)
            edges.append({"id":edge_id,"source":source_id,"target":target_id,"action":action.to_dict(),
                          "exact":True,"modular":modular,"seconds":raw["seconds"],"output_nodes":raw["output_nodes"]})
        attempts=[{"source":nodes[raw["source_index"]]["id"],"action":from_raw_action(raw,budget,initial_conditions).to_dict(),
                   "seconds":raw["seconds"],"status":raw["status"],"output_nodes":raw["output_nodes"]} for raw in graph["attempts"]]
        family={"id":descriptor["id"],"template":descriptor["template"],"split":descriptor["split"],
                "canonical":kernel.digest(kernel.canonical_rational(source)),"provenance":descriptor}
        return {"family":family,"nodes":nodes,"edges":edges,"attempts":attempts,"root":nodes[0]["id"],"complete":graph["complete"]}
    except Exception as error:
        return {"error":f"{type(error).__name__}: {error}","descriptor":descriptor}


def generate_garden(directory,*,families=5000,workers=8,maximum=64,seconds=3600,seed=20261023,progress=None):
    if not 1<=workers<=8 or not 30<=maximum<=200 or families<1 or not 0<seconds<=3600:
        raise ValueError("invalid garden resource envelope")
    if not available(): raise RuntimeError("garden generation requires a compatible native runtime")
    started=time.monotonic()
    budget=Budget(catalogue="v2",seconds=60,max_states=maximum,max_actions=2048,max_depth=8,max_candidates=16,max_subsets=64)
    with GardenStore(directory) as store, multiprocessing.get_context("spawn").Pool(workers,initializer=_initialize) as pool:
        source_root=Path(__file__).resolve().parents[1]
        source_hashes={str(path.relative_to(source_root)):hashlib.sha256(path.read_bytes()).hexdigest()
                       for path in sorted(source_root.rglob('*.py'))}
        config=canonical_json({"schema":"garden-builder/1","seed":seed,"budget":asdict(budget),"maximum":maximum,
                               "kernel":kernel.provenance(),"source_sha256":source_hashes})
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
                descriptor=template_seed(index,seed,split)
                index+=1
                if index>families*100: raise ValueError("garden admission attempt limit reached")
                if store.db.execute("SELECT 1 FROM jobs WHERE id=? AND status IN ('complete','rejected','quarantined','timing_observation')",(descriptor["id"],)).fetchone(): continue
                descriptors.append(descriptor)
                with store.db:
                    store.db.execute("INSERT OR REPLACE INTO jobs VALUES(?,?,?,NULL)",(descriptor["id"],canonical_json(descriptor),"running"))
            arguments=[(descriptor,asdict(budget),maximum) for descriptor in descriptors]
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
        summary=store.summary()
        summary.update(schema="garden-generation/1",elapsed_seconds=time.monotonic()-started,
                       target_families=families,stop_reason="target_reached" if completed>=families else "job_time_limit",
                       graph_budget=asdict(budget),max_states_per_seed=maximum,worker_count=workers,
                       new_nodes=summary["nodes"]-initial["nodes"],
                       states_per_second=(summary["nodes"]-initial["nodes"])/max(1e-9,time.monotonic()-started))
        return summary
