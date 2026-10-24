"""Graph-limited continuation targets; missing continuations stay unresolved."""
import heapq
import json
import math
from dataclasses import asdict

from ..contracts import Goal
from ..serialization import canonical_json,digest_json


def label_family(store,family,goal=None,work_penalty=0.01,temperature=0.05):
    goal=goal or Goal()
    if store.summary()['quarantined']: raise ValueError("quarantined garden cannot supply supervision")
    if goal.required_form is not None and any(json.loads(r[0]).get('form_status')=='not_evaluated' for r in store.db.execute('SELECT check_json FROM nodes WHERE id IN (SELECT source FROM edges WHERE family=? UNION SELECT target FROM edges WHERE family=?)',(family,family))):
        raise ValueError('hard-form labels require evaluated form metadata')
    if goal.measure!='leaf_count': raise ValueError("garden labels currently support leaf_count only")
    if not math.isfinite(work_penalty) or work_penalty<0 or not math.isfinite(temperature) or temperature<=0:
        raise ValueError("invalid label configuration")
    rows=list(store.db.execute("SELECT source,target,action FROM edges WHERE family=? ORDER BY id",(family,)))
    nodes={node for source,target,_ in rows for node in (source,target)}
    seed=store.db.execute("SELECT root FROM seeds WHERE family=?",(family,)).fetchone()
    if not seed: raise ValueError("unknown family")
    nodes.add(seed[0])
    info={node:store.db.execute("SELECT cost,form FROM nodes WHERE id=?",(node,)).fetchone() for node in nodes}
    reverse,forward={},{}
    for source,target,action in rows:
        reverse.setdefault(target,[]).append(source)
        forward.setdefault(source,[]).append((target,action))
    config={**asdict(goal),"work_penalty":work_penalty,"temperature":temperature,"label_version":"graph-q/1"}
    goal_id=digest_json(config)
    with store.db:
        store.db.execute("INSERT OR IGNORE INTO goals VALUES(?,?)",(goal_id,canonical_json(config)))
        for source in sorted(nodes):
            scale=max(1,info[source][0]); distance={}; queue=[]
            for node,(cost,form) in info.items():
                if goal.required_form is None or form:
                    value=cost/scale; distance[node]=value; heapq.heappush(queue,(value,node))
            while queue:
                value,node=heapq.heappop(queue)
                if value!=distance[node]: continue
                for parent in reverse.get(node,[]):
                    candidate=value+work_penalty
                    if candidate<distance.get(parent,float("inf")):
                        distance[parent]=candidate; heapq.heappush(queue,(candidate,parent))
            query=digest_json({"family":family,"source":source,"goal":goal_id})
            store.db.execute("INSERT OR IGNORE INTO queries VALUES(?,?,?,?)",(query,family,source,goal_id))
            values=[(action,work_penalty+distance[target] if target in distance else None)
                    for target,action in forward.get(source,[])]
            finite=[q for _,q in values if q is not None]
            minimum=min(finite) if finite else 0
            weights=[math.exp(-(q-minimum)/temperature) if q is not None else 0 for _,q in values]
            normalization=sum(weights)
            for (action,q),weight in zip(values,weights):
                store.db.execute("INSERT OR REPLACE INTO labels VALUES(?,?,?,?,?)",(query,action,q,weight/normalization if normalization else None,"best_known" if q is not None else "unresolved"))
    return {"family":family,"queries":len(nodes),"goal":goal_id,"optimality":"graph_limited_only"}
