"""Process-local evidence handoff, never a serialized verification authority."""
from dataclasses import asdict, dataclass
import hashlib
import json
import time
from weakref import WeakKeyDictionary

from ..contracts import CHECKER_VERSION
from ..errors import ResourceLimit, VerificationError
from ..serialization import digest_json

_issued = WeakKeyDictionary()


@dataclass(frozen=True, eq=False)
class CheckedIncumbent:
    payload: str

    def document(self, source, budget, goal, *, deadline, source_conditions):
        binding = _issued.get(self)
        if binding is None:
            raise VerificationError('unissued checked incumbent')
        original, limits, expected_goal, guards, expires, payload_hash = binding
        resources = lambda b: {k:v for k,v in asdict(b).items() if k!='seconds'}
        if (source != original or source.context != original.context or resources(budget)!=resources(limits)
                or limits.seconds>budget.seconds or goal!=expected_goal
                or digest_json(source_conditions)!=guards
                or hashlib.sha256(self.payload.encode()).hexdigest()!=payload_hash):
            raise VerificationError('checked incumbent binding differs')
        if time.monotonic() >= min(expires, deadline):
            raise ResourceLimit('late checked incumbent')
        return json.loads(self.payload)


def _issue(result, source, budget, goal, conditions, expires):
    # Only the native wrapper calls this after its own verifier and cost check.
    # A caller-created object, copied dataclass or JSON flag is never registered.
    if (not result.check.accepted or result.check.checker_version!=CHECKER_VERSION
            or result.check.independent not in ('passed','identity')
            or result.check.independent=='passed' and result.check.samples<8):
        raise VerificationError('checked incumbent requires independent evidence')
    payload=json.dumps(result.to_dict(),allow_nan=False,separators=(',',':'))
    record=CheckedIncumbent(payload)
    _issued[record]=(source,budget,goal,digest_json(conditions),expires,hashlib.sha256(payload.encode()).hexdigest())
    return record
