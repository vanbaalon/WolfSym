"""Isolated worker for multi-step planning and checking (one FLINT thread)."""
import json
import sys

from ..errors import VerificationError


def handle(request):
    from . import authored_multistep as A
    try:
        if request['mode'] == 'plan':
            return {'row': A.plan_case(request['family'], request['key'], request['seconds'])}
        if request['mode'] == 'check':
            return {'row': A.check_case(request['directory'], request['slot'], request['seconds'])}
        return {'error': 'unknown worker mode'}
    except VerificationError as error:
        return {'error': str(error), 'quarantine': True}
    except Exception as error:
        return {'error': f'{type(error).__name__}: {error}'[:500]}


if __name__ == '__main__':
    import resource
    request = json.load(sys.stdin)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    limit = int(request.get('seconds', 120))+30
    resource.setrlimit(resource.RLIMIT_CPU, (limit, limit))
    print(json.dumps(handle(request)))
