"""Isolated worker for authored-extra sizing and checking (one FLINT thread)."""
import json
import sys

from ..errors import VerificationError


def handle(request):
    from . import authored_extra
    try:
        if request['mode'] == 'size':
            return {'row': authored_extra.size_case(request['family'], request['key'], request['seconds'])}
        if request['mode'] == 'check':
            return {'row': authored_extra.check_case(request['family'], request['key'], request['seconds'])}
        return {'error': 'unknown worker mode'}
    except VerificationError as error:
        return {'error': str(error), 'quarantine': True}
    except Exception as error:
        return {'error': f'{type(error).__name__}: {error}'[:500], 'retry_same_slot': True}


if __name__ == '__main__':
    import resource
    request = json.load(sys.stdin)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    limit = int(request.get('seconds', 60))+20
    resource.setrlimit(resource.RLIMIT_CPU, (limit, limit))
    print(json.dumps(handle(request)))
