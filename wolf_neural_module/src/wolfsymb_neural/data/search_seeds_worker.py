"""Isolated worker for search-seed screening, recording and diagnostics (one FLINT thread)."""
import json
import sys

from ..errors import VerificationError


def handle(request):
    from . import search_seeds
    try:
        if request['mode'] == 'screen':
            return {'row': search_seeds.screen_case(request['family'], request['key'], request['seconds'])}
        if request['mode'] == 'record':
            return {'row': search_seeds.record_case(request['slot'], request['seconds'])}
        if request['mode'] == 'diagnose':
            return {'row': search_seeds.diagnose_case(request['slot'], request['seconds'])}
        return {'error': 'unknown worker mode'}
    except VerificationError as error:
        return {'error': str(error), 'quarantine': True}
    except Exception as error:
        return {'error': f'{type(error).__name__}: {error}'[:500]}


if __name__ == '__main__':
    import resource
    request = json.load(sys.stdin)
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    limit = int(request.get('seconds', 60))+20
    resource.setrlimit(resource.RLIMIT_CPU, (limit, limit))
    print(json.dumps(handle(request)))
