"""One bounded parser subprocess. Receives data on stdin; never executes it."""
import base64
import json
import resource
import sys


def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    resource.setrlimit(resource.RLIMIT_CPU,(3,3))
    from .real import _candidate
    request=json.loads(sys.stdin.buffer.read((12<<20)+1))
    try:
        raw=base64.b64decode(request['raw'],validate=True)
        if len(raw)>8<<20: raise ValueError('source exceeds byte limit')
        result={'row':_candidate(raw,request['record'])}
    except Exception as error:
        result={'error':type(error).__name__}
    sys.stdout.write(json.dumps(result,allow_nan=False))


if __name__=='__main__': main()
