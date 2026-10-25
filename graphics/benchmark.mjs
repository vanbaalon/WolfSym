// Local microbenchmark; not a release SLO or browser end-to-end latency claim.
import {createRequire} from 'node:module';
import {spawnSync} from 'node:child_process';
import os from 'node:os';
import {performance} from 'node:perf_hooks';
const require=createRequire(import.meta.url),{sample,validate}=require('./build/engine.cjs');
const generated=spawnSync('../.venv/bin/python',['-c',`from wolfsymb import symbol,sin\nfrom wolfsymb import viz\nx=symbol('x')\nprint(viz.plot(sin(x),x=(-10,10)).to_json())`],{encoding:'utf8'});
if(generated.status!==0)throw Error(generated.stderr);
const spec=JSON.parse(generated.stdout);validate(spec);
const timings=[];let last;
for(let n=0;n<120;n++){const t=performance.now();last=sample(spec.layers[0],spec.inputs[0].id,spec.domain,{});const elapsed=performance.now()-t;if(n>=20)timings.push(elapsed);}
timings.sort((a,b)=>a-b);
console.log(JSON.stringify({benchmark:'sin(x), [-10,10], adaptive1d-v1',node:process.version,os:`${os.platform()} ${os.release()} ${os.arch()}`,cpu:os.cpus()[0]?.model,warmup:20,runs:100,p50_ms:timings[49],p95_ms:timings[94],evaluations:last.evaluations,vertices:last.segments.reduce((n,s)=>n+s.length,0),unresolved:last.unresolved.length,scope:'Node sampler only; excludes startup, math layout, browser paint and export'},null,2));
