/** Optional local WASM for small unguarded real arithmetic DAGs. No user module bytes. */
import type {NumericProgram,Complex} from './numeric';
type Entry={run?:Function;inputs:string[];reason:string;hits:number;fallbacks:number;bytes:number};
const objects=new WeakMap<NumericProgram,Entry>(),modules=new Map<string,Entry>();
const u=(n:number):number[]=>{const b=[];do{let v=n&127;n>>>=7;if(n)v|=128;b.push(v);}while(n);return b;};
const vec=(a:number[][])=>[...u(a.length),...a.flat()],section=(id:number,b:number[])=>[id,...u(b.length),...b];
function prepare(p:NumericProgram):Entry{
 const cached=objects.get(p);if(cached)return cached;
 const key=JSON.stringify(p),known=modules.get(key);if(known){objects.set(p,known);return known;}
 const e:Entry={inputs:[],reason:'unsupported program; JavaScript interpreter',hits:0,fallbacks:0,bytes:0};
 objects.set(p,e);
 try{
  if(p.dtype!=='real'||p.guards.length||p.instructions.length>128||p.instructions.some(n=>!['number','input','add','mul','pow'].includes(n.op)))return e;
  if(p.instructions.some(n=>n.op==='pow'&&(!p.instructions[n.args![1]].value||!Number.isInteger(p.instructions[n.args![1]].value![0])||p.instructions[n.args![1]].value![0]<0||p.instructions[n.args![1]].value![0]>8)))return e;
  e.inputs=[...new Set(p.instructions.filter(n=>n.op==='input').map(n=>n.id!))];
  const n=e.inputs.length,count=p.instructions.length,body=[...vec([[...u(count),0x7c]])];
  p.instructions.forEach((node,i)=>{
   const get=(j:number)=>[0x20,...u(n+j)],a=node.args??[];
   if(node.op==='number'){const b=new Uint8Array(8);new DataView(b.buffer).setFloat64(0,node.value![0],true);body.push(0x44,...b);}
   else if(node.op==='input')body.push(0x20,...u(e.inputs.indexOf(node.id!)));
   else if(node.op==='pow'){
    const exponent=p.instructions[a[1]].value![0];
    if(!exponent){const b=new Uint8Array(8);new DataView(b.buffer).setFloat64(0,1,true);body.push(0x44,...b);}
    else{body.push(...get(a[0]));for(let j=1;j<exponent;j++)body.push(...get(a[0]),0xa2);}
   }else{body.push(...get(a[0]));for(let j=1;j<a.length;j++)body.push(...get(a[j]),node.op==='add'?0xa0:0xa2);}
   body.push(0x21,...u(n+i));
  });
  for(let i=0;i<count;i++)body.push(0x20,...u(n+i));body.push(0x0b);
  const type=[0x60,...u(n),...Array(n).fill(0x7c),...u(count),...Array(count).fill(0x7c)];
  const raw=new Uint8Array([0,97,115,109,1,0,0,0,...section(1,vec([type])),...section(3,vec([[0]])),...section(7,vec([[1,102,0,0]])),...section(10,vec([[...u(body.length),...body]]))]);
  const instance=new WebAssembly.Instance(new WebAssembly.Module(raw));e.run=instance.exports.f as Function;e.bytes=raw.length;e.reason='wasm real arithmetic';
 }catch{e.reason='WASM unavailable or blocked; JavaScript interpreter';}
 while(modules.size>=8)modules.delete(modules.keys().next().value!);modules.set(key,e);return e;
}
export function wasmExecute(p:NumericProgram,values:Record<string,number|Complex>):Complex[]|undefined{
 if(p.backend!=='wasm')return undefined;
 const e=prepare(p);if(!e.run){e.fallbacks++;return undefined;}
 const args=e.inputs.map(id=>values[id]);
 if(args.some(v=>typeof v!=='number'||!Number.isFinite(v))){e.fallbacks++;return undefined;}
 try{const result=e.run(...args),all=Array.isArray(result)?result:[result];
 if(all.some(v=>!Number.isFinite(v)||Math.abs(v)>1e100)){e.fallbacks++;return undefined;}
 e.hits++;return p.outputs.map(i=>[all[i],0]);
 }catch{e.fallbacks++;return undefined;}
}
export function numericBackend(p?:NumericProgram){if(!p)return undefined;const e=objects.get(p);return {requested:p.backend??'javascript',actual:e?.hits?(e.fallbacks?'mixed':'wasm'):'javascript',wasm_evaluations:e?.hits??0,fallback_evaluations:e?.fallbacks??0,reason:e?.reason??'JavaScript interpreter',module_bytes:e?.bytes??0,counter_scope:'cumulative for cached program'};}
