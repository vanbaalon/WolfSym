/** Immutable algebra records. Checker status is an exported record, not a browser proof. */
import type {Spec} from './engine';
export type AlgebraSource={format:'wolfsymb-cbor/1'|'wolfsymb-tensor/1';payload:string;payload_hash:string;expression_hash:string;context_hash:string;latex:string};
export type Port={id:string;slot:number;index:string;space:string;space_label:string;variance:'up'|'down';binding:string|null};
export type AlgebraNode={id:string;kind:string;label:string;latex:string;ports:Port[];metadata:Record<string,any>};
export type AlgebraEdge={id:string;source:string;target:string;source_port:string|null;target_port:string|null;kind:'argument'|'contraction'|'free';slot:number;binding:string|null;label:string;metadata:Record<string,any>};
export type AlgebraGraph={id:string;kind:'expression'|'tensor';source:AlgebraSource;nodes:AlgebraNode[];edges:AlgebraEdge[];roots:string[];summary:Record<string,any>};
export type AlgebraStep={id:string;rule:string;before:string;after:string;check:{status:'checked'|'replayed'|'rejected'|'unverified';checker:string|null;message:string};evidence:any;elapsed_ms:number|null;conditions:string[]};
export type AlgebraState={frame:number;selected:{graph:string;node:string}|null;collapsed:Record<string,string[]>;view:'graph'|'timeline'};
export type AlgebraConfig={version:1;kind:'expression'|'tensor'|'rewrite'|'proof'|'strategy';graphs:AlgebraGraph[];frames:{id:string;label:string;graphs:string[];step:number|null}[];steps:AlgebraStep[];initial:AlgebraState;trust:string};
const object=(v:any)=>!!v&&typeof v==='object'&&!Array.isArray(v);
const fail=():never=>{throw Error('Malformed or unsupported algebra diagram');};
const text=(s:any,n=4096)=>typeof s==='string'&&s.length<=n;
const integer=(n:any,a:number,b:number)=>Number.isInteger(n)&&n>=a&&n<=b;
function bounded(v:any,d=0):void{if(d>16)fail();if(v===null||typeof v==='boolean')return;if(typeof v==='string'){if(!text(v,262144))fail();return;}if(typeof v==='number'){if(!Number.isFinite(v)||Math.abs(v)>1e100)fail();return;}if(Array.isArray(v)){if(v.length>8192)fail();v.forEach(x=>bounded(x,d+1));return;}if(v&&typeof v==='object'){if(Object.keys(v).length>512)fail();for(const [k,x] of Object.entries(v)){if(!text(k,128))fail();bounded(x,d+1);}return;}fail();}
export function validateAlgebraState(c:AlgebraConfig,s:any):asserts s is AlgebraState{
 if(!s||Object.keys(s).sort().join(',')!=='collapsed,frame,selected,view'||!integer(s.frame,0,c.frames.length-1)||!['graph','timeline'].includes(s.view)||s.view==='timeline'&&!c.steps.length||!s.collapsed||Array.isArray(s.collapsed)||Object.keys(s.collapsed).length>65)fail();
 const graphs=new Map(c.graphs.map(g=>[g.id,g]));
 for(const [gid,ids] of Object.entries(s.collapsed)){const g=graphs.get(gid);if(!g||!Array.isArray(ids)||ids.length>256||new Set(ids).size!==ids.length||ids.some(id=>!g.nodes.some(n=>n.id===id)))fail();}
 if(s.selected!==null&&(!s.selected||Object.keys(s.selected).sort().join(',')!=='graph,node'||!graphs.get(s.selected.graph)?.nodes.some(n=>n.id===s.selected.node)))fail();
}
export function validateAlgebra(spec:Spec){
 const c=spec.algebra!;
 if(spec.schema!=='wolfsymb.visual/2'||spec.complex_analysis||spec.three||spec.layers.length||spec.width<640||spec.height<420||!c||Object.keys(c).sort().join(',')!=='frames,graphs,initial,kind,steps,trust,version'||c.version!==1||!['expression','tensor','rewrite','proof','strategy'].includes(c.kind)||!Array.isArray(c.graphs)||!integer(c.graphs.length,1,65)||!Array.isArray(c.frames)||!integer(c.frames.length,1,65)||!Array.isArray(c.steps)||c.steps.length>64||!text(c.trust))fail();
 bounded(c);
 const graphs=new Map(c.graphs.map(g=>[g.id,g]));if(graphs.size!==c.graphs.length||c.graphs.reduce((n,g)=>n+g.nodes.length,0)>2048||c.graphs.reduce((n,g)=>n+g.edges.length,0)>8192)fail();
 for(const g of c.graphs){
  const s=g.source;if(!object(g.summary)||!text(g.id,128)||['__proto__','constructor','prototype'].includes(g.id)||!['expression','tensor'].includes(g.kind)||!s||Object.keys(s).sort().join(',')!=='context_hash,expression_hash,format,latex,payload,payload_hash'||!['wolfsymb-cbor/1','wolfsymb-tensor/1'].includes(s.format)||!text(s.payload,262144)||!text(s.latex,16384)||!['payload_hash','expression_hash','context_hash'].every(k=>text((s as any)[k],128))||!Array.isArray(g.nodes)||!integer(g.nodes.length,1,256)||!Array.isArray(g.edges)||g.edges.length>1024)fail();
  const nodes=new Map(g.nodes.map(n=>[n.id,n]));if(nodes.size!==g.nodes.length||!Array.isArray(g.roots)||!g.roots.length||g.roots.some(id=>!nodes.has(id)))fail();
  const ports=new Map<string,Map<string,Port>>();
  for(const n of g.nodes){if(!object(n.metadata)||!text(n.id,128)||!text(n.kind,128)||!text(n.label)||!text(n.latex,16384)||!Array.isArray(n.ports)||n.ports.length>16)fail();ports.set(n.id,new Map(n.ports.map(p=>[p.id,p])));if(ports.get(n.id)!.size!==n.ports.length)fail();
   if(n.metadata.formula!==undefined&&!text(n.metadata.formula,16384))fail();if(g.kind==='tensor'&&(!integer(n.metadata.term,0,15)||!integer(n.metadata.factor,-1,63)))fail();
   n.ports.forEach((p,i)=>{if(p.slot!==i||!['id','index','space','space_label'].every(k=>text((p as any)[k],256))||!['up','down'].includes(p.variance)||p.binding!==null&&!text(p.binding,128))fail();});}
  const seen=new Set<string>(),adj=new Map(g.nodes.map(n=>[n.id,[] as string[]]));
  for(const e of g.edges){if(!text(e.id,128)||seen.has(e.id)||!nodes.has(e.source)||!nodes.has(e.target)||!['argument','contraction','free'].includes(e.kind)||!text(e.label)||e.source_port!==null&&!ports.get(e.source)!.has(e.source_port)||e.target_port!==null&&!ports.get(e.target)!.has(e.target_port))fail();seen.add(e.id);
   if(e.kind==='argument'){if(!integer(e.slot,0,255))fail();adj.get(e.source)!.push(e.target);}
   else if(e.kind==='contraction'){const a=ports.get(e.source)!.get(e.source_port!),b=ports.get(e.target)!.get(e.target_port!);if(!a||!b||!e.binding||a.binding!==e.binding||b.binding!==e.binding||a.variance===b.variance)fail();}}
  const active=new Set<string>(),done=new Set<string>();function visit(id:string,depth=0){if(active.has(id)||depth>48)fail();if(done.has(id))return;active.add(id);adj.get(id)!.forEach(child=>visit(child,depth+1));active.delete(id);done.add(id);}g.nodes.forEach(n=>visit(n.id));
 }
 c.steps.forEach((s,i)=>{if(s.id!==`step:${i}`||!graphs.has(s.before)||!graphs.has(s.after)||!s.check||!['checked','replayed','rejected','unverified'].includes(s.check.status)||s.check.status==='checked'&&s.check.checker!=='wolfsymb.tensor.check_certificate'||!text(s.rule,256)||!text(s.check.message)||!Array.isArray(s.conditions)||!s.conditions.every(t=>text(t,16384))||s.elapsed_ms!==null&&(!Number.isFinite(s.elapsed_ms)||s.elapsed_ms<0))fail();});
 const ids=new Set<string>();for(const f of c.frames){if(!text(f.id,128)||ids.has(f.id)||!text(f.label,256)||!Array.isArray(f.graphs)||!integer(f.graphs.length,1,2)||f.graphs.some(id=>!graphs.has(id))||f.step!==null&&!integer(f.step,0,c.steps.length-1))fail();ids.add(f.id);}validateAlgebraState(c,c.initial);
}
