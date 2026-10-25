/** Bounded numerical continuation. No claims of enclosure, topology or completeness. */
import {execute, add, mul, div, type Complex, type NumericProgram} from './numeric';
import {branchNodes, type ComplexConfig, type ComplexState, type ComplexFunction} from './complex-model';
export const abs = (z: Complex) => Math.hypot(...z);
const sub = (a: Complex,b: Complex): Complex => [a[0]-b[0],a[1]-b[1]];
const scale = (a: Complex,t: number): Complex => [a[0]*t,a[1]*t];
const good = (z: Complex) => z.every(n => Number.isFinite(n) && Math.abs(n) < 1e100);
const tau = 2*Math.PI;
const delta = (a: number) => a - tau*Math.floor((a+Math.PI)/tau);
function principal(a: number,cut: number) {let b=cut+((a-cut)%tau+tau)%tau;if(Math.abs(b-cut)<1e-14)b+=tau;return b;}
export function pathRange(s:ComplexState,axis:0|1):Complex {const values=s.path.map(p=>p[axis]),lo=Math.min(...values),hi=Math.max(...values),pad=Math.max(.25,(hi-lo)*.15);return [lo-pad,hi+pad];}
export type Lift = {value: Complex; angles: number[]; sheets: number[]; bases: Complex[]; denominators: Complex[]};
export function nativeValue(p: NumericProgram,z: Complex,parameters: Record<string,number>,s: ComplexState,previous?: number[],withDenominators=false): Lift | null {
    const values = {...parameters,[p.variables[0].id]:z}, overrides = new Map<number,Complex>();
    const angles: number[]=[], sheets: number[]=[], bases: Complex[]=[];
    for (const [j,i] of branchNodes(p).entries()) {
        const n=p.instructions[i], base=execute({...p,outputs:[n.args![0]]},values,overrides)?.outputs[0];
        if(!base || abs(base)===0)return null;
        const raw=principal(Math.atan2(base[1],base[0]),s.cut_angle);
        const angle=previous ? previous[j]+delta(raw-previous[j]) : raw+tau*s.sheets[j];
        let v: Complex=[Math.log(abs(base)),angle];
        if(n.op==='pow') {
            const e=execute({...p,outputs:[n.args![1]]},values,overrides)?.outputs[0];if(!e)return null;
            const w=mul(e,v),r=Math.exp(w[0]);v=[r*Math.cos(w[1]),r*Math.sin(w[1])];
        }
        if(!good(v))return null;
        overrides.set(i,v);angles.push(angle);sheets.push(Math.round((angle-raw)/tau));bases.push(base);
    }
    const value=execute(p,values,overrides)?.outputs[0];
    const denominators:Complex[]=[];
    if(withDenominators){
        for(const g of p.guards.filter(g=>g.kind==='nonzero')){const d=execute({...p,outputs:[g.node]},values,overrides)?.outputs[0];if(!d)return null;denominators.push(d);}
        for(const n of p.instructions.filter(n=>n.op==='tan'||n.op==='tanh')){const a=execute({...p,outputs:[n.args![0]]},values,overrides)?.outputs[0];if(!a)return null;
            denominators.push(n.op==='tan'?[Math.cos(a[0])*Math.cosh(a[1]),-Math.sin(a[0])*Math.sinh(a[1])]:[Math.cosh(a[0])*Math.cos(a[1]),Math.sinh(a[0])*Math.sin(a[1])]);}
    }
    return value&&good(value)?{value,angles,sheets,bases,denominators}:null;
}

export type BranchRay = {point: Complex; direction: Complex; node: number};
/** Structurally affine arguments only; an arbitrary sampled curve is never called a cut ray. */
export function branchRays(f: ComplexFunction,s: ComplexState,parameters: Record<string,number>): BranchRay[] {
    if(f.kind!=='native')return f.letters.filter((a,i,all)=>all.findIndex(b=>abs(sub(a,b))<1e-12)===i).map((a,i)=>({point:a,direction:[0,0],node:i}));
    const p=f.program, v=p.variables[0].id, cache=new Map<number,[Complex,Complex]|null>();
    function affine(i: number): [Complex,Complex]|null {
        if(cache.has(i))return cache.get(i)!;
        const n=p.instructions[i],args=n.args??[];let r: [Complex,Complex]|null=null;
        if(n.op==='number')r=[[0,0],n.value!];
        else if(n.op==='input')r=n.id===v?[[1,0],[0,0]]:[[0,0],[parameters[n.id!],0]];
        else if(n.op==='add') {r=[[0,0],[0,0]];for(const j of args){const q=affine(j);if(!q){r=null;break;}r=[add(r[0],q[0]),add(r[1],q[1])];}}
        else if(n.op==='mul') {r=[[0,0],[1,0]];for(const j of args){const q=affine(j);if(!q||abs(r[0])*abs(q[0])>0){r=null;break;}r=[add(mul(r[0],q[1]),mul(r[1],q[0])),mul(r[1],q[1])];}}
        cache.set(i,r);return r;
    }
    const refs=[...branchNodes(p).map(i=>({argument:p.instructions[i].args![0],node:i,cut:true})),...p.guards.filter(g=>g.kind==='nonzero').map(g=>({argument:g.node,node:g.owner??g.node,cut:false}))];
    return refs.flatMap(ref=>{const a=affine(ref.argument);if(!a||abs(a[0])===0)return [];
        return [{point:scale(div(a[1],a[0]),-1),direction:ref.cut?div([Math.cos(s.cut_angle),Math.sin(s.cut_angle)],a[0]):[0,0] as Complex,node:ref.node}];});
}
export function segmentDistance(p: Complex,a: Complex,b: Complex) {
    const d=sub(b,a),len=abs(d)**2,t=len?Math.max(0,Math.min(1,((p[0]-a[0])*d[0]+(p[1]-a[1])*d[1])/len)):0;
    return abs(sub(p,add(a,scale(d,t))));
}
export type PathSample = {z: Complex; value: Complex; t: number; angles: number[]; sheets: number[]; system?: Complex[]};
export type Continuation = {samples: PathSample[]; status: string; steps: number; error: number;
    net_sheets: number[]; endpoint_delta: Complex|null; closed: boolean; method: string};
const pathCache=new Map<string,Continuation>();
export function continuePath(c: ComplexConfig,s: ComplexState,parameters: Record<string,number>={}): Continuation {
    const key=JSON.stringify([c.function,s.path,s.closed,s.sheets,s.cut_angle,parameters,c.clearance,c.tolerance,c.max_steps]);
    const cached=pathCache.get(key);if(cached)return cached;
    const f=c.function,points=s.closed?[...s.path,s.path[0]]:s.path;
    const lengths=points.slice(1).map((p,i)=>abs(sub(p,points[i]))),total=lengths.reduce((a,b)=>a+b,0);
    const samples: PathSample[]=[],r: Continuation={samples,status:'complete',steps:0,error:0,net_sheets:[],endpoint_delta:null,closed:s.closed,method:f.kind==='native'?'phase-unwrapped log/power DAG':'adaptive step-doubled RK4 on GPL suffix system'};
    let angles: number[]|undefined,ys=f.kind==='gpl'?structuredClone(f.initial):[],travel=0;
    const rays=branchRays(f,s,parameters);
    function append(z:Complex,t:number) {
        if(f.kind==='native') {
            const v=nativeValue(f.program,z,parameters,s,angles,true);if(!v){r.status='invalid value or singularity';return false;}
            if(v.bases.some(b=>abs(b)<c.clearance)){r.status='branch clearance';return false;}
            if(v.denominators.some(b=>abs(b)<c.clearance)){r.status='pole clearance';return false;}
            angles=v.angles;samples.push({z,value:v.value,t,angles:v.angles,sheets:v.sheets});
        } else samples.push({z,value:scale(ys[0],f.factor),t,angles:[],sheets:[],system:structuredClone(ys)});
        return true;
    }
    function derivative(z:Complex,y:Complex[]) {return y.map((_,i)=>div(y[i+1]??[1,0],sub(z,(f as Extract<ComplexFunction,{kind:'gpl'}>).letters[i])));}
    function rk(z:Complex,y:Complex[],dz:Complex) {
        const k1=derivative(z,y).map(v=>mul(v,dz));
        const k2=derivative(add(z,scale(dz,.5)),y.map((v,i)=>add(v,scale(k1[i],.5)))).map(v=>mul(v,dz));
        const k3=derivative(add(z,scale(dz,.5)),y.map((v,i)=>add(v,scale(k2[i],.5)))).map(v=>mul(v,dz));
        const k4=derivative(add(z,dz),y.map((v,i)=>add(v,k3[i]))).map(v=>mul(v,dz));
        return y.map((v,i)=>add(v,scale(add(add(k1[i],scale(k2[i],2)),add(scale(k3[i],2),k4[i])),1/6)));
    }
    function step(a:Complex,b:Complex,t:number,depth=0):boolean {
        if(r.steps>=c.max_steps || samples.length>=4096){r.status='step budget exhausted';return false;}
        r.steps++;
        const dz=sub(b,a),mid=add(a,scale(dz,.5));
        if(f.kind==='gpl') {
            const full=rk(a,ys,dz),half=rk(a,ys,scale(dz,.5)),fine=rk(mid,half,scale(dz,.5));
            const error=Math.max(...fine.map((v,i)=>abs(sub(v,full[i]))/15));
            if(!fine.every(good)||error>c.tolerance*(1+Math.max(...fine.map(abs)))) {
                if(depth>=12){r.status='integration underresolved';return false;}
                const prev=samples.at(-1)?.t??0;
                return step(a,mid,(prev+t)/2,depth+1)&&step(mid,b,t,depth+1);
            }
            r.error+=error;ys=fine;
        } else {
            const v=nativeValue(f.program,b,parameters,s,angles,true);
            const m=nativeValue(f.program,mid,parameters,s,angles,true);
            if(!v||!m){r.status='invalid value or singularity';return false;}
            const start=nativeValue(f.program,a,parameters,s,angles,true);if(!start){r.status='invalid starting value';return false;}
            const tooFar=v.angles.some((angle,j)=>Math.abs(angle-angles![j])>Math.PI/3 || Math.abs(m.angles[j]-angles![j])>Math.PI/3 || segmentDistance([0,0],start.bases[j],v.bases[j])<c.clearance)||v.denominators.some((d,j)=>segmentDistance([0,0],start.denominators[j],m.denominators[j])<c.clearance||segmentDistance([0,0],m.denominators[j],d)<c.clearance);
            if(tooFar){if(depth>=12){r.status='phase/pole underresolved or singularity clearance';return false;}const prev=samples.at(-1)?.t??0;return step(a,mid,(prev+t)/2,depth+1)&&step(mid,b,t,depth+1);}
        }
        return append(b,t);
    }
    if(!append(points[0],0))return r;
    outer: for(let i=1;i<points.length;i++) {
        if(rays.some(ray=>segmentDistance(ray.point,points[i-1],points[i])<c.clearance)){r.status='path intersects singularity clearance';break;}
        const n=Math.max(8,Math.ceil(lengths[i-1]/.05));
        if(n>c.max_steps){r.status='step budget exhausted';break;}
        for(let j=1;j<=n;j++){const a=add(points[i-1],scale(sub(points[i],points[i-1]),(j-1)/n)),b=add(points[i-1],scale(sub(points[i],points[i-1]),j/n));if(!step(a,b,total?(travel+lengths[i-1]*j/n)/total:1))break outer;}
        travel+=lengths[i-1];
    }
    if(samples.length){const a=samples[0],b=samples.at(-1)!;r.net_sheets=b.sheets.map((v,i)=>v-a.sheets[i]);r.endpoint_delta=sub(b.value,a.value);}
    if(pathCache.size>=6)pathCache.delete(pathCache.keys().next().value!);pathCache.set(key,r);return r;
}

export type SingularityEstimate = {position: Complex; order: number; residual: number; box: number[]};
export type ZeroScan = {features: SingularityEstimate[]; unresolved: number[][]; evaluations: number; budget_exhausted: boolean; trust: string};
const scanCache=new Map<string,ZeroScan>();
export function scanZeros(c:ComplexConfig,s:ComplexState,domain:Complex,yrange:Complex,parameters:Record<string,number>):ZeroScan {
    const key=JSON.stringify([c.function,s.sheets,s.cut_angle,domain,yrange,parameters,c.scan_resolution]);const old=scanCache.get(key);if(old)return old;
    const out:ZeroScan={features:[],unresolved:[],evaluations:0,budget_exhausted:false,trust:'numerical net-order candidates; not a certificate or complete root inventory'};
    if(c.function.kind!=='native')return out;const p=c.function.program;
    const value=(z:Complex)=>{if(out.evaluations>=30000){out.budget_exhausted=true;return null;}out.evaluations++;return nativeValue(p,z,parameters,s)?.value??null;};
    const cell=(box:number[],depth:number)=>{
        if(out.evaluations>=30000){out.budget_exhausted=true;if(out.unresolved.length<128)out.unresolved.push(box);return;}
        const [x0,x1,y0,y1]=box,corners:Complex[]=[[x0,y0],[x1,y0],[x1,y1],[x0,y1]],orders=[];
        let stable=false;
        for(const n of [4,8,16,32,64]){let sum=0,previous:Complex|null=null,first:Complex|null=null,ok=true;
            for(let edge=0;edge<4;edge++)for(let j=0;j<n;j++){const a=corners[edge],b=corners[(edge+1)%4],z=add(a,scale(sub(b,a),j/n)),w=value(z);if(!w||abs(w)<1e-12){ok=false;continue;}if(!first)first=w;if(previous){const d=delta(Math.atan2(w[1],w[0])-Math.atan2(previous[1],previous[0]));if(Math.abs(d)>Math.PI*.6)ok=false;sum+=d;}previous=w;}
            if(!ok||!previous||!first){orders.length=0;continue;}
            const closing=delta(Math.atan2(first[1],first[0])-Math.atan2(previous[1],previous[0]));if(Math.abs(closing)>Math.PI*.6){orders.length=0;continue;}
            sum+=closing;orders.push(Math.round(sum/tau));if(orders.length>=2&&orders.at(-1)===orders.at(-2)){stable=true;break;}}
        if(!stable){out.unresolved.push(box);return;}const order=orders.at(-1)!;if(!order)return;
        if(branchNodes(p).length) {
            // Do not apply the argument principle across a selected branch seam.
            const branches=branchNodes(p);let seam=false;
            for(const node of branches){let last:number|undefined;for(const z of [...corners,corners[0]]){const v=execute({...p,outputs:[p.instructions[node].args![0]]},{...parameters,[p.variables[0].id]:z})?.outputs[0];if(!v){seam=true;break;}const a=principal(Math.atan2(v[1],v[0]),s.cut_angle);if(last!==undefined&&Math.abs(a-last)>Math.PI)seam=true;last=a;}}
            if(seam){out.unresolved.push(box);return;}
        }
        if(depth<3){const xm=(x0+x1)/2,ym=(y0+y1)/2;for(const b of [[x0,xm,y0,ym],[xm,x1,y0,ym],[xm,x1,ym,y1],[x0,xm,ym,y1]])cell(b,depth+1);return;}
        let z:Complex=[(x0+x1)/2,(y0+y1)/2],residual=Infinity;
        const target=(z:Complex)=>{const v=value(z);return v?(order>0?v:div([1,0],v)):null;};
        for(let i=0;i<20;i++){const w=target(z);if(!w)break;residual=abs(w);if(residual<1e-8)break;const h=Math.max(1,abs(z))*1e-6,a=target(add(z,[h,0])),b=target(add(z,[-h,0]));if(!a||!b)break;const derivative=scale(sub(a,b),1/(2*h));if(abs(derivative)<1e-14)break;const next=sub(z,div(w,derivative));if(!good(next)||next[0]<x0||next[0]>x1||next[1]<y0||next[1]>y1)break;z=next;}
        if(residual<1e-6&&!out.features.some(f=>abs(sub(z,f.position))<Math.max(x1-x0,y1-y0)*.5))out.features.push({position:z,order,residual,box});else out.unresolved.push(box);
    };
    const n=c.scan_resolution;
    for(let j=0;j<n;j++)for(let i=0;i<n;i++)cell([domain[0]+(domain[1]-domain[0])*i/n,domain[0]+(domain[1]-domain[0])*(i+1)/n,yrange[0]+(yrange[1]-yrange[0])*j/n,yrange[0]+(yrange[1]-yrange[0])*(j+1)/n],0);
    out.unresolved=out.unresolved.slice(0,128);if(scanCache.size>=4)scanCache.delete(scanCache.keys().next().value!);scanCache.set(key,out);return out;
}
