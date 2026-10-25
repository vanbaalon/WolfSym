import * as T from 'three';
import {riemannVisibility} from './riemann-visibility';
import {clipLinePlanes3} from './three-clipping';
/** Bounded sampled graphs of complex continuation sheets. Heights are genuine values. */
import type {Spec,ViewState} from './engine';
import {nativeValue,branchRays,continuePath,segmentDistance,abs,type Lift,type PathSample} from './complex-analysis';
import {branchNodes,defaultRiemann} from './complex-model';
import {add,mul,div,execute,type Complex} from './numeric';
import {DEFAULT_LIGHTS,type Bounds3,type Vec3} from './three-model';
import type {Data3,Geometry3} from './three-geometry';
import {makeScene3,disposeScene3,camera3,viewport3,labels3,project3} from './three-scene';
import {vectorBody3} from './three-render';
import {escape} from './math';
export type RiemannData={key:string;data:Data3;mode:string;patches:number;turns:number|null;aliases:number[][][]};
export type RiemannPayload={geometry:RiemannData;spec:Spec;state:ViewState;marker:Vec3|null};
const cache=new Map<string,RiemannData>(),vectors=new Map<string,{body:string;visibility:ReturnType<typeof riemannVisibility>}>();
const tau=2*Math.PI,sub=(a:Complex,b:Complex):Complex=>[a[0]-b[0],a[1]-b[1]],scale=(a:Complex,t:number):Complex=>[a[0]*t,a[1]*t];
export function riemannHeight(w:Complex,component:string){return component==='re'?w[0]:component==='abs'?abs(w):w[1];}
const valid=(p:Vec3)=>p.every(v=>Number.isFinite(v)&&Math.abs(v)<1e6);
const phase=(w:Complex)=>`hsl(${((Math.atan2(w[1],w[0])/tau+1)%1)*360},55%,57%)`;
function object(id:string,kind:Geometry3['kind'],positions:number[],indices:number[]=[],width=2.5):Geometry3{return {id,kind,name:id,label:'',style:{color:'#c54b2b',opacity:1,width,size:8,wireframe:false},positions,indices,element_ids:[],metadata:{},quality:'numerical samples'};}
export function gplTaylor(sample:PathSample,letters:Complex[],factor:number,offset:Complex):Complex|null {
    if(!sample.system)return null;
    const d=sub(sample.z,letters[0]);if(abs(d)<1e-12)return null;
    const suffix=sample.system[1]??[1,0],first=div(suffix,d),ds=letters.length>1?div(sample.system[2]??[1,0],sub(sample.z,letters[1])):[0,0] as Complex;
    const second=sub(div(ds,d),div(suffix,mul(d,d)));
    return add(sample.value,scale(add(mul(first,offset),scale(mul(second,mul(offset,offset)),.5)),factor));
}
export function riemannGeometry(spec:Spec,state:ViewState,domain:Complex,yrange:Complex):RiemannData {
    const c=spec.complex_analysis!,s=state.complex!,o=s.riemann??defaultRiemann(),f=c.function;
    const key=JSON.stringify([f,s.path,s.closed,s.sheets,s.cut_angle,domain,yrange,state.parameters,o.component,o.sheets,c.clearance,c.tolerance,c.max_steps]);
    const old=cache.get(key);if(old)return old;
    const r=continuePath(c,s,state.parameters),data:Data3={objects:[],labels:[],bounds:[domain,yrange,[-1,1]],diagnostics:{evaluations:0,invalid_samples:0,skipped_cells:0,vertices:0,triangles:0,degenerate_triangles:0,warnings:['Sampled component graph; not a complete surface or topology certificate. Path and marker are occluded by nearer opaque sheets; a small depth bias avoids coplanar flicker.']}};
    const result:RiemannData={key,data,mode:'Sampled sheet patches',patches:0,turns:null,aliases:[]};
    type V={p:Vec3;w:Complex;angles:number[];denominators:Complex[]}|null;
    function at(z:Complex,lift:Lift|null):V {data.diagnostics.evaluations++;const p:Vec3=lift?[z[0],z[1],riemannHeight(lift.value,o.component)]:[NaN,0,0];if(!lift||!valid(p)||lift.denominators.some(d=>abs(d)<c.clearance)){data.diagnostics.invalid_samples++;return null;}return {p,w:lift.value,angles:lift.angles,denominators:lift.denominators};}
    function mesh(values:V[],nx:number,ny:number,id:string,seams:boolean) {
        const positions:number[]=[],mapping=values.map(v=>{if(!v)return -1;const n=positions.length/3;positions.push(...v.p);return n;}),indices:number[]=[],colors:string[]=[];
        for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
            const a=j*(nx+1)+i,b=a+1,d=a+nx+2,e=a+nx+1;
            for(const ids of [[a,b,d],[a,d,e]]){
                if(ids.some(k=>!values[k])||ids.every(k=>!!values[k])&&values[ids[0]]!.denominators.some((_,n)=>{
                    const ds=ids.map(k=>values[k]!.denominators[n]);if(ds.some(d=>!d))return true;
                    const winding=ds.reduce((sum,a,i)=>{const b=ds[(i+1)%3];return sum+Math.atan2(a[0]*b[1]-a[1]*b[0],a[0]*b[0]+a[1]*b[1]);},0);
                    return Math.abs(winding)>Math.PI||ds.some((d,i)=>segmentDistance([0,0],d,ds[(i+1)%3])<c.clearance);
                })||seams&&ids.some(k=>values[k]!.angles.some((v,n)=>Math.abs(v-values[ids[0]]!.angles[n])>Math.PI))){data.diagnostics.skipped_cells++;continue;}
                indices.push(...ids.map(k=>mapping[k]));colors.push(phase(values[ids[0]]!.w));
            }
        }
        const obj=object(id,'mesh',positions,indices);obj.style.color='#6588c7';obj.face_colors=colors;data.objects.push(obj);result.patches++;
    }
    const nodes=f.kind==='native'?branchNodes(f.program):[],rays=branchRays(f,s,state.parameters);
    const ray=nodes.length===1?rays.find(ray=>ray.node===nodes[0]&&abs(ray.direction)>0):undefined;
    if(f.kind==='native'&&ray){
        result.mode='Connected polar sheet mesh';
        let turns=o.sheets;
        // Only claim a finite period for a pure rational power, not a general expression.
        const n=f.program.instructions[nodes[0]],exp=n.op==='pow'?f.program.instructions[n.args![1]]:undefined;
        if(f.program.outputs[0]===nodes[0]&&exp?.op==='number'&&exp.value![1]===0){for(let q=1;q<=8;q++)if(Math.abs(exp.value![0]*q-Math.round(exp.value![0]*q))<1e-12){turns=Math.min(turns,q);break;}}
        result.turns=turns;
        const visited=r.samples.map(p=>p.sheets[0]??s.sheets[0]),center=(Math.min(...visited,s.sheets[0])+Math.max(...visited,s.sheets[0]))/2;
        const start=Math.floor(center-(turns-1)/2),arg=f.program.instructions[nodes[0]].args![0],p={...f.program,outputs:[arg]},v=f.program.variables[0].id;
        const b=execute(p,{...state.parameters,[v]:[0,0]})!.outputs[0],a=sub(execute(p,{...state.parameters,[v]:[1,0]})!.outputs[0],b);
        const maxRadius=Math.max(...[domain[0],domain[1]].flatMap(x=>[yrange[0],yrange[1]].map(y=>abs(add(mul(a,[x,y]),b)))));
        const nr=20,nt=48*turns,values:V[]=[];
        for(let j=0;j<=nt;j++)for(let i=0;i<=nr;i++){
            const theta=s.cut_angle+tau*start+tau*turns*j/nt,radius=Math.max(c.clearance*2,maxRadius*.002)+(maxRadius-Math.max(c.clearance*2,maxRadius*.002))*(i/nr)**1.3;
            const z=div(sub([radius*Math.cos(theta),radius*Math.sin(theta)],b),a);
            values.push(at(z,nativeValue(f.program,z,state.parameters,s,[theta],true)));
        }
        mesh(values,nr,nt,'riemann:polar',false);result.aliases.push([[start]]);
        if(visited.some(k=>k<start||k>start+turns-1))data.diagnostics.warnings.push('Some visited sheets lie outside the selected sheet window.');
    }else if(f.kind==='native'){
        const states:number[][]=[];
        const addSheet=(v:number[])=>{if(!states.some(a=>JSON.stringify(a)===JSON.stringify(v))&&states.length<o.sheets)states.push(v);};
        addSheet(s.sheets);r.samples.forEach(p=>addSheet(p.sheets));
        for(let j=1;nodes.length&&states.length<o.sheets&&j<=o.sheets;j++)for(const sign of [1,-1]){const q=[...s.sheets];q[0]+=sign*j;addSheet(q);}
        const signatures=new Map<string,number>();
        states.forEach((sheets,index)=>{
            const n=28,values:V[]=[];
            for(let j=0;j<=n;j++)for(let i=0;i<=n;i++){const z:Complex=[domain[0]+(domain[1]-domain[0])*i/n,yrange[0]+(yrange[1]-yrange[0])*j/n];values.push(at(z,nativeValue(f.program,z,state.parameters,{...s,sheets},undefined,true)));}
            const signature=values.map(v=>v?v.w.map(x=>Number(x.toPrecision(8))).join(','):'hole').join(';');
            const previous=signatures.get(signature);if(previous!==undefined){result.aliases[previous].push(sheets);return;}
            signatures.set(signature,result.aliases.length);result.aliases.push([sheets]);mesh(values,n,n,'riemann:patch:'+index,true);
        });
        if(nodes.length>1)data.diagnostics.warnings.push('Patches use visited and neighboring branch vectors; they do not enumerate all branches. Coincident sampled patches are merged.');
    }else{
        result.mode='Local continuation ribbon · quadratic approximation';
        const stride=Math.max(1,Math.ceil(r.samples.length/256)),samples=r.samples.filter((_,i)=>i%stride===0||i===r.samples.length-1),values:V[]=[];
        samples.forEach((sample,i)=>{
            const d=sub(samples[Math.min(i+1,samples.length-1)].z,samples[Math.max(0,i-1)].z),length=abs(d)||1;
            const radius=Math.min((domain[1]-domain[0])*.025,(yrange[1]-yrange[0])*.025,...f.letters.map(a=>abs(sub(sample.z,a))*.06));
            for(let k=0;k<=4;k++){
                const offset:Complex=[-d[1]/length*radius*(k/2-1),d[0]/length*radius*(k/2-1)],w=gplTaylor(sample,f.letters,f.factor,offset),z=add(sample.z,offset);
                values.push(at(z,w?{value:w,angles:[],sheets:[],bases:[],denominators:[]}:null));
            }
        });
        mesh(values,4,Math.max(0,samples.length-1),'riemann:ribbon',false);
        data.diagnostics.warnings.push('GPL/HPL view is a local quadratic Taylor ribbon around the continued path, not a global sheet atlas.');
    }
    const pathPositions:number[]=[];
    for(let i=1;i<r.samples.length;i++){const a=r.samples[i-1],b=r.samples[i],pa:Vec3=[...a.z,riemannHeight(a.value,o.component)],pb:Vec3=[...b.z,riemannHeight(b.value,o.component)];if(valid(pa)&&valid(pb))pathPositions.push(...pa,...pb);}
    for(const [id,color,width] of [['halo','#ffffff',6],['curve','#b84222',3]] as const){const line=object('riemann:path:'+id,'line',pathPositions,[],width);line.line_pairs=true;line.style.color=color;data.objects.push(line);}
    const heights=data.objects.filter(o=>o.kind==='mesh').flatMap(o=>o.positions.filter((_,i)=>i%3===2)).sort((a,b)=>a-b),pathHeights=pathPositions.filter((_,i)=>i%3===2);
    let lo=Math.min(heights[Math.floor(heights.length*.01)]??-1,...pathHeights),hi=Math.max(heights[Math.floor(heights.length*.99)]??1,...pathHeights);
    const pad=Math.max(.15,(hi-lo)*.08);data.bounds=[domain,yrange,[lo-pad,hi+pad]];
    data.diagnostics.vertices=data.objects.reduce((n,o)=>n+o.positions.length/3,0);data.diagnostics.triangles=data.objects.reduce((n,o)=>n+o.indices.length/3,0);
    if(cache.size>=3)cache.delete(cache.keys().next().value!);cache.set(key,result);return result;
}
export function riemannPayload(spec:Spec,state:ViewState,domain:Complex,yrange:Complex,width:number,height:number):RiemannPayload{
    const geometry=riemannGeometry(spec,state,domain,yrange),o=state.complex!.riemann!,bounds=geometry.data.bounds;
    const inner:Spec={schema:'wolfsymb.visual/5',width,height,title:'',xlabel:'\\Re z',ylabel:'\\Im z',theme:spec.theme,quality:'final',domain,yrange,inputs:[],layers:[],scene:[],axes:true,three:{nodes:[],bounds,camera:o.camera,lights:DEFAULT_LIGHTS,clipping:[],zlabel:o.component==='im'?'\\Im f(z)':o.component==='re'?'\\Re f(z)':'|f(z)|'}} as Spec;
    const view:ViewState={domain,yrange,parameters:{},hidden:[],revision:0,bounds3d:bounds,camera3d:o.camera,lights3d:DEFAULT_LIGHTS};
    const samples=continuePath(spec.complex_analysis!,state.complex!,state.parameters).samples,selected=samples.reduce<PathSample|undefined>((a,b)=>b.t<=state.complex!.cursor+1e-12?b:a,samples[0]);
    const marker:Vec3|null=selected?[...selected.z,riemannHeight(selected.value,o.component)]:null;
    return {geometry,spec:inner,state:view,marker:marker&&valid(marker)?marker:null};
}
export function riemannCaption(p:RiemannPayload){return `<text x="12" y="18" font-family="system-ui" font-size="10" fill="${p.spec.theme==='dark'?'#c9d5e4':'#62758b'}">${escape(p.geometry.mode)}</text>`;}
/** Static exports share the sampled meshes, lights and camera with the live view. */
export function riemannVector(p:RiemannPayload){
    const key=JSON.stringify([p.geometry.key,p.state.camera3d,p.spec.width,p.spec.height]);let entry=vectors.get(key);
    const v=viewport3(p.spec.width,p.spec.height,true),camera=camera3(p.state.camera3d!,v.width/v.height);
    camera.updateMatrixWorld(true);
    if(!entry){const data={...p.geometry.data,objects:p.geometry.data.objects.filter(o=>!o.id.startsWith('riemann:path:'))},model=makeScene3(p.spec,p.state,data);entry={body:vectorBody3(model,camera,v)+labels3(p.spec,p.state,data,model,camera,v,false).svg,visibility:riemannVisibility(model,camera,v)};disposeScene3(model);if(vectors.size>=3)vectors.delete(vectors.keys().next().value!);vectors.set(key,entry);}
    const normBounds=p.geometry.data.bounds,planes=normBounds.flatMap((range,k)=>[0,1].map(side=>{const normal=new T.Vector3();normal.setComponent(k,side?-1:1);return {normal,offset:side?-range[1]:range[0]};}));
    // Only visible portions are projected above the triangle drawing.
    const modelNorm=normalization(normBounds),line=p.geometry.data.objects.find(o=>o.id==='riemann:path:curve')!;
    let d='';for(let i=0;i<line.positions.length;i+=6){const a=line.positions.slice(i,i+3) as Vec3,b=line.positions.slice(i+3,i+6) as Vec3;const clipped=clipLinePlanes3(new T.Vector3(...a),new T.Vector3(...b),planes);if(!clipped)continue;for(const [a,b] of entry!.visibility.segments(clipped[0].toArray() as Vec3,clipped[1].toArray() as Vec3)){const pa=project3(a,camera,modelNorm,v),pb=project3(b,camera,modelNorm,v);d+=`M${pa.x},${pa.y}L${pb.x},${pb.y}`;}}
    let overlay=`<path d="${d}" fill="none" stroke="white" stroke-width="6"/><path data-riemann-path="true" d="${d}" fill="none" stroke="#b84222" stroke-width="3"/>`;
    if(p.marker&&entry.visibility.visible(p.marker)&&p.marker.every((v,k)=>v>=normBounds[k][0]&&v<=normBounds[k][1])){const point=project3(p.marker,camera,modelNorm,v);if(point.visible&&Math.abs(point.nx)<=1&&Math.abs(point.ny)<=1&&Math.abs(point.z)<=1)overlay+=`<circle data-riemann-cursor="true" cx="${point.x}" cy="${point.y}" r="5" fill="#b84222" stroke="white" stroke-width="2"/>`;}
    return entry.body+overlay+riemannCaption(p);
}
import {normalization3 as normalization} from './three-scene';
