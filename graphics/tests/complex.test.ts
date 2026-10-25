import {test} from 'node:test';
import assert from 'node:assert/strict';
import {continuePath,nativeValue,branchRays} from '../src/complex-analysis';
import {validateComplexState,type ComplexConfig,type ComplexState} from '../src/complex-model';
import type {NumericProgram,Complex} from '../src/numeric';

const path=(center=0,radius=1,turns=1):Complex[]=>Array.from({length:24},(_,i)=>[center+radius*Math.cos(2*Math.PI*turns*i/24),radius*Math.sin(2*Math.PI*turns*i/24)]);
const p:NumericProgram={dtype:'complex',variables:[{id:'z',name:'z',latex:'z'}],instructions:[{op:'input',id:'z'},{op:'log',args:[0]}],outputs:[1],guards:[],sources:[{expression:'log(z)',latex:'\\log z',expression_hash:'fixture',context_hash:'fixture'}],branch:'principal'};
const state:ComplexState={path:path(),closed:true,sheets:[0],cut_angle:-Math.PI,cursor:1,scan:false};
const config:ComplexConfig={version:1,function:{kind:'native',program:p,label:'log'},initial:state,resolution:32,scan_resolution:8,clearance:1e-5,tolerance:1e-7,max_steps:4096};
test('log continuation counts oriented turns and preserves nonzero starting sheets',()=>{
 for(const turns of [-2,-1,1,2]){const s={...state,path:path(0,1,turns),sheets:[3]};const r=continuePath(config,s);assert.equal(r.status,'complete');assert.deepEqual(r.net_sheets,[turns]);assert.ok(Math.abs(r.endpoint_delta![1]-2*Math.PI*turns)<1e-11);assert.equal(r.samples.at(-1)!.sheets[0],3+turns);}
});
test('cut selection changes the principal convention without changing lifted monodromy',()=>{
 const a=nativeValue(p,[0,-1],{},state)!,b=nativeValue(p,[0,-1],{},{...state,cut_angle:0})!;
 assert.ok(Math.abs(a.value[1]+Math.PI/2)<1e-12);assert.ok(Math.abs(b.value[1]-3*Math.PI/2)<1e-12);
 const r=continuePath(config,{...state,cut_angle:0});assert.deepEqual(r.net_sheets,[1]);
});
test('paths stop before crossing branch points, poles or GPL letters',()=>{
 const s={...state,path:[[1,0],[-1,0]] as Complex[],closed:false};
 const r=continuePath(config,s);assert.match(r.status,/singularity/);assert.equal(r.samples.length,1);
 const inverse:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'number',value:[-1,0]},{op:'pow',args:[0,1]}],outputs:[2],guards:[{node:0,kind:'nonzero',owner:2}]};
 const c={...config,function:{kind:'native' as const,program:inverse,label:'inverse'}};
 assert.match(continuePath(c,{...s,sheets:[]}).status,/singularity/);
});
test('native continuation handles nested DAG sheets separately',()=>{
 const nested:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'number',value:[.5,0]},{op:'pow',args:[0,1]},{op:'log',args:[2]}],outputs:[3]};
 const r=continuePath({...config,function:{kind:'native',program:nested,label:'nested'}},{...state,sheets:[0,0]});
 assert.equal(r.status,'complete');assert.deepEqual(r.net_sheets,[1,0]);assert.ok(Math.abs(r.endpoint_delta![1]-Math.PI)<1e-11);
});
test('meromorphic tangent paths stop before an unsampled real pole',()=>{
 const tangent:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'tan',args:[0]}],outputs:[1]};
 const s={...state,path:[[0,0],[2,0]] as Complex[],closed:false,sheets:[]};
 const r=continuePath({...config,function:{kind:'native',program:tangent,label:'tan'}},s);
 assert.match(r.status,/clearance|underresolved/);assert.ok(r.samples.at(-1)!.z[0]<Math.PI/2);
});
test('adaptive GPL suffix integration reproduces logarithmic monodromy',()=>{
 const loop=path(1,.8);loop[0]=[1.8,0];
 const s={...state,path:loop,sheets:[]};
 const f={kind:'gpl' as const,letters:[[1,0]] as Complex[],base:loop[0],initial:[[Math.log(.8),Math.PI]] as Complex[],factor:1,label:'G',source:{expression:'G',expression_hash:'fixture',context_hash:'fixture'},seed:{backend:'analytic fixture',digits:30,branch:'upper',rounding:'float64'}};
 const r=continuePath({...config,function:f},s);
 assert.equal(r.status,'complete');assert.ok(Math.abs(r.endpoint_delta![1]-2*Math.PI)<1e-6);assert.ok(Math.abs(r.endpoint_delta![0])<1e-6);assert.ok(r.error<1e-5);assert.equal(r.samples.at(-1)!.system!.length,1);
});
test('continuation work and cached paths are bounded independently of scrub position',()=>{
 const r=continuePath({...config,max_steps:128},{...state,path:path(0,50)});assert.match(r.status,/budget/);assert.ok(r.steps<=129);
 assert.equal(continuePath(config,state),continuePath(config,{...state,cursor:.2}));
});
test('only structurally affine branch arguments get explicit cut rays and corrupt states fail',()=>{
 assert.equal(branchRays(config.function,state,{}).length,1);
 const nonAffine:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'exp',args:[0]},{op:'log',args:[1]}],outputs:[2]};
 assert.equal(branchRays({kind:'native',program:nonAffine,label:'log exp'},state,{}).length,0);
 for(const patch of [{sheets:[1.5]},{sheets:[17]},{path:[[NaN,0],[1,0]]},{cursor:2},{closed:1}])assert.throws(()=>validateComplexState(config,{...state,...patch}));
});

import {riemannGeometry,riemannPayload,riemannHeight,gplTaylor} from '../src/riemann';
import {defaultRiemann} from '../src/complex-model';
import type {Spec,ViewState} from '../src/engine';
function fixture(program=p,s=state){
 const c={...config,function:{kind:'native' as const,program,label:'fixture'}};
 const spec={schema:'wolfsymb.visual/4',width:1100,height:650,theme:'paper',complex_analysis:c} as Spec;
 const view={complex:{...s,riemann:defaultRiemann()},parameters:{},domain:[-2,2],yrange:[-2,2],hidden:[],revision:0} as ViewState;
 return {spec,view};
}
test('polar log sheets connect through cut seams with the correct height and bounded meshes',()=>{
 const {spec,view}=fixture(),g=riemannGeometry(spec,view,[-2,2],[-2,2]),mesh=g.data.objects[0];
 assert.equal(g.mode,'Connected polar sheet mesh');assert.equal(g.turns,3);assert.ok(g.data.diagnostics.triangles<=10000);assert.equal(mesh.positions.length/3,21*145);
 // Consecutive angular rings remain joined; no spurious jump at ±π.
 for(let j=0;j<144;j++){const a=mesh.positions[(j*21+10)*3+2],b=mesh.positions[((j+1)*21+10)*3+2];assert.ok(Math.abs(b-a-2*Math.PI/48)<1e-11);}
 const payload=riemannPayload(spec,view,[-2,2],[-2,2],680,516),sample=continuePath(config,state).samples.at(-1)!;
 assert.deepEqual(payload.marker,[...sample.z,sample.value[1]]);
 assert.equal(riemannGeometry(spec,{...view,complex:{...view.complex!,cursor:.2,riemann:{...view.complex!.riemann!,camera:{...defaultRiemann().camera,zoom:2}}}},[-2,2],[-2,2]),g);
});
test('pure square root caps the sheet mesh at its true period; component projections are actual values',()=>{
 const root:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'number',value:[.5,0]},{op:'pow',args:[0,1]}],outputs:[2]};
 const {spec,view}=fixture(root),g=riemannGeometry(spec,view,[-2,2],[-2,2]);assert.equal(g.turns,2);
 for(const component of ['re','im','abs'] as const){view.complex!.riemann!.component=component;const payload=riemannPayload(spec,view,[-2,2],[-2,2],680,516),s=continuePath(spec.complex_analysis!,view.complex!).samples.at(-1)!;assert.equal(payload.marker![2],riemannHeight(s.value,component));}
});
test('multi-cut patches omit triangles bridging branch jumps and merge sampled aliases',()=>{
 const two:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'number',value:[-1,0]},{op:'add',args:[0,1]},{op:'log',args:[2]},{op:'number',value:[1,0]},{op:'add',args:[0,4]},{op:'log',args:[5]},{op:'mul',args:[1,6]},{op:'add',args:[3,7]}],outputs:[8]};
 const {spec,view}=fixture(two,{...state,path:path(0,1.8),sheets:[0,0]}),g=riemannGeometry(spec,view,[-2,2],[-2,2]);assert.equal(g.mode,'Sampled sheet patches');assert.ok(g.data.diagnostics.skipped_cells>0);assert.ok(g.aliases.some(v=>v.length>1));assert.ok(g.patches<=3);
 // With Im(log(z-1)-log(z+1)), triangles must not bridge the 2π cut jump.
 for(const m of g.data.objects.filter(o=>o.kind==='mesh'))for(let i=0;i<m.indices.length;i+=3){const heights=m.indices.slice(i,i+3).map(k=>m.positions[k*3+2]);assert.ok(Math.max(...heights)-Math.min(...heights)<Math.PI);}
});
test('GPL local ribbons use continued suffix derivatives and label their approximation',()=>{
 const sample={z:[2,0] as Complex,value:[Math.log(2),0] as Complex,t:0,angles:[],sheets:[],system:[[Math.log(2),0]] as Complex[]};
 const w=gplTaylor(sample,[[0,0]],1,[.001,.002])!;const actual=[Math.log(Math.hypot(2.001,.002)),Math.atan2(.002,2.001)];assert.ok(Math.hypot(w[0]-actual[0],w[1]-actual[1])<1e-9);
 const {spec,view}=fixture();spec.complex_analysis!.function={kind:'gpl',letters:[[0,0]],base:[2,0],initial:[[Math.log(2),0]],factor:1,label:'G',source:{},seed:{backend:'fixture',digits:30,branch:'principal',rounding:'float64'}};view.complex={...view.complex!,path:[[2,0],[2,1]],sheets:[],closed:false};
 const g=riemannGeometry(spec,view,[0,3],[-2,2]);assert.match(g.mode,/quadratic approximation/);assert.ok(g.data.diagnostics.triangles>0);
});

import {riemannVisibility,riemannDepthMaterial,RIEMANN_DEPTH_BIAS} from '../src/riemann-visibility';
import {makeScene3,camera3,viewport3,disposeScene3} from '../src/three-scene';
import {riemannVector} from '../src/riemann';
import * as T from 'three';
import type {Data3} from '../src/three-geometry';
test('Riemann depth visibility hides rear paths, splits at sheet edges and changes with the camera',()=>{
 const bounds:[Complex,Complex,Complex]=[[-2,2],[-2,2],[-2,2]],pose={...defaultRiemann().camera,projection:'orthographic' as const,position:[0,0,5] as [number,number,number],up:[0,1,0] as [number,number,number],zoom:1};
 const spec={width:400,height:400,theme:'paper',axes:false,three:{bounds,clipping:[],lights:[]}} as unknown as Spec,view={parameters:{},hidden:[],bounds3d:bounds} as unknown as ViewState;
 const data:Data3={bounds,labels:[],objects:[{id:'sheet',kind:'mesh',name:'sheet',label:'',style:{color:'#3067c9',opacity:1,width:1,size:1,wireframe:false},positions:[-1,-1,0,1,-1,0,1,1,0,-1,1,0],indices:[0,1,2,0,2,3],element_ids:[],metadata:{},quality:'fixture'}],diagnostics:{evaluations:0,invalid_samples:0,skipped_cells:0,vertices:4,triangles:2,degenerate_triangles:0,warnings:[]}};
 const model=makeScene3(spec,view,data),v=viewport3(400,400,true),front=riemannVisibility(model,camera3(pose,v.width/v.height),v);
 assert.ok(front.visible([0,0,1]));assert.ok(front.visible([0,0,0]));assert.ok(!front.visible([0,0,-1]));assert.ok(front.visible([1.5,0,-1]));
 const spans=front.segments([-1.5,0,-.5],[1.5,0,-.5]);assert.equal(spans.length,2);assert.ok(Math.abs(spans[0][1][0]+1)<.005);assert.ok(Math.abs(spans[1][0][0]-1)<.005);
 const rear=riemannVisibility(model,camera3({...pose,position:[0,0,-5]},v.width/v.height),v);assert.ok(rear.visible([0,0,-1]));assert.ok(!rear.visible([0,0,1]));disposeScene3(model);
 const material=new T.MeshBasicMaterial();riemannDepthMaterial(material);assert.equal(material.depthTest,true);assert.equal(material.depthWrite,false);assert.ok(RIEMANN_DEPTH_BIAS>0&&RIEMANN_DEPTH_BIAS<1e-5);material.dispose();
});
test('square-root vector view hides the lower marker behind the upper sheet and restores it on the front sheet',()=>{
 const root:NumericProgram={...p,instructions:[{op:'input',id:'z'},{op:'number',value:[.5,0]},{op:'pow',args:[0,1]}],outputs:[2]};
 const {spec,view}=fixture(root);view.complex!.riemann!.component='re';view.complex!.riemann!.camera.position=[0,-3,5];view.complex!.cursor=1;
 let payload=riemannPayload(spec,view,[-2.4,2.4],[-2.4,2.4],680,516),svg=riemannVector(payload);assert.ok(!svg.includes('data-riemann-cursor'));
 view.complex!.cursor=0;payload=riemannPayload(spec,view,[-2.4,2.4],[-2.4,2.4],680,516);svg=riemannVector(payload);assert.ok(svg.includes('data-riemann-cursor'));
});
