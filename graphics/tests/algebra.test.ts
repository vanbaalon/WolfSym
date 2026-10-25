import {test} from 'node:test';
import assert from 'node:assert/strict';
import {validate,initialState,type Spec} from '../src/engine';
import {render} from '../src/render';
import {visibleAlgebraNodes} from '../src/algebra-render';
import {validateAlgebraState,type AlgebraGraph,type AlgebraNode} from '../src/algebra-model';
const node=(id:string,label=id):AlgebraNode=>({id,kind:'symbol',label,latex:label,ports:[],metadata:{compare_key:id,path:[],formula:label}});
const graph:AlgebraGraph={id:'g:0',kind:'expression',source:{format:'wolfsymb-cbor/1',payload:'AA==',payload_hash:'fixture',expression_hash:'fixture',context_hash:'fixture',latex:'x'},nodes:[node('root'),node('sin'),node('cos'),node('shared'),node('x')],edges:[['root','sin'],['root','cos'],['sin','shared'],['cos','shared'],['shared','x']].map(([source,target],i)=>({id:'e:'+i,source,target,source_port:null,target_port:null,kind:'argument',slot:i,binding:null,label:String(i),metadata:{}})),roots:['root'],summary:{unique_nodes:5}};
const fixture=()=>({schema:'wolfsymb.visual/2',width:1100,height:650,title:'DAG',xlabel:'',ylabel:'',domain:[0,1000],yrange:[0,600],aspect:'equal',clip_to_view:true,axes:false,inputs:[],layers:[],scene:[{id:'placeholder',kind:'point',position:[0,0],coordinates:'data',transform:[1,0,0,1,0,0],clip:null,name:'',style:{opacity:0},metadata:{}}],theme:'paper',quality:'adaptive',algebra:{version:1,kind:'expression',graphs:[structuredClone(graph)],frames:[{id:'frame:0',label:'Expression',graphs:['g:0'],step:null}],steps:[],initial:{frame:0,view:'graph',collapsed:{},selected:null},trust:'Recorded source; browser does not check proofs'}} as Spec);
test('collapsing a DAG branch retains shared descendants reached through another branch',()=>{
 assert.equal(visibleAlgebraNodes(graph,['sin']).size,5);assert.deepEqual([...visibleAlgebraNodes(graph,['sin','cos'])].sort(),['cos','root','sin']);
 const s=fixture();validate(s);const state=initialState(s);state.algebra!.collapsed={'g:0':['sin','cos']};const result=render(s,state);assert.equal(result.algebra!.visible_nodes['g:0'],3);assert.ok(result.svg.includes('wolfsymb-cbor/1'));assert.ok(result.svg.includes('data-algebra-node'));assert.deepEqual(result.rasterized,[]);
});
test('argument cycles, invalid ports, forged checker names and oversized graph states are rejected',()=>{
 for(const mutate of [(s:Spec)=>s.algebra!.graphs[0].edges[0].target='root',(s:Spec)=>s.algebra!.graphs[0].edges[0].source_port='unknown',(s:Spec)=>s.algebra!.graphs[0].nodes[0].metadata=null as any,(s:Spec)=>s.algebra!.graphs[0].id='__proto__']){const s=fixture();mutate(s);assert.throws(()=>validate(s));}
 const s=fixture();assert.throws(()=>validateAlgebraState(s.algebra!,{...s.algebra!.initial,frame:1}));assert.throws(()=>validateAlgebraState(s.algebra!,{...s.algebra!.initial,collapsed:{'g:0':['unknown']}}));
 s.algebra!.steps=[{id:'step:0',rule:'Claim',before:'g:0',after:'g:0',check:{status:'checked',checker:'made-up',message:''},conditions:[],elapsed_ms:null,evidence:null}];assert.throws(()=>validate(s));
});
test('structural comparison retains shared nodes and highlights changed nodes without equating diagrams',()=>{
 const s=fixture(),other=structuredClone(graph);other.id='g:1';other.nodes[0].metadata.compare_key='different';s.algebra!.graphs.push(other);s.algebra!.frames[0].graphs.push(other.id);const result=render(s,initialState(s));assert.deepEqual(result.algebra!.changed_nodes,{'g:0':['root'],'g:1':['root']});assert.ok(result.svg.includes('data-algebra-change="changed"'));
});
test('diagram labels and source metadata cannot create script or external markup',()=>{
 const s=fixture();s.algebra!.graphs[0].nodes[0].label='<script>alert(1)</script>';const svg=render(s,initialState(s)).svg;assert.ok(!svg.includes('<script>'));assert.ok(svg.includes('&lt;script&gt;'));
});
