/** Deterministic vector layouts with exact source identities and ordered ports. */
import {mathLabel,escape} from './math';
import type {Spec,ViewState} from './engine';
import type {AlgebraGraph,AlgebraNode,AlgebraStep} from './algebra-model';
export const checkColor={checked:'#168574',replayed:'#3067c9',rejected:'#b94d31',unverified:'#68788c'};
export const checkText={checked:'Core certificate checked at export',replayed:'Native action replay matched',rejected:'Core check rejected',unverified:'Unverified recorded step'};
const txt=(s:string,x:number,y:number,size=12,color='#62758b',anchor='start')=>`<text x="${x}" y="${y}" fill="${color}" text-anchor="${anchor}" font-family="system-ui,sans-serif" font-size="${size}">${escape(s)}</text>`;
export function visibleAlgebraNodes(g:AlgebraGraph,collapsed:string[]){
 if(g.kind==='tensor')return new Set(g.nodes.map(n=>n.id));const visible=new Set<string>(),out=new Map(g.nodes.map(n=>[n.id,g.edges.filter(e=>e.source===n.id)])),queue=[...g.roots];
 while(queue.length){const id=queue.shift()!;if(visible.has(id))continue;visible.add(id);if(!collapsed.includes(id))queue.push(...out.get(id)!.map(e=>e.target));}return visible;
}
export function algebraOverlay(spec:Spec,state:ViewState,domain:[number,number],yrange:[number,number],m:{left:number;right:number;top:number;bottom:number}){
 const c=spec.algebra!,s=state.algebra!,frame=c.frames[s.frame],graphs=frame.graphs.map(id=>c.graphs.find(g=>g.id===id)!),step=frame.step===null?undefined:c.steps[frame.step],dark=spec.theme==='dark',fg=dark?'#e3e8f0':'#172236',bg=dark?'#151e2c':'#fff',line=dark?'#536b86':'#adbacd';
 let body='';const selected=s.selected;
 function node(n:AlgebraNode,g:AlgebraGraph,x:number,y:number,w=100,h=48,changed=false,side=0){
  const chosen=selected?.graph===g.id&&selected.node===n.id,color=chosen?'#d38619':changed?(side?'#168574':'#b94d31'):n.kind==='index'?'#168574':'#3067c9',collapsed=(s.collapsed[g.id]??[]).includes(n.id),shared=g.edges.filter(e=>e.target===n.id&&e.kind==='argument').length;
  return `<g data-algebra-node="${escape(n.id)}" data-algebra-graph="${escape(g.id)}" data-algebra-change="${changed?'changed':'retained'}" data-algebra-kind="${escape(n.kind)}" tabindex="0" role="button" aria-label="${escape(n.label.slice(0,200))}" aria-pressed="${!!chosen}"${g.edges.some(e=>e.source===n.id&&e.kind==='argument')?` aria-expanded="${!collapsed}"`:''} style="cursor:pointer"><rect x="${x-w/2}" y="${y-h/2}" width="${w}" height="${h}" rx="7" fill="${bg}" stroke="${color}" stroke-width="${chosen?3:changed?2:1.4}"/>${mathLabel(n.latex,x,y+3,n.kind==='index'?14:17,'middle',fg,w-14)}${collapsed?txt('+',x+w/2-10,y+h/2-4,13,color):''}${shared>1?txt('×'+shared,x+w/2-4,y-h/2-5,10,color,'end'):''}</g>`;
 }
 const otherCounts=graphs.length===2?graphs.map(g=>{const counts=new Map<string,number>();for(const n of g.nodes){const k=n.metadata.compare_key??n.id;counts.set(k,(counts.get(k)??0)+1);}return counts;}):[];
 const changedNodes:Record<string,string[]>={},visibleCounts:Record<string,number>={};
 function graph(g:AlgebraGraph,side:number,x0:number,width:number,top=58,height=475){
  const collapse=s.collapsed[g.id]??[],visible=visibleAlgebraNodes(g,collapse),nodes=g.nodes.filter(n=>visible.has(n.id)),changed=new Set<string>(),matching=new Map(otherCounts[1-side]??[]);visibleCounts[g.id]=nodes.length;
  if(graphs.length===2)for(const n of g.nodes){const k=n.metadata.compare_key??n.id,count=matching.get(k)??0;if(count)matching.set(k,count-1);else changed.add(n.id);}changedNodes[g.id]=[...changed];
  body+=txt(graphs.length===2?(side?'After':'Before'):g.kind==='tensor'?'Ordered slots · typed contractions':'Shared nodes · ordered argument slots',x0+width/2,top-20,12,fg,'middle');
  if(g.kind==='expression'){
   const ranks=new Map(g.roots.map(id=>[id,0]));for(let pass=0;pass<49;pass++){let any=false;for(const e of g.edges)if(visible.has(e.source)&&visible.has(e.target)&&!collapse.includes(e.source)){const r=(ranks.get(e.source)??0)+1;if((ranks.get(e.target)??-1)<r){ranks.set(e.target,r);any=true;}}if(!any)break;}
   const max=Math.max(0,...ranks.values()),rows=Array.from({length:max+1},(_,i)=>nodes.filter(n=>ranks.get(n.id)===i)),wide=Math.max(1,...rows.map(r=>r.length))*128,high=(max+1)*110,scale=Math.min(1,width/wide,height/high),positions=new Map<string,[number,number]>();
   rows.forEach((row,j)=>row.forEach((n,i)=>positions.set(n.id,[(i+.5)*wide/row.length,(j+.5)*110])));
   body+=`<g transform="translate(${x0+(width-wide*scale)/2} ${top+Math.max(0,(height-high*scale)/2)}) scale(${scale})">`;
   for(const e of g.edges){if(!visible.has(e.source)||!visible.has(e.target)||collapse.includes(e.source))continue;const a=positions.get(e.source)!,b=positions.get(e.target)!;body+=`<path data-algebra-edge="${escape(e.id)}" data-algebra-graph="${escape(g.id)}" d="M${a[0]},${a[1]+24}C${a[0]},${(a[1]+b[1])/2} ${b[0]},${(a[1]+b[1])/2} ${b[0]},${b[1]-24}" fill="none" stroke="${selected?.graph===g.id&&(selected.node===e.source||selected.node===e.target)?'#d38619':line}" stroke-width="1.5"/>`+txt(String(e.slot),a[0]+(b[0]-a[0])*.2+7,a[1]+42,10);}
   for(const n of nodes){const p=positions.get(n.id)!;body+=node(n,g,...p,100,48,changed.has(n.id),side);}body+='</g>';
  }else{
   const terms=Math.max(1,...nodes.map(n=>(n.metadata.term??0)+1)),factors=Math.max(1,...nodes.filter(n=>n.kind==='tensor').map(n=>n.metadata.factor+1)),wide=170+factors*180,high=terms*235,scale=Math.min(1,width/wide,height/high),positions=new Map<string,[number,number]>(),ports=new Map<string,[number,number]>();
   for(const n of nodes){const term=n.metadata.term??0,factor=n.metadata.factor??-1;const x=n.kind==='coefficient'?55:170+factor*180,y=term*235+(n.kind==='index'?185:45);positions.set(n.id,[x,y]);n.ports.forEach((p,i)=>ports.set(n.id+':'+p.id,[x-65+(i+1)*130/(n.ports.length+1),y+24]));}
   // A free leg stays under its exact source slot, including repeated head names.
   for(const e of g.edges)if(e.kind==='free'){const p=ports.get(e.source+':'+e.source_port)!;positions.set(e.target,[p[0],positions.get(e.target)![1]]);}
   body+=`<g transform="translate(${x0+(width-wide*scale)/2} ${top+Math.max(0,(height-high*scale)/2)}) scale(${scale})">`;
   g.edges.forEach((e,i)=>{const a=ports.get(e.source+':'+e.source_port)!,b=e.target_port!==null?ports.get(e.target+':'+e.target_port)!:positions.get(e.target)!,highlight=selected?.graph===g.id&&(selected.node===e.source||selected.node===e.target),lane=110+(i%5)*14,term=e.metadata.term??0;
    body+=`<path data-algebra-edge="${escape(e.id)}" data-algebra-binding="${escape(e.binding??'free')}" data-algebra-graph="${escape(g.id)}" d="M${a[0]},${a[1]}C${a[0]},${term*235+lane} ${b[0]},${term*235+lane} ${b[0]},${e.kind==='free'?b[1]-14:b[1]}" fill="none" stroke="${highlight?'#d38619':e.kind==='free'?'#168574':line}" stroke-width="${highlight?3:1.6}"/>`;
   });
   for(const n of nodes){const p=positions.get(n.id)!;body+=node(n,g,...p,n.kind==='tensor'?140:n.kind==='index'?46:80,n.kind==='index'?28:48,changed.has(n.id),side);
    for(const port of n.ports){const q=ports.get(n.id+':'+port.id)!;body+=`<g data-algebra-port="${escape(port.id)}" data-algebra-node-ref="${escape(n.id)}" data-algebra-graph="${escape(g.id)}"><circle cx="${q[0]}" cy="${q[1]}" r="4" fill="${port.variance==='up'?'#3067c9':'#168574'}"/>`+txt(String(port.slot),q[0],q[1]-8,9,'#62758b','middle')+txt(`${port.index.length>4?port.index.slice(0,4)+'…':port.index}${port.variance==='up'?'↑':'↓'}`,q[0],q[1]+19,12,fg,'middle')+'</g>';}}
   body+='</g>';
  }
 }
 if(s.view==='timeline'&&c.steps.length){
  const recorded=c.steps.every(s=>typeof (s as any).cost_before==='number'&&typeof (s as any).cost_after==='number'),values=recorded?[(c.steps[0] as any).cost_before,...c.steps.map(s=>(s as any).cost_after)]:[c.graphs.find(g=>g.id===c.steps[0].before)!.nodes.length,...c.steps.map(s=>c.graphs.find(g=>g.id===s.after)!.nodes.length)],lo=Math.min(...values),span=Math.max(1,Math.max(...values)-lo),X=(i:number)=>60+i/Math.max(1,values.length-1)*880,Y=(n:number)=>195-(n-lo)/span*135;
  body+=txt(recorded?'Recorded search cost':'Graph node count',60,30,14,fg)+`<path d="M60,55V210H950" fill="none" stroke="${line}"/><path d="${values.map((v,i)=>(i?'L':'M')+X(i)+','+Y(v)).join('')}" fill="none" stroke="#3067c9" stroke-width="2"/>`;
  values.forEach((v,i)=>{const active=i===s.frame+1;body+=`<circle cx="${X(i)}" cy="${Y(v)}" r="${active?5:3}" fill="${active?'#d38619':'#3067c9'}"/>`;if(i%Math.max(1,Math.ceil(values.length/12))===0||active||i===values.length-1)body+=txt(String(Number(v.toPrecision(5))),X(i),Y(v)-12,10,fg,'middle')+txt(String(i),X(i),225,9,fg,'middle');});
  const page=Math.floor(s.frame/12),shown=c.steps.slice(page*12,page*12+12);shown.forEach((record,i)=>{const index=page*12+i,x=38+(i%4)*240,y=250+Math.floor(i/4)*94;body+=`<g data-algebra-step="${index}" tabindex="0" role="button" aria-label="Step ${index+1}: ${escape(record.rule)}" style="cursor:pointer"><rect x="${x}" y="${y}" width="224" height="78" rx="7" fill="${bg}" stroke="${index===s.frame?'#d38619':checkColor[record.check.status]}" stroke-width="${index===s.frame?3:1.4}"/>`+txt(`${index+1}. ${record.rule.slice(0,25)}`,x+10,y+21,12,fg)+txt(record.check.status==='checked'?'Certificate checked':record.check.status==='replayed'?'Action replayed':record.check.status,x+10,y+42,11,checkColor[record.check.status])+txt(record.elapsed_ms===null?'Time not recorded':record.elapsed_ms+' ms',x+10,y+62,10)+'</g>';});
 }else{
  graphs.forEach((g,i)=>graph(g,i,graphs.length===1?35:25+i*500,graphs.length===1?930:450));
  if(graphs.length===2){body+=`<path d="M500,45V540" stroke="${line}" stroke-dasharray="3 6"/>`;if(graphs[0].kind==='tensor'&&graphs[0].summary.alpha_hash===graphs[1].summary.alpha_hash&&graphs[0].source.expression_hash!==graphs[1].source.expression_hash)body+=txt('Dummy names changed; slots and variance retained',500,550,11,'#168574','middle');}
 }
 if(step){body+=txt(checkText[step.check.status],25,575,12,checkColor[step.check.status]);if(step.conditions.length){const tex='\\text{Conditions: }'+step.conditions.slice(0,3).map(t=>'('+t+')\\ne0').join(',\\;')+(step.conditions.length>3?',\\ldots':'');body+=tex.length<=4096?mathLabel(tex,975,575,12,'end',fg,590):txt('Conditions retained in source details',975,575,11,fg,'end');}}
 else body+=txt(frame.label,25,575,12,fg);
 body+=txt(c.steps.length?'Recorded checks · browser does not recheck certificates':'Select a node · double-click an expression node to collapse',975,597,10,undefined,'end');
 const sx=(spec.width-m.left-m.right)/(domain[1]-domain[0]),sy=(spec.height-m.top-m.bottom)/(yrange[1]-yrange[0]),dx=m.left-domain[0]*sx,dy=spec.height-m.bottom-(600-yrange[0])*sy;
 const report={kind:c.kind,frame:s.frame,label:frame.label,view:s.view,selected:s.selected,visible_nodes:visibleCounts,changed_nodes:changedNodes,step,graphs:graphs.map(g=>({id:g.id,source:g.source,summary:g.summary,node_count:g.nodes.length,edge_count:g.edges.length,nodes:g.nodes,edges:g.edges})),trust:c.trust};
 return {svg:`<g data-algebra-overlay="true" clip-path="url(#wolfviz-plot)"><g transform="translate(${dx} ${dy}) scale(${sx} ${sy})">${body}</g><metadata data-algebra="true">${escape(JSON.stringify({state:s,report}))}</metadata></g>`,report};
}
