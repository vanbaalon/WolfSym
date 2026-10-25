import {riemannPayload,riemannVector} from './riemann';
import {renderScene} from './scene-render';
import type {Spec, ViewState} from './engine';
import type {Complex} from './numeric';
import {nativeValue, branchRays, continuePath, scanZeros, abs, type PathSample} from './complex-analysis';
import {pngRGBA} from './png';
import {mathLabel, escape} from './math';
const fmt=(n:number)=>Number(n.toPrecision(5)).toString();
const bgCache=new Map<string,string>();
function background(spec:Spec,state:ViewState,domain:Complex,y:Complex,preview:boolean) {
    const c=spec.complex_analysis!,s=state.complex!,f=c.function;
    if(f.kind!=='native')return '';
    const n=preview?32:c.resolution,key=JSON.stringify([f,s.sheets,s.cut_angle,state.parameters,domain,y,n]);
    const old=bgCache.get(key);if(old)return old;
    const rgba:number[]=[];
    for(let j=0;j<n;j++)for(let i=0;i<n;i++) {
        const z:Complex=[domain[0]+(i+.5)/n*(domain[1]-domain[0]),y[1]-(j+.5)/n*(y[1]-y[0])];
        const w=nativeValue(f.program,z,state.parameters,s)?.value;
        if(!w){rgba.push(238,240,244,255);continue;}
        const hue=(Math.atan2(w[1],w[0])/(2*Math.PI)+1)%1,h=hue*6,k=Math.floor(h),a=h-k;
        const log=Math.log2(Math.max(1e-14,abs(w))),contour=.86+.14*Math.cos(2*Math.PI*log);
        const light=.54+.34*(.5+Math.atan(log)/Math.PI),sat=.6;
        const raw=[[1,a,0],[1-a,1,0],[0,1,a],[0,1-a,1],[a,0,1],[1,0,1-a]][k%6];
        rgba.push(...raw.map(v=>Math.round(255*(light+(1-light)*(1-sat+sat*v))*contour)),255);
    }
    const image=pngRGBA(n,n,rgba);if(bgCache.size>=4)bgCache.delete(bgCache.keys().next().value!);bgCache.set(key,image);return image;
}
export function complexOverlay(spec:Spec,state:ViewState,domain:Complex,yrange:Complex,m:{left:number;right:number;top:number;bottom:number},preview:boolean,liveRiemann=false) {
    const c=spec.complex_analysis!,s=state.complex!,r=continuePath(c,s,state.parameters);
    const W=spec.width,H=spec.height,pw=W-m.left-m.right,ph=H-m.top-m.bottom;
    const X=(x:number)=>m.left+(x-domain[0])/(domain[1]-domain[0])*pw,Y=(y:number)=>H-m.bottom-(y-yrange[0])/(yrange[1]-yrange[0])*ph;
    const fg=spec.theme==='dark'?'#e3e8f0':'#172236',white=spec.theme==='dark'?'#151e2c':'#ffffff';
    const riemann=s.riemann?.enabled?riemannPayload(spec,state,domain,yrange,pw,ph):undefined;
    const image=riemann?'':background(spec,state,domain,yrange,preview);
    let svg='<g data-complex-overlay="true"><g '+(riemann?'visibility="hidden" ':'')+'clip-path="url(#wolfviz-plot)">';
    if(image)svg+=`<image data-complex-domain="true" x="${m.left}" y="${m.top}" width="${pw}" height="${ph}" href="${image}" preserveAspectRatio="none"/>`;
    const rays=branchRays(c.function,s,state.parameters);
    for(const ray of rays) {
        if(abs(ray.direction)>0){const span=4*(abs(domain)+abs(yrange)+abs(ray.point)+1)/abs(ray.direction);svg+=`<path data-complex-cut="${ray.node}" d="M${X(ray.point[0])},${Y(ray.point[1])}L${X(ray.point[0]+span*ray.direction[0])},${Y(ray.point[1]+span*ray.direction[1])}" fill="none" stroke="${white}" stroke-width="5"/><path d="M${X(ray.point[0])},${Y(ray.point[1])}L${X(ray.point[0]+span*ray.direction[0])},${Y(ray.point[1]+span*ray.direction[1])}" stroke="#8354ac" stroke-width="2" stroke-dasharray="6 4"/>`;}
        svg+=`<circle cx="${X(ray.point[0])}" cy="${Y(ray.point[1])}" r="5" fill="${white}" stroke="#8354ac" stroke-width="2"/>`;
    }
    const scan=s.scan&&!preview?scanZeros(c,s,domain,yrange,state.parameters):undefined;
    for(const feature of scan?.features??[]) {
        const [x,y]=feature.position;
        svg+=`<g data-complex-feature="${feature.order>0?'zero':'pole'}"><circle cx="${X(x)}" cy="${Y(y)}" r="8" fill="${white}" stroke="${feature.order>0?'#168574':'#b94d31'}" stroke-width="2"/>${mathLabel(`${feature.order>0?'0':'\\infty'}^{(${Math.abs(feature.order)})}`,X(x)+12,Y(y)-12,13,'start',fg,90)}</g>`;
    }
    const points=s.closed?[...s.path,s.path[0]]:s.path;
    const line=(pts:Complex[],x:(n:number)=>number,y:(n:number)=>number)=>pts.map((p,i)=>(i?'L':'M')+x(p[0])+','+y(p[1])).join('');
    const path=line(points,X,Y);
    svg+=`<path d="${path}" stroke="${white}" stroke-width="6" fill="none"/><path data-complex-path="true" d="${path}" stroke="#244f98" stroke-width="2.5" fill="none"/>`;
    const selected=r.samples.reduce<PathSample|undefined>((a,b)=>b.t<=s.cursor+1e-12?b:a,r.samples[0]);
    const reached=r.samples.filter(p=>p.t<=s.cursor+1e-12).map(p=>p.z);
    svg+=`<path d="${line(reached,X,Y)}" stroke="#b94d31" stroke-width="3" fill="none"/>`;
    s.path.forEach((p,i)=>{const locked=i===0&&c.function.kind==='gpl';svg+=`<circle data-complex-handle="${i}" cx="${X(p[0])}" cy="${Y(p[1])}" r="${i===0?6:4.5}" fill="${i===0?'#244f98':white}" stroke="#244f98" stroke-width="1.8" tabindex="0" role="button" aria-label="Path point ${i+1}${locked?' (fixed seed)':''}" aria-valuetext="${fmt(p[0])}, ${fmt(p[1])}" style="cursor:${locked?'default':'grab'}"/>`;});
    if(selected)svg+=`<circle data-complex-cursor="true" pointer-events="none" cx="${X(selected.z[0])}" cy="${Y(selected.z[1])}" r="6" fill="#b94d31" stroke="${white}" stroke-width="2"/>`;
    svg+='</g>';
    if(riemann)svg+=`<g data-riemann-vector="true" transform="translate(${m.left},${m.top})"><rect width="${pw}" height="${ph}" fill="${white}"/>${liveRiemann?'':riemannVector(riemann)}</g>`;
    const right=W-m.right+24,rw=m.right-42;
    const txt=(label:string,x:number,y:number,size=12,color=fg)=>`<text x="${x}" y="${y}" fill="${color}" font-family="system-ui,sans-serif" font-size="${size}">${escape(label)}</text>`;
    function chart(pts:Complex[],top:number,height:number,title:string,marker?:Complex) {
        const finite=pts.filter(p=>p.every(Number.isFinite)),xs=finite.map(p=>p[0]),ys=finite.map(p=>p[1]);
        let x0=Math.min(0,...xs),x1=Math.max(0,...xs),y0=Math.min(0,...ys),y1=Math.max(0,...ys);
        const dx=Math.max(1e-5,x1-x0),dy=Math.max(1e-5,y1-y0);x0-=dx*.12;x1+=dx*.12;y0-=dy*.15;y1+=dy*.15;
        const cw=Math.max(50,rw-28),ch=height-48,xx=(x:number)=>right+16+(x-x0)/(x1-x0)*cw,yy=(y:number)=>top+height-20-(y-y0)/(y1-y0)*ch;
        return `<rect x="${right}" y="${top}" width="${rw}" height="${height}" rx="7" fill="${white}" stroke="#dde4ef"/>`+txt(title,right+12,top+19)+`<path d="M${xx(0)},${top+30}V${top+height-16}M${right+10},${yy(0)}H${right+rw-10}" stroke="#dce4ee" fill="none"/><path d="${line(finite,xx,yy)}" stroke="#3067c9" stroke-width="1.7" fill="none"/>`+(marker?`<circle cx="${xx(marker[0])}" cy="${yy(marker[1])}" r="4" fill="#b94d31"/>`:'')+txt(fmt(x0),right+8,top+height-4,9,'#62758b')+txt(fmt(x1),right+rw-48,top+height-4,9,'#62758b');
    }
    svg+=chart(r.samples.map(p=>p.value),m.top,205,'Value plane · Re f / Im f',selected?.value);
    const historyTop=m.top+225;
    svg+=chart(r.samples.map(p=>[p.t,p.value[1]]),historyTop,145,'Im f along the path',selected?[selected.t,selected.value[1]]:undefined);
    const lines=[r.status==='complete'?'Continuation complete':r.status,
        selected?`z = ${fmt(selected.z[0])} ${selected.z[1]<0?'−':'+'} ${fmt(Math.abs(selected.z[1]))} i`:'No valid path value',
        selected?`f = ${fmt(selected.value[0])} ${selected.value[1]<0?'−':'+'} ${fmt(Math.abs(selected.value[1]))} i`:'',
        s.sheets.length?`Sheets: ${(selected?.sheets??s.sheets).join(', ')} · Δ: ${r.net_sheets.join(', ')}`:c.function.kind==='gpl'?`Core seed · ${c.function.letters.length} suffix values`:'Single-valued native program',
        `${r.steps} steps${c.function.kind==='gpl'?` · estimated error ${r.error.toExponential(1)}`:''}`,
        scan?`${scan.features.length} zero/pole candidates · ${scan.unresolved.length} unresolved cells${scan.budget_exhausted?' · budget limit':''}`:'',
        'Numerical estimates · no certificate'];
    lines.forEach((v,i)=>{svg+=txt(v,right+3,historyTop+168+i*18,i===0?12:10,i===0&&r.status!=='complete'?'#b94d31':i===6?'#62758b':fg);});
    const report={riemann:riemann?{mode:riemann.geometry.mode,component:s.riemann!.component,camera:s.riemann!.camera,bounds:riemann.geometry.data.bounds,representation:'height graph of the selected component, color by value phase',vector_limitations:'Painter sorting may differ from the live depth-buffered surface; Raster SVG and browser PNG retain the GPU view.',patches:riemann.geometry.patches,turns:riemann.geometry.turns,aliases:riemann.geometry.aliases,geometry:riemann.geometry.data.diagnostics}:undefined,status:r.status,method:r.method,steps:r.steps,estimated_error:r.error,
        net_sheets:r.net_sheets,endpoint_delta:r.endpoint_delta,selected,scan,
        branch_convention:c.function.kind==='native'?'selected cut + 2π integer sheets at the seed; phase lifted along the path':'core seed convention; explicit path and continued GPL suffix state',
        trust:'numerical samples and continuation estimates; no enclosure, completeness or topology certificate'};
    const annotations=renderScene(riemann?[]:spec.scene??[],{width:W,height:H,left:m.left,top:m.top,plotWidth:pw,plotHeight:ph,domain,yrange,foreground:fg,clipToView:true,curveSegments:points.slice(1).map((p,i)=>({a:[X(points[i][0]),Y(points[i][1])] as Complex,b:[X(p[0]),Y(p[1])] as Complex,padding:3}))});
    svg+=annotations.svg;
    svg+=`<metadata data-complex-analysis="true">${escape(JSON.stringify({config:c,state:s,report}))}</metadata></g>`;
    return {svg,report,annotations,riemann,rasterized:[...image?['complex:domain-colour']:[],...annotations.rasterized]};
}
