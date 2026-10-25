import {inlineMathSVG} from './math';
import type {Spec,ViewState} from './engine';
import {defaultRiemann,validateComplexState,type ComplexState} from './complex-model';
import type {RenderResult} from './render';
export const complexCSS=`
.wolfviz:has(.complex-scrub){overflow:visible}.dark .complex-options label{color:#c9d5e4}.dark .complex-options input[type=number],.dark .complex-options select{background:#151e2c;color:#e3e8f0;border-color:#3b4d65}.complex-scroll{overflow-x:auto}.complex-scroll>.plot{min-width:760px}.complex-scrub{display:flex;align-items:center;gap:12px;padding:8px 0;font-size:12px}.plot:has(.riemann-pane){position:relative}.riemann-pane{position:absolute;overflow:hidden;touch-action:none;outline-offset:-3px;background:white}.riemann-pane canvas,.riemann-vector,.riemann-labels{position:absolute;inset:0;width:100%;height:100%}.riemann-labels,.riemann-vector{pointer-events:none}.riemann-labels>svg,.riemann-vector>svg{width:100%;height:100%;display:block}.complex-scrub select{font:11px system-ui;border:1px solid #cbd6e3;border-radius:4px;padding:4px;background:transparent;color:inherit}.complex-component{display:inline-flex;flex-shrink:0;border:1px solid #cbd6e3;border-radius:5px;overflow:hidden}.complex-component[hidden]{display:none}.complex-component button{border:0;border-radius:0;margin:0;padding:4px 7px;background:transparent;color:inherit}.complex-component button+button{border-left:1px solid #cbd6e3}.complex-component button[aria-pressed=true]{background:#244f98;color:white}.complex-component button:focus-visible{outline:2px solid #da8828;outline-offset:-2px}.complex-scrub input{flex:1;min-width:50px}.complex-scrub output{min-width:42px}.complex-options{padding:12px 0 0}.complex-options[open]{max-height:440px;overflow:auto}.complex-options label{display:block;font-size:11px;margin:10px 0;color:#465d76}.complex-options input[type=number],.complex-options select{padding:5px;width:100%;border:1px solid #cbd6e3;border-radius:4px}.complex-options input[type=checkbox]{width:auto}.complex-options .complex-xy{display:flex;gap:8px}.complex-options .complex-xy label{width:50%}.complex-options button{margin:4px 3px 4px 0;font-size:11px}.complex-error{color:#b94d31;font-size:11px}.complex-options p{font-size:11px;line-height:1.5}.complex-scrub button{font-size:11px;padding:4px 8px}
`;
export function complexUI(spec:Spec,state:ViewState,plot:HTMLElement,controls:HTMLElement,popup:HTMLElement,
    schedule:(preview?:boolean,label?:string)=>void,result:()=>RenderResult|undefined,
    margin:{left:number;right:number;top:number;bottom:number},activate:()=>void,fit:()=>void) {
    const c=spec.complex_analysis!;
    const el=<K extends keyof HTMLElementTagNameMap>(tag:K,text='')=>{const e=document.createElement(tag);e.textContent=text;return e;};
    const row=el('div');row.className='complex-scrub';row.append(el('span','Path'));
    const scrub=el('input');scrub.type='range';scrub.min='0';scrub.max='1';scrub.step='.001';scrub.setAttribute('aria-label','Path position');
    const progress=el('output');row.append(scrub,progress);controls.append(row);
    const mode=el('select');mode.setAttribute('aria-label','Complex view');for(const [value,title] of [['2d','2D'],['3d','3D surface']]){const op=el('option',title);op.value=value;mode.append(op);}row.append(mode);mode.onchange=()=>change({riemann:{...(state.complex!.riemann??defaultRiemann()),enabled:mode.value==='3d'}},false,'Complex view');
    const componentSwitch=el('div');componentSwitch.className='complex-component';componentSwitch.setAttribute('role','group');componentSwitch.setAttribute('aria-label','Surface component');
    const componentButtons=(['re','im'] as const).map(component=>{const b=el('button',component==='re'?'Re':'Im');b.type='button';b.setAttribute('aria-label',component==='re'?'Plot real part':'Plot imaginary part');b.onclick=()=>change({riemann:{...(state.complex!.riemann??defaultRiemann()),component}},false,'Surface height');componentSwitch.append(b);return b;});row.append(componentSwitch);
    const fold=el('details');fold.className='complex-options';fold.append(el('summary','Complex analysis'));popup.append(fold);
    const error=el('div');error.className='complex-error';error.setAttribute('role','status');
    let selected=0,drag:number|undefined,pendingFocus:number|undefined;
    function change(patch:Partial<ComplexState>,preview=false,label='Complex path') {
        const next={...structuredClone(state.complex!),...patch};
        try{validateComplexState(c,next);state.complex=next;error.textContent='';schedule(preview,label);update();}catch(e){error.textContent=String(e);}
    }
    scrub.oninput=()=>change({cursor:Number(scrub.value)},true,'Path position');scrub.onchange=()=>schedule(false,'Path position');
    function input(label:string,type:string,action:(value:string,checked:boolean)=>void) {
        const l=el('label',label),i=el('input');i.type=type;i.setAttribute('aria-label',label);l.append(i);fold.append(l);i.onchange=()=>action(i.value,i.checked);i.onkeydown=e=>{if(e.key==='Enter'&&i.type==='number'){e.preventDefault();e.stopPropagation();i.blur();}};return i;
    }
    const heightLabel=el('label','Surface height'),height=el('select');height.setAttribute('aria-label','Surface height');heightLabel.append(height);fold.append(heightLabel);for(const [value,title] of [['im','Im f(z)'],['re','Re f(z)'],['abs','|f(z)|']]){const option=el('option',title);option.value=value;height.append(option);}height.onchange=()=>change({riemann:{...(state.complex!.riemann??defaultRiemann()),component:height.value as 'im'|'re'|'abs'}},false,'Surface height');
    const count=input('Surface sheets','number',value=>change({riemann:{...(state.complex!.riemann??defaultRiemann()),sheets:Number(value)}},false,'Surface sheets'));count.min='1';count.max='5';count.step='1';
    const closed=input('Close path','checkbox',(_,checked)=>change({closed:checked}));
    const cut=input('Cut angle (degrees)','number',value=>change({cut_angle:Number(value)*Math.PI/180}));cut.min='-180';cut.max='180';cut.step='1';
    const branchLabel=el('label','Branch node'),branch=el('select');branch.setAttribute('aria-label','Branch node');branchLabel.append(branch);fold.append(branchLabel);
    state.complex!.sheets.forEach((_,i)=>{const option=el('option','Branch '+(i+1));option.value=String(i);branch.append(option);});
    const branchFormula=el('div');fold.append(branchFormula);
    const sheet=input('Starting sheet','number',value=>{const sheets=[...state.complex!.sheets];sheets[Number(branch.value)||0]=Number(value);change({sheets});});sheet.min='-16';sheet.max='16';sheet.step='1';branch.onchange=()=>update();
    branchLabel.hidden=sheet.parentElement!.hidden=!state.complex!.sheets.length;cut.parentElement!.hidden=c.function.kind!=='native'||!state.complex!.sheets.length;
    const scan=input('Find zero/pole candidates','checkbox',(_,checked)=>change({scan:checked},false,'Zero/pole scan'));scan.disabled=c.function.kind!=='native';
    const pointsLabel=el('label','Path point'),points=el('select');points.setAttribute('aria-label','Path point');pointsLabel.append(points);fold.append(pointsLabel);points.onchange=()=>{selected=Number(points.value);update();};
    const xy=el('div');xy.className='complex-xy';fold.append(xy);
    const x=input('Point real part','number',value=>edit(Number(value),null));xy.append(x.parentElement!);
    const y=input('Point imaginary part','number',value=>edit(null,Number(value)));xy.append(y.parentElement!);x.step=y.step='.05';
    function edit(real:number|null,imag:number|null,preview=false){const path=structuredClone(state.complex!.path);if(selected===0&&c.function.kind==='gpl')return;path[selected]=[real??path[selected][0],imag??path[selected][1]];change({path},preview);}
    function button(label:string,action:()=>void){const b=el('button',label);b.type='button';b.onclick=action;fold.append(b);return b;}
    const add=button('Add point',()=>{const path=structuredClone(state.complex!.path),a=path.at(-1)!,b=state.complex!.closed?path[0]:[a[0]+.3,a[1]];path.push([(a[0]+b[0])/2,(a[1]+b[1])/2]);selected=path.length-1;change({path});});
    const remove=button('Remove point',()=>{const path=structuredClone(state.complex!.path);if(selected===0&&c.function.kind==='gpl')return;path.splice(selected,1);selected=Math.min(selected,path.length-1);change({path});});
    button('Fit path',fit);
    button('Reset path',()=>{selected=0;change(structuredClone(c.initial),false,'Reset complex path');});
    fold.append(el('p',c.function.kind==='gpl'?'The core seed anchor is fixed. Other handles reshape the continuation path.':'Dashed rays show cuts for structurally affine log/power arguments. Drag handles or use arrow keys.'));
    fold.append(el('p','Scans and continued values are numerical estimates. Missing or cancelling zero/pole pairs may be unresolved.'),error);
    function update(){const s=state.complex!;componentSwitch.hidden=!s.riemann?.enabled;componentButtons.forEach((b,i)=>b.setAttribute('aria-pressed',String(s.riemann?.component===(i?'im':'re'))));mode.value=s.riemann?.enabled?'3d':'2d';height.value=s.riemann?.component??'im';count.value=String(s.riemann?.sheets??3);heightLabel.hidden=count.parentElement!.hidden=!s.riemann?.enabled;count.disabled=c.function.kind==='gpl';const f=c.function;if(f.kind==='native'&&f.branches?.length)branchFormula.innerHTML=inlineMathSVG(f.branches[Number(branch.value)||0].latex,16,'currentColor',235);scrub.value=String(s.cursor);progress.textContent=Math.round(s.cursor*100)+'%';closed.checked=s.closed;cut.value=String(Number((s.cut_angle*180/Math.PI).toFixed(6)));sheet.value=String(s.sheets[Number(branch.value)||0]??0);scan.checked=s.scan;
        if(points.options.length!==s.path.length){points.replaceChildren();s.path.forEach((_,i)=>{const option=el('option','Point '+(i+1)+(i===0&&c.function.kind==='gpl'?' · fixed seed':''));option.value=String(i);points.append(option);});}
        points.value=String(selected);x.value=String(s.path[selected][0]);y.value=String(s.path[selected][1]);x.disabled=y.disabled=selected===0&&c.function.kind==='gpl';add.disabled=s.path.length>=32;remove.disabled=s.path.length<=2||selected===0&&c.function.kind==='gpl';
        const report=result()?.complex;if(report){plot.dataset.complexStatus=report.status;plot.dataset.complexSheets=JSON.stringify(report.selected?.sheets??[]);plot.dataset.complexValue=JSON.stringify(report.selected?.value??null);plot.dataset.complexCount=String(report.scan?.features.length??0);}
        if(pendingFocus!==undefined&&plot.getAttribute('aria-busy')!=='true'){(plot.querySelector(`[data-complex-handle="${pendingFocus}"]`) as SVGElement|null)?.focus({preventScroll:true});pendingFocus=undefined;}
    }
    plot.addEventListener('pointerdown',e=>{const target=(e.target as Element).closest('[data-complex-handle]');if(!target)return;e.preventDefault();e.stopImmediatePropagation();activate();selected=Number(target.getAttribute('data-complex-handle'));update();if(selected===0&&c.function.kind==='gpl')return;drag=selected;plot.setPointerCapture(e.pointerId);},true);
    plot.addEventListener('pointermove',e=>{if(drag===undefined)return;e.preventDefault();e.stopImmediatePropagation();const box=plot.getBoundingClientRect(),px=(e.clientX-box.left)/box.width*spec.width,py=(e.clientY-box.top)/box.height*spec.height;
        const r=result();if(!r)return;selected=drag;const real=r.domain[0]+(px-margin.left)/(spec.width-margin.left-margin.right)*(r.domain[1]-r.domain[0]),imag=r.yrange[1]-(py-margin.top)/(spec.height-margin.top-margin.bottom)*(r.yrange[1]-r.yrange[0]);edit(real,imag,true);},true);
    const end=(e:PointerEvent)=>{if(drag===undefined)return;e.preventDefault();e.stopImmediatePropagation();drag=undefined;schedule(false,'Move path point');};
    plot.addEventListener('pointerup',end,true);plot.addEventListener('pointercancel',end,true);
    plot.addEventListener('keydown',e=>{const target=(e.target as Element).closest('[data-complex-handle]');if(!target||!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;e.preventDefault();e.stopImmediatePropagation();selected=Number(target.getAttribute('data-complex-handle'));pendingFocus=selected;const p=state.complex!.path[selected],r=result();if(!r)return;const step=(r.domain[1]-r.domain[0])/200*(e.shiftKey?10:1);edit(p[0]+(e.key==='ArrowLeft'?-step:e.key==='ArrowRight'?step:0),p[1]+(e.key==='ArrowDown'?-step:e.key==='ArrowUp'?step:0));},true);
    update();return {update,popup:fold,controls:row};
}
