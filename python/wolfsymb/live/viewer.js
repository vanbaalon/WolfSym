/* Original snapshot renderer. WolfViz handles portable figure specifications. */
(() => {
  'use strict';
  const element = (tag, text) => {
    const e = document.createElement(tag);
    if (text !== undefined) e.textContent = String(text);
    return e;
  };
  function validate(s) {
    if (!s || s.schema !== 'wolfsymb.live/1' || !/^[a-f0-9]{32}$/.test(s.run_id) ||
        !Number.isSafeInteger(s.sequence) || s.sequence < 0 || typeof s.title !== 'string' || Array.from(s.title).length > 256 ||
        !['running', 'completed', 'cancelled', 'failed'].includes(s.status) ||
        !s.slots || Array.isArray(s.slots) || typeof s.slots !== 'object' || Object.keys(s.slots).length > 256)
      throw Error('Invalid live snapshot');
    for (const [key, v] of Object.entries(s.slots)) {
      if (!key || Array.from(key).length > 256 || !v || !['text','metric','progress','series','table','figure'].includes(v.kind))
        throw Error('Invalid live slot');
      if (v.kind === 'text' && typeof v.text !== 'string') throw Error('Invalid text');
      if (v.kind === 'series' && (!Array.isArray(v.points) || v.points.length > 10000 ||
          !v.points.every(p => Array.isArray(p) && p.length === 2 && p.every(Number.isFinite)))) throw Error('Invalid series');
      if (v.kind === 'progress' && v.value !== null && (!Number.isFinite(v.value) || v.value < 0 || v.value > 1)) throw Error('Invalid progress');
      if (v.kind === 'table' && (!Array.isArray(v.columns) || v.columns.length > 32 || !v.columns.every(x=>typeof x==='string') ||
          !Array.isArray(v.rows) || v.rows.length > 256 || !v.rows.every(r=>Array.isArray(r)&&r.length===v.columns.length))) throw Error('Invalid table');
    }
    if (JSON.stringify(s).length > 64*1024*1024) throw Error('Oversized snapshot');
  }
  function mount(host) {
    const root=element('section'), title=element('h2'), status=element('output');
    root.style.cssText='font:14px system-ui,sans-serif;padding:12px;color:CanvasText;background:Canvas';
    status.setAttribute('role','status'); root.append(title,status); host.append(root);
    const slots=new Map(); let run=null, sequence=-1, destroyed=false;
    function update(s) {
      validate(s);
      if (destroyed) throw Error('Live view disposed');
      if (run && run !== s.run_id) throw Error('Snapshot belongs to another calculation');
      if (s.sequence <= sequence) return false;
      for (const [key,v] of Object.entries(s.slots)) {
        if (slots.has(key) && slots.get(key).kind !== v.kind) throw Error('Slot kind changed');
      }
      run=s.run_id; title.textContent=s.title; status.textContent=s.status;
      for (const [key,v] of Object.entries(s.slots)) {
        let slot=slots.get(key);
        if (!slot) {
          const box=element('section'), label=element('h3',key), body=element('div');
          box.dataset.slot=key; box.append(label,body); root.append(box);
          slot={box,body,label,kind:v.kind}; slots.set(key,slot);
        }
        slot.label.textContent=key+(Number.isSafeInteger(v.updated_revision)?` (updated at r${v.updated_revision})`:'');
        const b=slot.body;
        if (v.kind==='text') b.textContent=v.text;
        if (v.kind==='metric') b.textContent=v.value?.numeric_value ?
          `${v.value.numeric_value.real}${v.value.numeric_value.imag!=='0'?' + '+v.value.numeric_value.imag+' i':''} (${v.value.numeric_value.digits} digits; ${v.value.numeric_value.source})` : String(v.value);
        if (v.kind==='progress') {
          if (!slot.progress) { slot.progress=element('progress'); slot.progress.max=1; slot.progress.setAttribute('aria-label',key); b.append(slot.progress,slot.label=element('span')); }
          if (v.value===null) slot.progress.removeAttribute('value'); else slot.progress.value=v.value;
          slot.label.textContent=` ${v.label || ''} ${v.value===null?'':(100*v.value).toFixed(1)+'%'}`;
        }
        if (v.kind==='series') {
          if (!slot.svg) {
            slot.svg=document.createElementNS('http://www.w3.org/2000/svg','svg');slot.svg.setAttribute('viewBox','0 0 600 220');
            slot.svg.setAttribute('role','img');slot.svg.setAttribute('aria-label',key);slot.svg.style.display='block';slot.svg.style.width='100%';slot.svg.style.maxWidth='700px';
            slot.line=document.createElementNS(slot.svg.namespaceURI,'polyline');slot.line.setAttribute('fill','none');slot.line.setAttribute('stroke','#2979c0');slot.line.setAttribute('stroke-width','2');
            slot.svg.append(slot.line);b.append(slot.svg,slot.range=element('output'));
          }
          const xs=v.points.map(p=>p[0]), ys=v.points.map(p=>p[1]);
          const x0=Math.min(...xs),x1=Math.max(...xs),y0=Math.min(...ys),y1=Math.max(...ys);
          // Half-scaled differences avoid overflow for opposite large finite endpoints.
          const scale=(v,a,z)=>(z===a ? .5 : Number.isFinite(z-a) ? (v-a)/(z-a) : (v/2-a/2)/(z/2-a/2));
          slot.line.setAttribute('points',v.points.map(p=>`${10+580*scale(p[0],x0,x1)},${210-200*scale(p[1],y0,y1)}`).join(' '));
          const fmt=n=>Number(n.toPrecision(6)).toString();
          slot.range.textContent=xs.length?`x: ${fmt(x0)} … ${fmt(x1)}; y: ${fmt(y0)} … ${fmt(y1)}; showing ${xs.length}/${v.total}`:'No samples';
        }
        if (v.kind==='table') {
          const table=element('table'), header=element('tr');table.style.borderSpacing='12px 4px';v.columns.forEach(x=>header.append(element('th',x)));table.append(header);
          v.rows.forEach(row=>{const tr=element('tr');row.forEach(x=>tr.append(element('td',x)));table.append(tr);});b.replaceChildren(table);
        }
        if (v.kind==='figure') {
          const signature=JSON.stringify(v.spec);
          if (signature!==slot.signature) {
            const camera=slot.figure?.state?.domain?{domain:slot.figure.state.domain,yrange:slot.figure.state.yrange}:null;
            slot.figure?.destroy();b.replaceChildren();
            if (globalThis.WolfViz) {
              const figureHost=element('div');b.append(figureHost);
              slot.figure=WolfViz.mount(figureHost,v.spec);
              if (camera) { try { slot.figure.setState(camera); } catch (_) { /* changed coordinate system */ } }
            } else b.textContent='WolfViz renderer unavailable; figure specification retained in snapshot.';
            slot.signature=signature;
          }
        }
      }
      for (const [key,slot] of slots) if (!Object.hasOwn(s.slots,key)) {slot.figure?.destroy();slot.box.remove();slots.delete(key);}
      sequence=s.sequence; return true;
    }
    return {update, get sequence(){return sequence;}, destroy(){if(destroyed)return;destroyed=true;for(const s of slots.values())s.figure?.destroy();slots.clear();root.remove();}};
  }
  globalThis.WolfLive={mount};
})();
