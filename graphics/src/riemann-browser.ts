/** Small persistent pane: scrubbing updates the marker without rebuilding GPU meshes. */
import {riemannDepthMaterial} from './riemann-visibility';
import * as T from 'three';
import {OrbitControls} from 'three/examples/jsm/controls/OrbitControls.js';
import {makeScene3,disposeScene3,camera3,cameraValue3,viewport3,labels3,type Scene3} from './three-scene';
import {reserveContext,releaseContext} from './three-browser';
import {riemannVector,riemannCaption,type RiemannPayload} from './riemann';
import type {Camera3} from './three-model';
const clone=<T>(v:T):T=>JSON.parse(JSON.stringify(v));
export function mountRiemann(host:HTMLElement,payload:RiemannPayload,onCamera:(camera:Camera3,commit:boolean)=>void,activate:()=>void=()=>{}){
    const homeCamera=clone(payload.state.camera3d!);
    let p=payload,key='',model:Scene3|undefined,renderer:T.WebGLRenderer|undefined,canvas:HTMLCanvasElement|undefined,camera=camera3(p.state.camera3d!,1),orbit:OrbitControls|undefined,lost=false,destroyed=false,frame=0,settle=0,moving=false,visible=true;
    let cameraJSON='',pending=false,markers:T.Points[]=[];
    const metrics={geometry_builds:0,frames:0,context_losses:0,context_restores:0};
    host.tabIndex=0;host.setAttribute('aria-label','3D Riemann sheet view. Drag to orbit, scroll to zoom, Shift drag to pan.');
    const vector=document.createElement('div'),overlay=document.createElement('div');vector.className='riemann-vector';overlay.className='riemann-labels';host.append(vector,overlay);
    for(const event of ['pointerdown','wheel','keydown','dblclick'])host.addEventListener(event,e=>e.stopPropagation());
    function viewport(){return viewport3(p.spec.width,p.spec.height,true);}
    function suspend(){if(!renderer)return;const old=renderer;renderer=undefined;lost=false;old.dispose();old.forceContextLoss();old.domElement.remove();canvas=undefined;releaseContext(host);queue();}
    function ensureGPU(){if(renderer||destroyed||!visible)return;try{
        reserveContext(host,suspend);canvas=document.createElement('canvas');canvas.setAttribute('aria-label','Riemann surface WebGL scene');
        renderer=new T.WebGLRenderer({canvas,antialias:true,alpha:false,preserveDrawingBuffer:true,powerPreference:'low-power'});renderer.setPixelRatio(Math.min(2,devicePixelRatio||1));renderer.setSize(p.spec.width,p.spec.height,false);renderer.setClearColor(p.spec.theme==='dark'?'#151e2c':'white');renderer.outputColorSpace=T.SRGBColorSpace;host.insertBefore(canvas,overlay);
        const own=canvas;canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();if(canvas!==own)return;lost=true;metrics.context_losses++;queue();});canvas.addEventListener('webglcontextrestored',()=>{if(canvas!==own)return;lost=false;metrics.context_restores++;queue();});
    }catch{renderer?.dispose();renderer=undefined;canvas?.remove();canvas=undefined;releaseContext(host);}}
    function flush(){clearTimeout(settle);moving=false;if(pending){pending=false;onCamera(clone(p.state.camera3d!),true);}queue();}
    function controls(){orbit?.dispose();orbit=new OrbitControls(camera,host);orbit.target.set(...p.state.camera3d!.target);orbit.enableDamping=false;orbit.minDistance=.2;orbit.maxDistance=100;orbit.update();orbit.addEventListener('change',()=>{
        const value=cameraValue3(camera,orbit!.target,p.state.camera3d!);p.state.camera3d=value;cameraJSON=JSON.stringify(value);onCamera(clone(value),false);pending=true;moving=true;clearTimeout(settle);settle=window.setTimeout(flush,150);queue();
    });}
    function update(next:RiemannPayload){
        p=next;
        if(key!==p.geometry.key){if(model)disposeScene3(model);model=makeScene3(p.spec,p.state,p.geometry.data);key=p.geometry.key;metrics.geometry_builds++;
            for(const object of model.objects.filter(o=>o.userData.source?.id.startsWith('riemann:path:'))){const material=(object as T.Mesh).material as T.Material;riemannDepthMaterial(material);object.renderOrder=object.userData.source.id.endsWith('curve')?21:20;}
            markers=[14,10].map((size,i)=>{const material=new T.PointsMaterial({color:i?'#b84222':'#ffffff',size,sizeAttenuation:false});riemannDepthMaterial(material);const compile=material.onBeforeCompile;material.onBeforeCompile=(shader,renderer)=>{compile(shader,renderer);shader.fragmentShader=shader.fragmentShader.replace('#include <clipping_planes_fragment>','#include <clipping_planes_fragment>\nif(length(gl_PointCoord - vec2(0.5)) > 0.5) discard;');};material.customProgramCacheKey=()=>"riemann-marker-depth";const point=new T.Points(new T.BufferGeometry().setAttribute('position',new T.Float32BufferAttribute([0,0,0],3)),material);point.renderOrder=22+i;point.frustumCulled=false;model!.scene.add(point);return point;});}
        const show=!!p.marker&&p.marker.every((x,k)=>x>=p.geometry.data.bounds[k][0]&&x<=p.geometry.data.bounds[k][1]);for(const point of markers){point.visible=show;if(show){point.geometry.getAttribute('position').setXYZ(0,...model!.norm.to(p.marker!).toArray());point.geometry.getAttribute('position').needsUpdate=true;}}
        const nextCamera=JSON.stringify(p.state.camera3d);if(nextCamera!==cameraJSON){camera=camera3(p.state.camera3d!,viewport().width/viewport().height);cameraJSON=nextCamera;controls();}
        renderer?.setSize(p.spec.width,p.spec.height,false);ensureGPU();queue();
    }
    function draw(){frame=0;if(!model||destroyed)return;camera.updateMatrixWorld(true);const v=viewport();
        if(renderer&&!lost){renderer.setScissorTest(false);renderer.clear();renderer.setViewport(v.x,p.spec.height-v.y-v.height,v.width,v.height);renderer.render(model.scene,camera);vector.innerHTML='';}
        else vector.innerHTML=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${p.spec.width} ${p.spec.height}"><rect width="100%" height="100%" fill="${p.spec.theme==='dark'?'#151e2c':'white'}"/>${riemannVector(p)}</svg>`;
        overlay.innerHTML=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${p.spec.width} ${p.spec.height}">${renderer&&!lost?labels3(p.spec,p.state,p.geometry.data,model,camera,v,false,moving).svg+riemannCaption(p):''}<text x="12" y="${p.spec.height-5}" font-family="system-ui" font-size="10" fill="#62758b">Drag to orbit · scroll to zoom${renderer&&!lost?'':' · vector fallback'}</text></svg>`;
        host.dataset.backend=renderer&&!lost?'webgl2':'projected-vector';host.dataset.camera=JSON.stringify(p.state.camera3d);host.dataset.marker=JSON.stringify(p.marker);host.dataset.geometryBuilds=String(metrics.geometry_builds);host.dataset.triangles=String(p.geometry.data.diagnostics.triangles);metrics.frames++;
    }
    function queue(){if(!frame&&!destroyed)frame=requestAnimationFrame(draw);}
    const observer=new IntersectionObserver(entries=>{visible=entries[0].isIntersecting;if(visible){ensureGPU();queue();}else suspend();});observer.observe(host);
    host.addEventListener('pointerdown',()=>{activate();ensureGPU();queue();});
    host.addEventListener('keydown',e=>{if(e.key==='Home'){p.state.camera3d=clone(homeCamera);cameraJSON='';update(p);onCamera(clone(p.state.camera3d),true);}});
    update(p);
    return {update,flush,report:()=>({...metrics,backend:host.dataset.backend}),raster:()=>{draw();if(!renderer||lost||!canvas)throw Error('WebGL unavailable');return `<image data-riemann-raster="true" width="${p.spec.width}" height="${p.spec.height}" href="${canvas.toDataURL('image/png')}"/>${labels3(p.spec,p.state,p.geometry.data,model!,camera,viewport(),false).svg}${riemannCaption(p)}`;},destroy:()=>{destroyed=true;observer.disconnect();cancelAnimationFrame(frame);clearTimeout(settle);orbit?.dispose();suspend();if(model)disposeScene3(model);host.remove();}};
}
