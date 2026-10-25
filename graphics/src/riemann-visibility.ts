/** Screen-depth visibility for projected-vector Riemann paths. GPU uses the same bias. */
import * as T from 'three';
import {project3,type Scene3,type viewport3} from './three-scene';
import type {Vec3} from './three-model';
export const RIEMANN_DEPTH_BIAS=2e-6;
/** Keep the path on its sampled sheet without disabling occlusion by other sheets. */
export function riemannDepthMaterial(material:T.Material){
    material.depthTest=true;material.depthWrite=false;material.depthFunc=T.LessEqualDepth;
    material.onBeforeCompile=shader=>{shader.vertexShader=shader.vertexShader.replace('#include <logdepthbuf_vertex>',`gl_Position.z -= ${RIEMANN_DEPTH_BIAS} * gl_Position.w;\n#include <logdepthbuf_vertex>`);};
    material.customProgramCacheKey=()=>`riemann-depth:${RIEMANN_DEPTH_BIAS}`;
}
type ScreenPoint={x:number;y:number;z:number};
type Triangle={a:ScreenPoint;b:ScreenPoint;c:ScreenPoint;det:number};
/** Clip homogeneous polygons before dividing by w, including cameras close to a sheet. */
function clip(points:T.Vector4[]){
    for(const [axis,sign] of [[0,1],[0,-1],[1,1],[1,-1],[2,1],[2,-1]]){
        const next:T.Vector4[]=[];
        for(let i=0;i<points.length;i++){
            const a=points[i],b=points[(i+1)%points.length],da=a.w+sign*a.getComponent(axis),db=b.w+sign*b.getComponent(axis);
            if(da>=0)next.push(a);if((da>=0)!==(db>=0))next.push(a.clone().lerp(b,da/(da-db)));
        }points=next;if(!points.length)break;
    }return points;
}
export function riemannVisibility(model:Scene3,camera:T.Camera,v:ReturnType<typeof viewport3>){
    const norm=model.norm,tile=32,nx=Math.ceil(v.width/tile),ny=Math.ceil(v.height/tile),bins:Triangle[][]=Array.from({length:nx*ny},()=>[]);
    const matrix=new T.Matrix4().multiplyMatrices(camera.projectionMatrix,camera.matrixWorldInverse);
    const screen=(p:T.Vector4):ScreenPoint=>({x:v.x+(p.x/p.w+1)*v.width/2,y:v.y+(1-p.y/p.w)*v.height/2,z:p.z/p.w});
    for(const mesh of model.opaque){
        const position=(mesh as T.Mesh).geometry.getAttribute('position');
        for(let i=0;i<position.count;i+=3){
            const polygon=clip([0,1,2].map(k=>new T.Vector4(position.getX(i+k),position.getY(i+k),position.getZ(i+k),1).applyMatrix4(matrix)));
            for(let j=1;j+1<polygon.length;j++){
                const [a,b,c]=[polygon[0],polygon[j],polygon[j+1]].map(screen),det=(b.y-c.y)*(a.x-c.x)+(c.x-b.x)*(a.y-c.y);if(Math.abs(det)<1e-10)continue;
                const triangle={a,b,c,det},x0=Math.max(0,Math.floor((Math.min(a.x,b.x,c.x)-v.x)/tile)),x1=Math.min(nx-1,Math.floor((Math.max(a.x,b.x,c.x)-v.x)/tile)),y0=Math.max(0,Math.floor((Math.min(a.y,b.y,c.y)-v.y)/tile)),y1=Math.min(ny-1,Math.floor((Math.max(a.y,b.y,c.y)-v.y)/tile));
                for(let y=y0;y<=y1;y++)for(let x=x0;x<=x1;x++)bins[y*nx+x].push(triangle);
            }
        }
    }
    function visible(p:Vec3){
        const q=project3(p,camera,norm,v);if(!q.visible||Math.abs(q.nx)>1||Math.abs(q.ny)>1||Math.abs(q.z)>1)return false;
        const x=Math.min(nx-1,Math.max(0,Math.floor((q.x-v.x)/tile))),y=Math.min(ny-1,Math.max(0,Math.floor((q.y-v.y)/tile)));
        for(const {a,b,c,det} of bins[y*nx+x]){
            const u=((b.y-c.y)*(q.x-c.x)+(c.x-b.x)*(q.y-c.y))/det,w=((c.y-a.y)*(q.x-c.x)+(a.x-c.x)*(q.y-c.y))/det,t=1-u-w;
            if(u>=-1e-8&&w>=-1e-8&&t>=-1e-8&&q.z-RIEMANN_DEPTH_BIAS>u*a.z+w*b.z+t*c.z+1e-8)return false;
        }return true;
    }
    /** Split at changes in visibility, refined to a fraction of a screen pixel. */
    function segments(a:Vec3,b:Vec3):[Vec3,Vec3][]{
        const pa=project3(a,camera,norm,v),pb=project3(b,camera,norm,v),n=Math.min(512,Math.max(2,Math.ceil(Math.hypot(pa.x-pb.x,pa.y-pb.y)/2))),at=(t:number)=>a.map((x,k)=>x+(b[k]-x)*t) as Vec3,out:[Vec3,Vec3][]=[];
        let previous=visible(a),start=previous?0:undefined;
        for(let i=1;i<=n;i++){
            const t=i/n,current=visible(at(t));
            if(current!==previous){let lo=(i-1)/n,hi=t;for(let j=0;j<8;j++){const mid=(lo+hi)/2;if(visible(at(mid))===previous)lo=mid;else hi=mid;}const crossing=(lo+hi)/2;if(previous&&start!==undefined)out.push([at(start),at(crossing)]);start=current?crossing:undefined;}
            previous=current;
        }if(previous&&start!==undefined)out.push([at(start),b]);return out;
    }
    return {visible,segments};
}
